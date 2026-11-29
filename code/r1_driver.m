function varargout = r1_driver(configPath)
% Driver of the identification runs.
%
% Reads one JSON configuration written by launch/r1_launch.py, runs every listed identification
% configuration with every seed on every listed record, and writes one table per cell and
% temperature to <R1_ROOT>/runs/<arm_id>/.  All settings come from the configuration; the root
% folder is taken from the environment variable R1_ROOT, so that no path is embedded in it.
%
% MODEL AND CONVENTIONS
%   x      = log10([R0, R1, C1, R2, C2, ...]) clipped to [lb, ub]            (genotype)
%   soc[k] = soc[k-1] + i[k-1]*dt[k]/(3600*Q), not clipped, soc[1] = clip(soc0,0,1)
%   v_j[k] = a*v_j[k-1] + (1-a)*R_j*i[k-1],  a = exp(-dt[k]/tau_j),  v_j[1] = 0
%   V[k]   = OCV(clip(soc[k],0,1)) + R0*i[k] + sum_j v_j[k]
%   current is positive for charge; dt[1] = 0; negative dt is treated as 0.
%
% MODES
%   objective_mode  'clean'    : the training objectives of the article; they are computed from the
%                                training record only
%                   'archived' : reference formulation used only by tests/r1_selftest.m: a per-sample
%                                implementation (simulate_profile) that takes the penalty extrema
%                                over the training and held-out simulations and whose block-robust
%                                form adds 0.01*max held-out error.  The self-test checks that the
%                                'clean' objectives differ from it by exactly these held-out terms
%                                and that its held-out check detects them.  No run of the article
%                                uses this mode.
%   constraint_mode 'repair'   : projection of the decoded parameters onto the admissible set;
%                                the genotype x is never written back
%                   'soft'     : exterior penalty on the time-constant window (penalty variant)
%   mask_soc_min    []         : all training samples enter the objective
%                   theta      : only samples with coulomb-counted soc >= theta; the plausibility
%                                penalty is evaluated on the same samples
%
% ADMISSIBLE SET UNDER REPAIR.  With the search box R_j in [R_lb, 0.1] ohm and
% C_j in [10, 1e5] F, the repaired phenotype satisfies tau_j = max(tau_min, R_j*C_j) and
% C_j = tau_j / R_j, i.e. it is the projection of the genotype, along log C_j, onto
% { R_j*C_j >= tau_min }.  The largest attainable product is 0.1 ohm * 1e5 F = 1e4 s, so the
% upper window edge tau_max = 5e4 s is never active inside this box.
%
% The repair makes the objective flat in log C_j wherever R_j*C_j < tau_min.  A derivative-based
% solver started inside that region would never see the time constant; in repair mode its start
% is therefore projected onto the admissible set (project_start).  Whether the returned solutions
% are constrained stationary points is checked by analysis/r1_certify.m.
%
% r1_driver('--handles') returns handles to the local functions, for tests/r1_selftest.m and
% analysis/r1_certify.m; it runs nothing.

    if (ischar(configPath) || isstring(configPath)) && strcmp(configPath, '--handles')
        varargout{1} = local_handles();
        return;
    end
    root = getenv('R1_ROOT');
    if isempty(root) || ~isfolder(root)
        error('R1:Root', 'Environment variable R1_ROOT does not point to a folder.');
    end
    cfg = complete_config(jsondecode(fileread(configPath)));
    if strcmp(cfg.constraint_mode, 'none')
        error('R1:Mode', 'constraint_mode ''none'' is an analysis evaluator and cannot be used for runs.');
    end
    codeDir = fullfile(root, 'code');
    proxyDir = fullfile(codeDir, 'proxy');
    alg2025Root = fullfile(codeDir, 'algorithms', 'cec2025');
    alg2017Dir = fullfile(codeDir, 'algorithms', 'cec2017');
    outDir = fullfile(root, 'runs', cfg.arm_id);
    if ~isfolder(outDir); [~, ~] = mkdir(outDir); end     % two outputs: no warning if a peer created it
    if cfg.num_threads > 0
        maxNumCompThreads(cfg.num_threads);
    end
    threadsUsed = maxNumCompThreads;
    basePath = path;
    bundleDir = fullfile(root, 'bundles');
    % Consistency of the inputs.  The launcher lists every source file and every bundle with its
    % byte count and checksum next to this configuration; the table of a job is written only if
    % the files used are the listed ones, checked when the process starts, when a bundle is
    % loaded, and again before the table is written.
    manifest = jsondecode(fileread(fullfile(fileparts(configPath), cfg.manifest)));
    if ~strcmp(manifest.code_hash, cfg.code_hash)
        error('R1:Frozen', 'The source manifest (%s) does not belong to this configuration (%s).', ...
            manifest.code_hash, cfg.code_hash);
    end
    % The configuration file is checked in the same way: its bytes must be the ones the launcher
    % wrote (the launcher derived the digest of every job from exactly these bytes).
    verify_config(configPath, manifest);
    verify_code(codeDir, manifest);
    logPath = fullfile(outDir, sprintf('worker_%s.log', cfg.worker_id));
    append_log(logPath, sprintf('worker %s started: arm=%s jobs=%d threads=%d code=%s', cfg.worker_id, cfg.arm_id, ...
        numel(cfg.jobs), threadsUsed, cfg.code_hash));
    cfg.threads_used = threadsUsed;

    headers = row_headers();
    for ji = 1:numel(cfg.jobs)
        job = cfg.jobs(ji);
        seeds = reshape(job.seeds, 1, []);
        outCsv = fullfile(outDir, sprintf('%s__cell%d__%s.csv', cfg.arm_id, job.cell_id, job.temp_label));
        doneFile = [outCsv '.done'];
        expectedRows = numel(cfg.algorithms) * numel(seeds);
        if job_is_done(doneFile, outCsv, cfg.code_hash, job.config_digest, expectedRows)
            append_log(logPath, sprintf('skip finished job cell=%d temp=%s', job.cell_id, job.temp_label));
            continue;
        end
        tmpCsv = [outCsv '.partial'];
        if exist(tmpCsv, 'file'); delete(tmpCsv); end
        if exist(outCsv, 'file'); delete(outCsv); end
        if exist(doneFile, 'file'); delete(doneFile); end

        verify_bundle(bundleDir, manifest, job.bundle);
        data = load(fullfile(root, 'bundles', job.bundle));
        cleanBase = attach_caches(build_public_dynamic_base(data), cfg);
        assert_mask_count(cleanBase, job, cfg);

        fid = fopen(tmpCsv, 'w');
        if fid < 0; error('R1:Open', 'Cannot open %s', tmpCsv); end
        write_csv_line(fid, headers);
        nRows = 0;
        for a = 1:numel(cfg.algorithms)
            alg = alg_spec(cfg.algorithms{a}, alg2025Root);
            for s = 1:numel(seeds)
                seed = seeds(s);
                base = cleanBase;
                noiseSeed = nan;
                if ~strcmp(cfg.noise_kind, 'none')
                    noiseSeed = 310000 + cfg.noise_cond_idx * 1000 + s;
                    base = apply_train_noise(cleanBase, cfg.noise_kind, cfg.noise_param, noiseSeed);
                end
                task = build_task(base, cfg, alg.objective_kind);
                reset_counters();
                result = run_one_algorithm(alg, task, cfg, seed, proxyDir, alg2017Dir, basePath);
                counters = get_counters();
                row = make_row(cfg, job, alg, seed, noiseSeed, task, result, counters);
                write_csv_line(fid, row);
                nRows = nRows + 1;
            end
        end
        fclose(fid);
        % Rename the temporary CSV to its final name after rechecking the configuration, code files and the record bundle for this job.
        verify_config(configPath, manifest);
        verify_code(codeDir, manifest);
        verify_bundle(bundleDir, manifest, job.bundle);
        movefile(tmpCsv, outCsv, 'f');
        [csvBytes, csvAdler] = file_adler32(outCsv);
        write_text(doneFile, sprintf('rows=%d\ncode_hash=%s\nconfig_digest=%s\ncsv_bytes=%d\ncsv_adler32=%d\n', ...
            nRows, cfg.code_hash, job.config_digest, csvBytes, csvAdler));
        append_log(logPath, sprintf('finished job cell=%d temp=%s rows=%d', job.cell_id, job.temp_label, nRows));
    end
    path(basePath);
    append_log(logPath, sprintf('worker %s completed', cfg.worker_id));
    fprintf('R1 WORKER DONE %s\n', cfg.worker_id);
end

% =====================================================================================
% Configuration
% =====================================================================================
function cfg = complete_config(cfg)
    defaults = struct('worker_id', '0', 'objective_mode', 'clean', 'constraint_mode', 'repair', ...
        'tau_min', 0.2, 'tau_max', 5e4, 'R_branch_lb_log10', -4, 'mask_soc_min', [], ...
        'max_fes', 600, 'model', 'model_2rc', 'block_K', 8, 'block_shift_frac', 0, ...
        'noise_kind', 'none', 'noise_param', 0, 'noise_cond_idx', 0, ...
        'lsq_residual_style', 'always_append', 'num_threads', 1, 'code_hash', 'unset', ...
        'manifest', 'source_manifest.json', 'lsq_observer', true);
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(cfg, names{k})
            cfg.(names{k}) = defaults.(names{k});
        end
    end
    if ischar(cfg.algorithms); cfg.algorithms = {cfg.algorithms}; end
    cfg.algorithms = reshape(cfg.algorithms, 1, []);
    cfg.worker_id = char(string(cfg.worker_id));
    assert(any(strcmp(cfg.objective_mode, {'archived', 'clean'})), 'unknown objective_mode');
    assert(any(strcmp(cfg.constraint_mode, {'soft', 'repair', 'none'})), 'unknown constraint_mode');
    assert(any(strcmp(cfg.lsq_residual_style, {'always_append', 'conditional_append'})), 'unknown lsq style');
    if strcmp(cfg.objective_mode, 'archived')
        % The reference formulation is defined only for soft constraints, no mask, tau_min = 0.2 s,
        % tau_max = 5e4 s and a lower bound of 1e-4 ohm on the branch resistances.
        assert(strcmp(cfg.constraint_mode, 'soft') && isempty(cfg.mask_soc_min) && cfg.tau_min == 0.2 ...
            && cfg.tau_max == 5e4 && cfg.R_branch_lb_log10 == -4, ...
            'archived objective mode admits only the archived constraint settings');
    end
end

function alg = alg_spec(name, alg2025Root)
    switch name
        case 'Original_RDEx'
            alg = mk(name, '2025_champion', 'proxy2025', 'RDEx', fullfile(alg2025Root, 'RDEx_SOP'), 'base');
        case 'PA_RDEx_dynamic_blockrobust'
            alg = mk(name, 'physics_aware_rdex', 'proxy2025', 'RDEx', fullfile(alg2025Root, 'RDEx_SOP'), 'pa_blockrobust');
        case 'PA_RDEx_dynamic_hybrid_lsq'
            alg = mk(name, 'physics_aware_hybrid', 'hybrid_lsq', 'RDEx', fullfile(alg2025Root, 'RDEx_SOP'), 'pa_blockrobust');
        case 'RDE'
            alg = mk(name, '2025_champion', 'proxy2025', 'RDE', fullfile(alg2025Root, 'RDE_SOP'), 'base');
        case 'L_SRTDE'
            alg = mk(name, '2025_champion', 'proxy2025', 'L_SRTDE', fullfile(alg2025Root, 'L_SRTDE_SOP'), 'base');
        case 'mLSHADE_LR'
            alg = mk(name, '2025_champion', 'proxy2025', 'mLSHADE_LR', fullfile(alg2025Root, 'mLSHADE_LR_SOP'), 'base');
        case 'JSO'
            alg = mk(name, '2017_classic', 'generic2017', 'JSO', '', 'base');
        case 'L_SHADE'
            alg = mk(name, '2017_classic', 'generic2017', 'L_SHADE', '', 'base');
        case 'LSHADE_SPACMA'
            alg = mk(name, '2017_classic', 'generic2017', 'LSHADE_SPACMA', '', 'base');
        case 'PSO_basic'
            alg = mk(name, 'simple_baseline', 'pso', 'PSO_basic', '', 'base');
        case 'lsqnonlin_reference'
            alg = mk(name, 'deterministic_reference', 'lsqnonlin', 'lsqnonlin', '', 'base');
        otherwise
            error('R1:Alg', 'Unknown algorithm %s', name);
    end
end

function out = mk(name, tier, kind, entry, source, objectiveKind)
    out = struct('name', name, 'tier', tier, 'kind', kind, 'entry', entry, 'source', source, ...
        'objective_kind', objectiveKind);
end

% =====================================================================================
% Data and task construction
% =====================================================================================
function base = build_public_dynamic_base(data)
    base = struct();
    base.source_name = char(string(data.source_name));
    base.cell_id = char(string(data.cell_id));
    base.temperature_c = double(data.temperature_c);
    base.capacity_ah = double(data.capacity_ah_from_c20_discharge);
    base.ocv_soc = data.ocv_soc(:);
    base.ocv_voltage = data.ocv_voltage(:);
    base.train = profile_from_data(data, 'hppc_train');
    base.tests = [profile_from_data(data, 'drive_short'), ...
                  profile_from_data(data, 'drive_mid'), ...
                  profile_from_data(data, 'drive_long')];
end

function p = profile_from_data(data, prefix)
    p = struct();
    p.name = prefix;
    p.time_s = data.([prefix '_time_s'])(:);
    p.current_a = data.([prefix '_current_a'])(:);
    p.voltage_v = data.([prefix '_voltage_v'])(:);
    p.temperature_c = data.([prefix '_temperature_c'])(:);
    p.soc0 = double(data.([prefix '_soc0']));
    p.folder_id = char(string(data.([prefix '_folder_id'])));
    p.condition_label = char(string(data.([prefix '_condition_label'])));
end

function base = attach_caches(base, cfg)
    % Parameter-independent quantities, computed once per record with the arithmetic of
    % simulate_profile, so that simulate_cached returns the same values.
    base.train = cache_profile(base, base.train);
    tests = cache_profile(base, base.tests(1));
    for k = 2:numel(base.tests)
        tests(k) = cache_profile(base, base.tests(k));
    end
    base.tests = tests;
    if isempty(cfg.mask_soc_min)
        base.train.mask = true(base.train.n, 1);
    else
        base.train.mask = base.train.soc >= cfg.mask_soc_min;   % unclipped coulomb-counted soc
    end
    base.train.n_mask = nnz(base.train.mask);
    if base.train.n_mask < 100
        error('R1:Mask', 'Training mask keeps only %d samples.', base.train.n_mask);
    end
    base.train.soc_min_mask = min(base.train.soc(base.train.mask));
    base.train.soc_max_mask = max(base.train.soc(base.train.mask));
end

function p = cache_profile(base, p)
    t = p.time_s(:);
    i = p.current_a(:);
    dt = [0; diff(t)];
    n = numel(t);
    soc = zeros(n, 1);
    soc(1) = min(max(p.soc0, 0), 1);
    qAs = max(base.capacity_ah, eps) * 3600;
    dtv = zeros(n, 1);
    for k = 2:n
        dtK = max(dt(k), 0);
        dtv(k) = dtK;
        soc(k) = soc(k-1) + i(k-1) * dtK / qAs;
    end
    socClip = min(max(soc, 0), 1);
    p.n = n;
    p.dtv = dtv;
    % Distinct sampling intervals: the simulator evaluates exp(-dt/tau) once per distinct
    % interval (the same scalar operation as in the per-sample loop of simulate_profile).
    [p.udt, ~, p.dt_idx] = unique(dtv);
    p.soc = soc;
    p.soc_min = min(soc);
    p.soc_max = max(soc);
    p.ocv = interp1(base.ocv_soc, base.ocv_voltage, socClip, 'linear', 'extrap');
end

function assert_mask_count(base, job, cfg)
    % The number of retained training samples must equal the count stored with the bundle
    % (bundles/bundle_manifest.json).
    if isempty(cfg.mask_soc_min) || ~isfield(job, 'n_mask_expected') || isempty(job.n_mask_expected)
        return;
    end
    if base.train.n_mask ~= job.n_mask_expected
        error('R1:MaskCount', 'Mask count %d differs from the expected %d (cell %d %s).', ...
            base.train.n_mask, job.n_mask_expected, job.cell_id, job.temp_label);
    end
end

function noisyBase = apply_train_noise(base, kind, param, noiseSeed)
    % Noise on the training voltage only: Gaussian noise from a dedicated rng(noiseSeed) draw,
    % quantisation deterministic.
    noisyBase = base;
    v = base.train.voltage_v;
    switch kind
        case 'gauss'
            rng(noiseSeed, 'twister');
            noisyBase.train.voltage_v = v + param * randn(numel(v), 1);
        case 'quant'
            noisyBase.train.voltage_v = round(v / param) * param;
        otherwise
            error('R1:Noise', 'Unknown noise kind %s.', kind);
    end
end

function task = build_task(base, cfg, objectiveKind)
    task = base;
    task.name = cfg.model;
    task.objective_kind = objectiveKind;
    switch cfg.model
        case 'model_1rc'
            task.dim = 3;
            task.param_names = {'R0','R1','C1'};
            task.lb = [-4, -4, 1];
            task.ub = [-1, -1, 5];
        case 'model_2rc'
            task.dim = 5;
            task.param_names = {'R0','R1','C1','R2','C2'};
            task.lb = [-4, -4, 1, -4, 1];
            task.ub = [-1, -1, 5, -1, 5];
        case 'model_3rc'
            task.dim = 7;
            task.param_names = {'R0','R1','C1','R2','C2','R3','C3'};
            task.lb = [-4, -4, 1, -4, 1, -4, 1];
            task.ub = [-1, -1, 5, -1, 5, -1, 5];
        otherwise
            error('Unknown model %s.', cfg.model);
    end
    task.lb_default = task.lb;                     % standard box (scale of the least-squares start)
    task.lb(2:2:end) = cfg.R_branch_lb_log10;      % branch resistances only; R0 keeps its bound
    task.objective_mode = cfg.objective_mode;
    task.constraint_mode = cfg.constraint_mode;
    task.tau_min = cfg.tau_min;
    task.tau_max = cfg.tau_max;
    task.block_K = cfg.block_K;
    task.block_shift_frac = cfg.block_shift_frac;
    task.fobj = @(x) objective_dispatch(task, x);
end

% =====================================================================================
% Objective
% =====================================================================================
function value = objective_dispatch(task, x)
    if strcmp(task.objective_mode, 'archived')
        value = dynamic_objective(task, x);
    else
        m = metrics_r1(task, x, false);
        value = m.value;
    end
end

% ---------- objective_mode 'clean' -----------------------------------------------------
function m = metrics_r1(task, x, withTests)
    global R1_COUNTERS
    switch task.constraint_mode
        case 'repair'
            [params, nRep] = decode_repair(task, x);
            pDec = 0;
        case 'none'       % analysis evaluator: the model as it is, constraints left to the caller
            params = decode_plain(x);
            pDec = 0;
            nRep = 0;
        otherwise         % 'soft'
            repairTau = strcmp(task.objective_kind, 'pa_blockrobust');
            [params, pDec, ~] = decode_dynamic_params(task, x, repairTau);
            nRep = 0;
    end
    R1_COUNTERS.n_eval = R1_COUNTERS.n_eval + 1;
    if nRep > 0
        R1_COUNTERS.n_repair_evals = R1_COUNTERS.n_repair_evals + 1;
    end
    trainPred = simulate_cached(task.train, params);
    trainErr = trainPred - task.train.voltage_v;
    % Plausibility penalty on the retained training samples only (no held-out quantity,
    % no sample outside the training window).
    predM = trainPred(task.train.mask);
    pRange = max(0, 1.5 - min(predM))^2 + max(0, max(predM) - 5.0)^2 ...
           + max(0, -0.05 - task.train.soc_min_mask)^2 + max(0, task.train.soc_max_mask - 1.05)^2;
    if pRange > 0
        R1_COUNTERS.n_range_penalty_evals = R1_COUNTERS.n_range_penalty_evals + 1;
    end
    predMin = min(trainPred);
    predMax = max(trainPred);
    eM = trainErr(task.train.mask);
    m = struct();
    m.params = params;
    m.n_repaired = nRep;
    m.train_err = trainErr;
    m.train_rmse = sqrt(mean(trainErr.^2));
    m.train_rmse_obj = sqrt(mean(eM.^2));
    m.physical_penalty = pDec + pRange;
    if strcmp(task.objective_kind, 'pa_blockrobust')
        blocks = block_rmse_shifted(eM, task.block_K, task.block_shift_frac);
        m.value = mean(blocks) + 0.50 * std(blocks) + 0.25 * max(blocks) + 10.0 * m.physical_penalty;
    else
        m.value = m.train_rmse_obj + 10.0 * m.physical_penalty;
    end
    if ~isfinite(m.value)
        m.value = realmax('double') / 10;
    end
    m.all_finite = all(isfinite(trainPred));
    if withTests
        testRmse = nan(1, numel(task.tests));
        testMaxErr = nan(1, numel(task.tests));
        socMin = task.train.soc_min;
        socMax = task.train.soc_max;
        for k = 1:numel(task.tests)
            pred = simulate_cached(task.tests(k), params);
            err = pred - task.tests(k).voltage_v;
            testRmse(k) = sqrt(mean(err.^2));
            testMaxErr(k) = max(abs(err));
            predMin = min(predMin, min(pred));
            predMax = max(predMax, max(pred));
            socMin = min(socMin, task.tests(k).soc_min);
            socMax = max(socMax, task.tests(k).soc_max);
        end
        m.drive_short_rmse = testRmse(1);
        m.drive_mid_rmse = testRmse(2);
        m.drive_long_rmse = testRmse(3);
        m.mean_test_rmse = mean(testRmse);
        m.max_voltage_error = max(testMaxErr);
        m.pred_min_v = predMin;
        m.pred_max_v = predMax;
        m.range_penalty_all = max(0, 1.5 - predMin)^2 + max(0, predMax - 5.0)^2 ...
            + max(0, -0.05 - socMin)^2 + max(0, socMax - 1.05)^2;
    end
end

function x0 = project_start(task, x0)
    % Repair mode only: write the repaired capacitances back into the starting point of a
    % derivative-based solver, so that it starts on the admissible set and its forward
    % differences in log C_j (positive step, since log10 C_j > 0) probe the admissible side.
    % Other modes: the start is returned unchanged.
    if ~strcmp(task.objective_mode, 'clean') || ~strcmp(task.constraint_mode, 'repair')
        return;
    end
    x0 = min(max(reshape(x0, 1, []), task.lb), task.ub);
    logTauMin = log10(task.tau_min);
    for iR = 2:2:task.dim
        iC = iR + 1;
        if x0(iR) + x0(iC) < logTauMin
            x0(iC) = min(max(logTauMin - x0(iR), task.lb(iC)), task.ub(iC));
        end
    end
end

function params = decode_plain(x)
    % Analysis evaluator (constraint_mode 'none'): no clipping, no repair, no penalty; branches
    % sorted by time constant.  The function of x is smooth wherever the time constants differ,
    % so finite differences across the admissibility boundary are consistent.  Used only by
    % analysis/r1_certify.m, where the optimiser itself imposes the bounds and constraints.
    x = reshape(x, 1, []);
    vals = 10 .^ x;
    R = vals(2:2:end);
    C = vals(3:2:end);
    [tau, order] = sort(R .* C);
    params = struct();
    params.R0 = vals(1);
    params.R = R(order);
    params.C = C(order);
    params.tau = tau;
end

function [observer, get_state] = make_plateau_observer(task)
    % Observation only: after every lsqnonlin iteration, record whether the iterate lies in the
    % region where the repair makes the objective flat in a capacitance coordinate
    % (R_j*C_j < tau_min in the genotype).  Always returns stop = false.
    state = struct('n_iter', 0, 'n_in_plateau', 0, 'first_plateau_iter', nan, 'last_in_plateau', false);
    logTauMin = log10(task.tau_min);
    function stop = observe(x, optimValues, flag) %#ok<INUSL>
        stop = false;
        if ~strcmp(flag, 'iter'); return; end
        x = reshape(x, 1, []);
        inPlateau = any(x(2:2:end) + x(3:2:end) < logTauMin);
        state.n_iter = state.n_iter + 1;
        state.last_in_plateau = inPlateau;
        if inPlateau
            state.n_in_plateau = state.n_in_plateau + 1;
            if isnan(state.first_plateau_iter)
                state.first_plateau_iter = state.n_iter;
            end
        end
    end
    function out = state_getter()
        out = state;
    end
    observer = @observe;
    get_state = @state_getter;
end

function [params, nRep] = decode_repair(task, x)
    % Projection repair.  tau is assigned exactly; the simulator uses params.tau and never
    % recomputes it from R*C.
    x = reshape(x, 1, []);
    x = min(max(x, task.lb), task.ub);
    vals = 10 .^ x;
    R = vals(2:2:end);
    C = vals(3:2:end);
    tau = R .* C;
    nRep = 0;
    for j = 1:numel(tau)
        if tau(j) < task.tau_min
            tau(j) = task.tau_min;
            C(j) = task.tau_min / R(j);
            nRep = nRep + 1;
        elseif tau(j) > task.tau_max
            tau(j) = task.tau_max;
            C(j) = task.tau_max / R(j);
            nRep = nRep + 1;
        end
    end
    [tau, order] = sort(tau);
    params = struct();
    params.R0 = vals(1);
    params.R = R(order);
    params.C = C(order);
    params.tau = tau;
end

function vPred = simulate_cached(p, params)
    % Same arithmetic, element by element, as simulate_profile:
    %   a = exp(-dt/tau);  v[k] = a*v[k-1] + ((1 - a)*R)*i[k-1]
    % OCV(soc) is cached; a and (1 - a)*R are computed once per distinct sampling interval with
    % the same scalar expressions, then gathered per sample.
    n = p.n;
    iv = p.current_a;
    nRc = numel(params.R);
    nU = numel(p.udt);
    vrc = zeros(n, nRc);
    for j = 1:nRc
        tauj = max(params.tau(j), 1e-9);
        Rj = params.R(j);
        aU = zeros(nU, 1);
        cU = zeros(nU, 1);
        for u = 1:nU
            a = exp(-p.udt(u) / tauj);
            aU(u) = a;
            cU(u) = (1 - a) * Rj;
        end
        aK = aU(p.dt_idx);
        cK = cU(p.dt_idx);
        state = 0;
        col = zeros(n, 1);
        for k = 2:n
            state = aK(k) * state + cK(k) * iv(k-1);
            col(k) = state;
        end
        vrc(:, j) = col;
    end
    vPred = p.ocv + params.R0 * iv + sum(vrc, 2);
end

function blocks = block_rmse_shifted(err, nBlocks, shiftFrac)
    % Root-mean-square error in nBlocks consecutive blocks; shiftFrac rotates the samples by that
    % fraction of a block before they are divided.
    n = numel(err);
    shift = round(shiftFrac * n / nBlocks);
    if shift ~= 0
        err = circshift(err, -shift);
    end
    edges = round(linspace(1, n + 1, nBlocks + 1));
    blocks = nan(1, nBlocks);
    for b = 1:nBlocks
        idx = edges(b):(edges(b+1)-1);
        idx = idx(idx >= 1 & idx <= n);
        blocks(b) = sqrt(mean(err(idx).^2));
    end
end

% ---------- objective_mode 'archived' and the decode of the penalty formulation ----------
function value = dynamic_objective(task, x)
    m = dynamic_metrics(task, x);
    switch task.objective_kind
        case 'pa_blockrobust'
            value = m.train_block_mean + 0.50 * m.train_block_std + 0.25 * m.train_block_max + ...
                10.0 * m.physical_penalty + 0.01 * m.max_voltage_error;
        otherwise
            value = m.train_rmse + 10.0 * m.physical_penalty;
    end
    if ~isfinite(value)
        value = realmax('double') / 10;
    end
end

function m = dynamic_metrics(task, x)
    repairTau = strcmp(task.objective_kind, 'pa_blockrobust');
    [params, physicalPenalty, feasible] = decode_dynamic_params(task, x, repairTau);
    [trainPred, trainSoc] = simulate_profile(task, task.train, params);
    trainErr = trainPred - task.train.voltage_v;
    blocks = block_rmse_shifted(trainErr, task.block_K, task.block_shift_frac);
    testRmse = nan(1, numel(task.tests));
    testMaxErr = nan(1, numel(task.tests));
    predMin = min(trainPred);
    predMax = max(trainPred);
    socMin = min(trainSoc);
    socMax = max(trainSoc);
    for k = 1:numel(task.tests)
        [pred, soc] = simulate_profile(task, task.tests(k), params);
        err = pred - task.tests(k).voltage_v;
        testRmse(k) = sqrt(mean(err.^2));
        testMaxErr(k) = max(abs(err));
        predMin = min(predMin, min(pred));
        predMax = max(predMax, max(pred));
        socMin = min(socMin, min(soc));
        socMax = max(socMax, max(soc));
    end
    voltagePenalty = max(0, 1.5 - predMin)^2 + max(0, predMax - 5.0)^2;
    socPenalty = max(0, -0.05 - socMin)^2 + max(0, socMax - 1.05)^2;
    m = struct();
    m.params = params;
    m.train_rmse = sqrt(mean(trainErr.^2));
    m.train_block_mean = mean(blocks);
    m.train_block_std = std(blocks);
    m.train_block_max = max(blocks);
    m.drive_short_rmse = testRmse(1);
    m.drive_mid_rmse = testRmse(2);
    m.drive_long_rmse = testRmse(3);
    m.mean_test_rmse = mean(testRmse);
    m.max_voltage_error = max(testMaxErr);
    m.pred_min_v = predMin;
    m.pred_max_v = predMax;
    m.physical_penalty = physicalPenalty + voltagePenalty + socPenalty;
    m.feasible = feasible && m.physical_penalty < 1e-9 && all(isfinite(trainPred));
end

function [params, penalty, feasible] = decode_dynamic_params(task, x, repairTau)
    % Decode of the penalty formulation (1RC/2RC/3RC): the time constants are not repaired; a time
    % constant outside the window adds a penalty, and so does a wrong order of the branches unless
    % repairTau sorts them.  The window limits are read from the task.
    x = reshape(x, 1, []);
    x = min(max(x, task.lb), task.ub);
    penalty = 0;
    switch task.name
        case 'model_1rc'
            vals = 10 .^ x;
            params.R0 = vals(1);
            params.R = vals(2);
            params.C = vals(3);
        case 'model_2rc'
            vals = 10 .^ x;
            params.R0 = vals(1);
            params.R = [vals(2), vals(4)];
            params.C = [vals(3), vals(5)];
            tau = params.R .* params.C;
            if repairTau
                [~, order] = sort(tau);
                params.R = params.R(order);
                params.C = params.C(order);
            elseif tau(2) < tau(1)
                penalty = penalty + ((tau(1) - tau(2)) / max(tau(1), eps))^2;
            end
        case 'model_3rc'
            vals = 10 .^ x;
            params.R0 = vals(1);
            params.R = [vals(2), vals(4), vals(6)];
            params.C = [vals(3), vals(5), vals(7)];
            tau = params.R .* params.C;
            if repairTau
                [~, order] = sort(tau);
                params.R = params.R(order);
                params.C = params.C(order);
            else
                for j = 1:numel(tau) - 1
                    if tau(j+1) < tau(j)
                        penalty = penalty + ((tau(j) - tau(j+1)) / max(tau(j), eps))^2;
                    end
                end
            end
    end
    tau = params.R .* params.C;
    penalty = penalty + sum(max(0, task.tau_min - tau).^2) + sum(max(0, tau - task.tau_max).^2 / task.tau_max^2);
    feasible = params.R0 > 0 && all(params.R > 0) && all(params.C > 0) && ...
        all(tau >= task.tau_min) && all(tau <= task.tau_max);
    if numel(tau) > 1 && ~repairTau
        feasible = feasible && all(diff(tau) >= 0);
    end
    params.tau = tau;
end

function [vPred, soc] = simulate_profile(task, p, params)
    % Per-sample simulation (tau taken from params.tau).
    t = p.time_s(:);
    i = p.current_a(:);
    dt = [0; diff(t)];
    n = numel(t);
    nRc = numel(params.R);
    vrc = zeros(n, nRc);
    soc = zeros(n, 1);
    soc(1) = min(max(p.soc0, 0), 1);
    qAs = max(task.capacity_ah, eps) * 3600;
    for k = 2:n
        dtK = max(dt(k), 0);
        soc(k) = soc(k-1) + i(k-1) * dtK / qAs;
        for j = 1:nRc
            tau = max(params.tau(j), 1e-9);
            a = exp(-dtK / tau);
            vrc(k, j) = a * vrc(k-1, j) + (1 - a) * params.R(j) * i(k-1);
        end
    end
    socClip = min(max(soc, 0), 1);
    ocv = interp1(task.ocv_soc, task.ocv_voltage, socClip, 'linear', 'extrap');
    vPred = ocv + params.R0 * i + sum(vrc, 2);
end

% =====================================================================================
% Algorithms
% =====================================================================================
function result = run_one_algorithm(alg, task, cfg, seed, proxyDir, alg2017Dir, basePath)
    maxFES = cfg.max_fes;
    result = empty_result(task.dim);
    rng(seed, 'twister');
    set_search_path(alg, basePath, proxyDir, alg2017Dir);
    clear cec17_func cec17_test_func wave198_proxy_eval;
    try
        tic;
        switch alg.kind
            case 'proxy2025'
                set_wave198_proxy_problem(task);
                [~, ~, nfe] = feval(alg.entry, task.dim, 1, maxFES, 0); %#ok<ASGLU>
                state = get_wave198_proxy_state();
                result.best_x = state.best_x;
                result.final_objective = state.best_value;
                result.actual_evals = max(state.eval_count, nfe);
                result.conv_fe = state.conv_fe(:);
                result.conv_best = state.conv_best(:);
                set_wave198_proxy_problem([]);

            case 'hybrid_lsq'
                globalFES = min(360, maxFES);
                localFES = max(1, maxFES - globalFES);
                set_wave198_proxy_problem(task);
                [~, ~, nfe] = feval(alg.entry, task.dim, 1, globalFES, 0); %#ok<ASGLU>
                globalState = get_wave198_proxy_state();
                globalBestX = globalState.best_x;
                set_wave198_proxy_problem([]);

                localTask = task;
                localTask.objective_kind = 'base';
                localTask.fobj = @(x) objective_dispatch(localTask, x);
                [residualFcn, get_state] = make_counted_residual(localTask, 'always_append');
                options = optimoptions('lsqnonlin', 'Display', 'off', ...
                    'MaxFunctionEvaluations', localFES, 'MaxIterations', localFES, ...
                    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10);
                localStartX = project_start(localTask, globalBestX);   % identity outside repair mode
                result.start_projected = ~isequal(reshape(localStartX, 1, []), reshape(globalBestX, 1, []));
                [options, get_observed] = attach_observer(options, localTask, cfg);
                [localBestX, ~, ~, exitflag, output] = lsqnonlin(residualFcn, localStartX, task.lb, task.ub, options);
                localState = get_state();
                result.observed = get_observed();

                globalTrainObjective = localTask.fobj(globalBestX);
                localTrainObjective = localTask.fobj(localBestX);
                if isfinite(localTrainObjective) && localTrainObjective <= globalTrainObjective
                    result.best_x = reshape(localBestX, 1, []);
                    result.hybrid_local_accepted = true;
                else
                    result.best_x = reshape(globalBestX, 1, []);
                    result.hybrid_local_accepted = false;
                end
                result.final_objective = task.fobj(result.best_x);
                result.actual_evals = max(globalState.eval_count, nfe) + localState.eval_count;
                % Accounting of the hybrid (reporting only): the solver budget is the sum of the two
                % stages; the two acceptance evaluations and the final evaluation are not part of it.
                result.hybrid_global_evals = max(globalState.eval_count, nfe);
                result.hybrid_local_evals = localState.eval_count;
                result.hybrid_base_global = globalTrainObjective;
                result.hybrid_base_local = localTrainObjective;
                result.report_conv_fe = globalState.conv_fe(:);       % block-robust objective, global stage only
                result.report_conv_best = globalState.conv_best(:);
                localBestTrace = cummin([globalState.best_value; localState.conv_best(:)]);
                localBestTrace = localBestTrace(2:end);
                result.conv_fe = [globalState.conv_fe(:); max(globalState.conv_fe(:)) + localState.conv_fe(:)];
                result.conv_best = [globalState.conv_best(:); localBestTrace(:)];
                result.lsq_exitflag = exitflag;
                result.lsq_iterations = output.iterations;

            case 'generic2017'
                [fobj, get_state] = make_counted_objective(task);
                [finalValue, bestX, convergence] = feval(alg.entry, maxFES, task.lb, task.ub, task.dim, fobj); %#ok<ASGLU>
                state = get_state();
                result.best_x = reshape(bestX, 1, []);
                result.final_objective = finalValue;
                result.actual_evals = state.eval_count;
                if ~isempty(state.conv_fe)
                    result.conv_fe = state.conv_fe(:);
                    result.conv_best = state.conv_best(:);
                else
                    result.conv_fe = (1:numel(convergence))';
                    result.conv_best = convergence(:);
                end

            case 'pso'
                [fobj, get_state] = make_counted_objective(task);
                result.best_x = pso_basic(fobj, task.lb, task.ub, task.dim, maxFES);
                state = get_state();
                result.final_objective = state.best_value;
                result.actual_evals = state.eval_count;
                result.conv_fe = state.conv_fe(:);
                result.conv_best = state.conv_best(:);

            case 'lsqnonlin'
                [residualFcn, get_state] = make_counted_residual(task, cfg.lsq_residual_style);
                options = optimoptions('lsqnonlin', 'Display', 'off', ...
                    'MaxFunctionEvaluations', maxFES, 'MaxIterations', maxFES, ...
                    'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10);
                x0raw = seeded_start(task, seed);
                x0 = project_start(task, x0raw);                        % identity outside repair mode
                result.start_projected = ~isequal(x0, x0raw);
                [options, get_observed] = attach_observer(options, task, cfg);
                [bestX, ~, ~, exitflag, output] = lsqnonlin(residualFcn, x0, task.lb, task.ub, options);
                state = get_state();
                result.observed = get_observed();
                result.best_x = reshape(bestX, 1, []);
                result.final_objective = task.fobj(result.best_x);
                result.actual_evals = state.eval_count;
                result.conv_fe = state.conv_fe(:);
                result.conv_best = state.conv_best(:);
                result.lsq_exitflag = exitflag;
                result.lsq_iterations = output.iterations;
        end
        result.runtime_sec = toc;
        result.status = 'ok';
    catch ME
        result.runtime_sec = toc;
        result.status = 'failed';
        result.blocker = [ME.identifier ':' sanitize_text(ME.message)];
    end
end

function set_search_path(alg, basePath, proxyDir, alg2017Dir)
    % MATLAB search path of one run: the base path and, in front of it, the folder of the optimizer
    % and the folder of the interface functions (optimizers in code/algorithms/cec2025/ and the
    % hybrid), the folder code/algorithms/cec2017/, or nothing.  Changing the path is slow, so it is
    % rebuilt only when it is not already the one this run needs (same required folders, same base
    % path, and the current path string equal to the one recorded after the last rebuild).
    persistent lastKey lastPath
    switch alg.kind
        case {'proxy2025', 'hybrid_lsq'}
            dirs = {alg.source, proxyDir};
        case 'generic2017'
            dirs = {alg2017Dir};
        otherwise
            dirs = {};
    end
    key = [strjoin(dirs, pathsep) '|' basePath];
    if ~isempty(lastKey) && strcmp(key, lastKey) && strcmp(path, lastPath)
        return;
    end
    path(basePath);
    for k = 1:numel(dirs)
        addpath(dirs{k}, '-begin');
    end
    lastKey = key;
    lastPath = path;
end

function result = empty_result(dim)
    result = struct('status', 'not_run', 'final_objective', nan, 'best_x', nan(1, dim), ...
        'actual_evals', nan, 'runtime_sec', nan, 'conv_fe', [], 'conv_best', [], 'blocker', '', ...
        'lsq_exitflag', nan, 'lsq_iterations', nan, 'start_projected', false, ...
        'observed', struct('n_iter', nan, 'n_in_plateau', nan, 'first_plateau_iter', nan, 'last_in_plateau', false), ...
        'hybrid_local_accepted', false, 'hybrid_global_evals', nan, 'hybrid_local_evals', nan, ...
        'hybrid_base_global', nan, 'hybrid_base_local', nan, 'report_conv_fe', [], 'report_conv_best', []);
end

function [options, get_observed] = attach_observer(options, task, cfg)
    % The plateau observer exists only where the repair creates a flat region (objective_mode
    % 'clean', repair mode).  In every other mode the solver options are left as they are.
    get_observed = @() struct('n_iter', nan, 'n_in_plateau', nan, 'first_plateau_iter', nan, 'last_in_plateau', false);
    if cfg.lsq_observer && strcmp(task.objective_mode, 'clean') && strcmp(task.constraint_mode, 'repair')
        [observer, get_observed] = make_plateau_observer(task);
        options = optimoptions(options, 'OutputFcn', observer);
    end
end

function [fobj, get_state] = make_counted_objective(task)
    state = struct('eval_count', 0, 'best_value', inf, 'best_x', nan(1, task.dim), 'conv_fe', [], 'conv_best', []);
    function value = counted(x)
        x = min(max(reshape(x, 1, []), task.lb), task.ub);
        value = task.fobj(x);
        if ~isfinite(value)
            value = realmax('double') / 10;
        end
        state.eval_count = state.eval_count + 1;
        if value < state.best_value
            state.best_value = value;
            state.best_x = x;
        end
        state.conv_fe(end+1, 1) = state.eval_count;
        state.conv_best(end+1, 1) = state.best_value;
    end
    function out = state_getter()
        out = state;
    end
    fobj = @counted;
    get_state = @state_getter;
end

function [residualFcn, get_state] = make_counted_residual(task, style)
    % Least-squares residual.
    %   objective_mode 'clean':    [ e(mask)/s ; 10*sqrt(max(P,0)) ],
    %     s = max(std(V_meas(mask)), 1e-3), one training simulation per evaluation.
    %   objective_mode 'archived': residual over the whole record; the penalty component is
    %     appended always ('always_append') or only when it is positive ('conditional_append').
    state = struct('eval_count', 0, 'best_value', inf, 'best_x', nan(1, task.dim), 'conv_fe', [], 'conv_best', []);
    archivedMode = strcmp(task.objective_mode, 'archived');
    if archivedMode
        scale = max(std(task.train.voltage_v), 1e-3);
    else
        scale = max(std(task.train.voltage_v(task.train.mask)), 1e-3);
    end
    function residual = counted_residual(x)
        x = min(max(reshape(x, 1, []), task.lb), task.ub);
        if archivedMode
            [params, ~, ~] = decode_dynamic_params(task, x, false);
            pred = simulate_profile(task, task.train, params);
            residual = (pred - task.train.voltage_v) ./ scale;
            m = dynamic_metrics(task, x);
            if strcmp(style, 'conditional_append')
                if m.physical_penalty > 0
                    residual = [residual; 10 * sqrt(m.physical_penalty)];
                end
            else
                residual = [residual; 10 * sqrt(max(m.physical_penalty, 0))];
            end
            value = task.fobj(x);
        else
            m = metrics_r1(task, x, false);
            residual = m.train_err(task.train.mask) ./ scale;
            residual = [residual; 10 * sqrt(max(m.physical_penalty, 0))];
            value = m.value;
        end
        state.eval_count = state.eval_count + 1;
        if value < state.best_value
            state.best_value = value;
            state.best_x = x;
        end
        state.conv_fe(end+1, 1) = state.eval_count;
        state.conv_best(end+1, 1) = state.best_value;
    end
    function out = state_getter()
        out = state;
    end
    residualFcn = @counted_residual;
    get_state = @state_getter;
end

function bestX = pso_basic(fobj, lb, ub, dim, maxFES)
    % Global-best particle swarm.
    swarmSize = min(40, max(12, floor(maxFES / 12)));
    swarmSize = max(5, swarmSize);
    maxIter = max(1, ceil(maxFES / swarmSize));
    x = lb + rand(swarmSize, dim) .* (ub - lb);
    v = zeros(swarmSize, dim);
    pbest = x;
    pbestVal = inf(swarmSize, 1);
    gbestVal = inf;
    gbest = x(1, :);
    evals = 0;
    for i = 1:swarmSize
        value = fobj(x(i, :));
        evals = evals + 1;
        pbestVal(i) = value;
        if value < gbestVal
            gbestVal = value;
            gbest = x(i, :);
        end
    end
    for iter = 1:maxIter
        if evals >= maxFES; break; end
        w = 0.72; c1 = 1.49; c2 = 1.49;
        v = w * v + c1 * rand(swarmSize, dim) .* (pbest - x) + c2 * rand(swarmSize, dim) .* (gbest - x);
        x = min(max(x + v, lb), ub);
        for i = 1:swarmSize
            if evals >= maxFES; break; end
            value = fobj(x(i, :));
            evals = evals + 1;
            if value < pbestVal(i)
                pbestVal(i) = value;
                pbest(i, :) = x(i, :);
            end
            if value < gbestVal
                gbestVal = value;
                gbest = x(i, :);
            end
        end
    end
    bestX = gbest;
end

function x0 = seeded_start(task, seed)
    % Start of the least-squares solver: a fixed centre (1RC/2RC/3RC) plus seeded jitter.  The
    % jitter scale uses the standard box, so that a relaxed resistance bound does not move the
    % start of a given seed.
    rng(seed, 'twister');
    if strcmp(task.name, 'model_1rc')
        center = log10([0.0015, 0.0010, 2000]);
    elseif strcmp(task.name, 'model_3rc')
        center = log10([0.0015, 0.0008, 1000, 0.0012, 12000, 0.0010, 50000]);
    else
        center = log10([0.0015, 0.0008, 1000, 0.0012, 12000]);
    end
    jitter = 0.04 * (task.ub - task.lb_default) .* randn(1, task.dim);
    x0 = min(max(center + jitter, task.lb), task.ub);
end

% =====================================================================================
% Output
% =====================================================================================
function headers = row_headers()
    headers = {'arm_id','cell_id','temp_label','temp_c','algorithm','tier','seed','model','objective_kind', ...
        'objective_mode','constraint_mode','tau_min','R_branch_lb_log10','mask_soc_min','max_fes', ...
        'block_K','block_shift_frac','noise_kind','noise_param','noise_seed','status', ...
        'final_objective','train_rmse','train_rmse_obj','n_train','n_mask', ...
        'drive_short_rmse','drive_mid_rmse','drive_long_rmse','mean_test_rmse','max_voltage_error', ...
        'physical_penalty','admissible','range_penalty_all','legacy_physical_penalty','legacy_feasible', ...
        'pred_min_v','pred_max_v', ...
        'actual_evals','runtime_sec','n_metric_calls','n_repair_evals','n_range_penalty_evals','repaired_final', ...
        'start_projected','lsq_exitflag','lsq_iterations', ...
        'lsq_obs_iters','lsq_obs_in_plateau','lsq_obs_first_plateau','lsq_obs_last_in_plateau', ...
        'hybrid_global_evals','hybrid_local_evals','hybrid_local_accepted','hybrid_base_global','hybrid_base_local', ...
        'threads','f_first', ...
        'conv_10','conv_20','conv_30','conv_40','conv_50','conv_60','conv_70','conv_80','conv_90','conv_100', ...
        'best_x','phen_R0','phen_R','phen_C','phen_tau','code_hash','config_digest','bundle','blocker'};
end

function row = make_row(cfg, job, alg, seed, noiseSeed, task, result, counters)
    % Column notes.
    %   admissible            : the reported parameters satisfy the time-constant window and are positive,
    %                           and the training prediction is finite (hard feasibility of the phenotype).
    %   legacy_feasible,
    %   legacy_physical_penalty: flag and penalty of the penalty formulation (products R.*C of the decode
    %                           without repair, penalty extrema over training and test records).
    %                           Defined for objective_mode 'archived' and for the soft-penalty runs
    %                           only; 'na' in repair mode.
    %   actual_evals          : evaluations charged to the solver budget.  n_metric_calls additionally
    %                           counts the evaluations made for acceptance (hybrid: 2) and for the final
    %                           report (lsqnonlin and hybrid: 1); it is filled for the clean objective only.
    %   conv_*                : best-so-far objective of the solver; for the hybrid, the block-robust
    %                           objective of its global stage only (its local stage minimises another
    %                           objective, reported in hybrid_base_*).
    x = result.best_x;
    maskTxt = '';
    if ~isempty(cfg.mask_soc_min); maskTxt = fmt(cfg.mask_soc_min); end
    configDigest = '';
    if isfield(job, 'config_digest'); configDigest = job.config_digest; end
    if strcmp(result.status, 'ok') && all(isfinite(x))
        rangeAllTxt = 'na';
        legacyPenaltyTxt = 'na';
        legacyFeasibleTxt = 'na';
        if strcmp(cfg.objective_mode, 'archived')
            ma = dynamic_metrics(task, x);
            mm = struct('train_rmse', ma.train_rmse, 'train_rmse_obj', ma.train_rmse, ...
                'drive_short_rmse', ma.drive_short_rmse, 'drive_mid_rmse', ma.drive_mid_rmse, ...
                'drive_long_rmse', ma.drive_long_rmse, 'mean_test_rmse', ma.mean_test_rmse, ...
                'max_voltage_error', ma.max_voltage_error, 'physical_penalty', ma.physical_penalty, ...
                'pred_min_v', ma.pred_min_v, 'pred_max_v', ma.pred_max_v, 'params', ma.params, 'n_repaired', 0, ...
                'all_finite', isfinite(ma.train_rmse));
            legacyPenaltyTxt = fmt(ma.physical_penalty);
            legacyFeasibleTxt = bool_text(ma.feasible);
        else
            mm = metrics_r1(task, x, true);
            rangeAllTxt = fmt(mm.range_penalty_all);
            if strcmp(cfg.constraint_mode, 'soft')
                repairTau = strcmp(task.objective_kind, 'pa_blockrobust');
                [~, pDecLegacy, feasDecode] = decode_dynamic_params(task, x, repairTau);
                legacyPenalty = pDecLegacy + mm.range_penalty_all;
                legacyPenaltyTxt = fmt(legacyPenalty);
                legacyFeasibleTxt = bool_text(feasDecode && legacyPenalty < 1e-9 && mm.all_finite);
            end
        end
        tauP = mm.params.tau;
        admissible = mm.params.R0 > 0 && all(mm.params.R > 0) && all(mm.params.C > 0) && ...
            all(tauP >= task.tau_min) && all(tauP <= task.tau_max) && mm.all_finite;
        if isempty(result.report_conv_fe)
            conv = conv_checkpoints(result.conv_fe, result.conv_best, cfg.max_fes);
            fFirst = nan;
            if ~isempty(result.conv_best); fFirst = result.conv_best(1); end
        else
            conv = conv_checkpoints(result.report_conv_fe, result.report_conv_best, cfg.max_fes);
            conv(cfg.max_fes * (1:10) / 10 > max(result.report_conv_fe)) = nan;   % nothing beyond the global stage
            fFirst = result.report_conv_best(1);
        end
        ob = result.observed;
        row = {cfg.arm_id, job.cell_id, job.temp_label, job.temp_c, alg.name, alg.tier, seed, task.name, ...
            task.objective_kind, cfg.objective_mode, cfg.constraint_mode, fmt(cfg.tau_min), ...
            fmt(cfg.R_branch_lb_log10), maskTxt, cfg.max_fes, cfg.block_K, fmt(cfg.block_shift_frac), ...
            cfg.noise_kind, fmt(cfg.noise_param), fmt(noiseSeed), result.status, ...
            fmt(result.final_objective), fmt(mm.train_rmse), fmt(mm.train_rmse_obj), task.train.n, task.train.n_mask, ...
            fmt(mm.drive_short_rmse), fmt(mm.drive_mid_rmse), fmt(mm.drive_long_rmse), fmt(mm.mean_test_rmse), ...
            fmt(mm.max_voltage_error), fmt(mm.physical_penalty), bool_text(admissible), rangeAllTxt, ...
            legacyPenaltyTxt, legacyFeasibleTxt, fmt(mm.pred_min_v), fmt(mm.pred_max_v), ...
            fmt(result.actual_evals), fmt(result.runtime_sec), ...
            counters.n_eval, counters.n_repair_evals, counters.n_range_penalty_evals, bool_text(mm.n_repaired > 0), ...
            bool_text(result.start_projected), fmt(result.lsq_exitflag), fmt(result.lsq_iterations), ...
            fmt(ob.n_iter), fmt(ob.n_in_plateau), fmt(ob.first_plateau_iter), bool_text(ob.last_in_plateau), ...
            fmt(result.hybrid_global_evals), fmt(result.hybrid_local_evals), bool_text(result.hybrid_local_accepted), ...
            fmt(result.hybrid_base_global), fmt(result.hybrid_base_local), ...
            cfg.threads_used, fmt(fFirst)};
        for c = 1:10
            row{end+1} = fmt(conv(c)); %#ok<AGROW>
        end
        row = [row, {fmt_vec(x), fmt(mm.params.R0), fmt_vec(mm.params.R), fmt_vec(mm.params.C), ...
            fmt_vec(mm.params.tau), cfg.code_hash, configDigest, job.bundle, result.blocker}];
    else
        nHead = numel(row_headers());
        row = cell(1, nHead);
        row(:) = {''};
        row(1:21) = {cfg.arm_id, job.cell_id, job.temp_label, job.temp_c, alg.name, alg.tier, seed, task.name, ...
            task.objective_kind, cfg.objective_mode, cfg.constraint_mode, fmt(cfg.tau_min), ...
            fmt(cfg.R_branch_lb_log10), maskTxt, cfg.max_fes, cfg.block_K, fmt(cfg.block_shift_frac), ...
            cfg.noise_kind, fmt(cfg.noise_param), fmt(noiseSeed), result.status};
        row{end-3} = cfg.code_hash;
        row{end-2} = configDigest;
        row{end-1} = job.bundle;
        row{end} = result.blocker;
    end
    assert(numel(row) == numel(row_headers()), 'row and header lengths differ');
end

function conv = conv_checkpoints(fe, best, maxFES)
    % Best-so-far objective at 10 %, 20 %, ..., 100 % of the evaluation budget.
    conv = nan(1, 10);
    if isempty(fe); return; end
    fe = fe(:);
    best = cummin(best(:));
    for c = 1:10
        idx = find(fe <= maxFES * c / 10, 1, 'last');
        if ~isempty(idx)
            conv(c) = best(idx);
        end
    end
end

function reset_counters()
    global R1_COUNTERS
    R1_COUNTERS = struct('n_eval', 0, 'n_repair_evals', 0, 'n_range_penalty_evals', 0);
end

function H = local_handles()
    % Handles to the local functions, for tests/r1_selftest.m and analysis/r1_certify.m.
    H = struct();
    H.complete_config = @complete_config;
    H.alg_spec = @alg_spec;
    H.build_public_dynamic_base = @build_public_dynamic_base;
    H.attach_caches = @attach_caches;
    H.apply_train_noise = @apply_train_noise;
    H.build_task = @build_task;
    H.objective_dispatch = @objective_dispatch;
    H.metrics_r1 = @metrics_r1;
    H.project_start = @project_start;
    H.decode_repair = @decode_repair;
    H.simulate_cached = @simulate_cached;
    H.block_rmse_shifted = @block_rmse_shifted;
    H.dynamic_objective = @dynamic_objective;
    H.dynamic_metrics = @dynamic_metrics;
    H.decode_dynamic_params = @decode_dynamic_params;
    H.simulate_profile = @simulate_profile;
    H.run_one_algorithm = @run_one_algorithm;
    H.make_counted_residual = @make_counted_residual;
    H.make_counted_objective = @make_counted_objective;
    H.seeded_start = @seeded_start;
    H.conv_checkpoints = @conv_checkpoints;
    H.reset_counters = @reset_counters;
    H.get_counters = @get_counters;
    H.decode_plain = @decode_plain;
    H.make_plateau_observer = @make_plateau_observer;
    H.file_adler32 = @file_adler32;
    H.verify_code = @verify_code;
    H.verify_bundle = @verify_bundle;
    H.job_is_done = @job_is_done;
    H.make_row = @make_row;
    H.row_headers = @row_headers;
end

function c = get_counters()
    global R1_COUNTERS
    c = R1_COUNTERS;
end

function verify_code(codeDir, manifest)
    % Every file below the code folder must be listed in the manifest with the same byte count
    % and Adler-32, and nothing else may be there.
    listing = dir(fullfile(codeDir, '**', '*'));
    listing = listing(~[listing.isdir]);
    if numel(listing) ~= numel(manifest.code)
        error('R1:Frozen', 'The code folder holds %d files, the manifest lists %d.', numel(listing), numel(manifest.code));
    end
    for k = 1:numel(manifest.code)
        entry = manifest.code(k);
        pathName = fullfile(codeDir, strrep(entry.path, '/', filesep));
        if ~exist(pathName, 'file')
            error('R1:Frozen', 'Source file %s is missing.', entry.path);
        end
        [nBytes, adler] = file_adler32(pathName);
        if nBytes ~= entry.bytes || adler ~= entry.adler32
            error('R1:Frozen', 'Source file %s differs from the manifest; nothing is published.', entry.path);
        end
    end
end

function verify_config(configPath, manifest)
    % The configuration file must be listed in the launch manifest with the same byte count and
    % Adler-32: settings edited after the launcher wrote them are refused before anything runs
    % and before any finished job is skipped.
    [~, name, ext] = fileparts(configPath);
    k = find(strcmp({manifest.configs.file}, [name ext]));
    if numel(k) ~= 1
        error('R1:Frozen', 'Configuration %s is not listed exactly once in the launch manifest.', [name ext]);
    end
    [nBytes, adler] = file_adler32(configPath);
    if nBytes ~= manifest.configs(k).bytes || adler ~= manifest.configs(k).adler32
        error('R1:Frozen', 'Configuration %s differs from the launch manifest; nothing is run or skipped.', [name ext]);
    end
end

function verify_bundle(bundleDir, manifest, bundleName)
    k = find(strcmp({manifest.bundles.name}, bundleName));
    if numel(k) ~= 1
        error('R1:Frozen', 'Bundle %s is not listed exactly once in the manifest.', bundleName);
    end
    [nBytes, adler] = file_adler32(fullfile(bundleDir, bundleName));
    if nBytes ~= manifest.bundles(k).bytes || adler ~= manifest.bundles(k).adler32
        error('R1:Frozen', 'Bundle %s differs from the manifest; nothing is published.', bundleName);
    end
end

function [nBytes, adler] = file_adler32(pathName)
    % Adler-32 of a file (same value as zlib.adler32), exact in double arithmetic:
    %   A = 1 + sum(b) mod 65521,  B = sum of the running A mod 65521,  value = B*65536 + A.
    fid = fopen(pathName, 'r');
    if fid < 0
        error('R1:Frozen', 'Cannot open %s.', pathName);
    end
    bytes = fread(fid, Inf, '*uint8');
    fclose(fid);
    nBytes = numel(bytes);
    A = 1;
    B = 0;
    chunk = 2^20;                       % sum(w.*x) < 255*chunk^2/2 = 1.4e14, exact in double
    pos = 0;
    while pos < nBytes
        m = min(chunk, nBytes - pos);
        x = double(bytes(pos+1:pos+m));
        w = (m:-1:1)';
        B = mod(B + m * A + sum(w .* x), 65521);
        A = mod(A + sum(x), 65521);
        pos = pos + m;
    end
    adler = B * 65536 + A;
end

function tf = job_is_done(doneFile, outCsv, codeHash, configDigest, expectedRows)
    % A job counts as finished only if its completion record names this code, this configuration
    % and this row count, and the result table on disk is the one the record describes.
    tf = false;
    if ~exist(doneFile, 'file') || ~exist(outCsv, 'file'); return; end
    txt = fileread(doneFile);
    tokRows = regexp(txt, 'rows=(\d+)', 'tokens', 'once');
    tokHash = regexp(txt, 'code_hash=(\S+)', 'tokens', 'once');
    tokCfg = regexp(txt, 'config_digest=(\S+)', 'tokens', 'once');
    tokBytes = regexp(txt, 'csv_bytes=(\d+)', 'tokens', 'once');
    tokAdler = regexp(txt, 'csv_adler32=(\d+)', 'tokens', 'once');
    if isempty(tokRows) || isempty(tokHash) || isempty(tokCfg) || isempty(tokBytes) || isempty(tokAdler); return; end
    if str2double(tokRows{1}) ~= expectedRows || ~strcmp(tokHash{1}, codeHash) || ~strcmp(tokCfg{1}, configDigest)
        return;
    end
    [nBytes, adler] = file_adler32(outCsv);
    tf = nBytes == str2double(tokBytes{1}) && adler == str2double(tokAdler{1});
end

function write_csv_line(fid, values)
    for j = 1:numel(values)
        if j > 1; fprintf(fid, ','); end
        value = values{j};
        if isnumeric(value); value = num2str(value, '%.17g'); end
        if islogical(value); value = bool_text(value); end
        value = char(string(value));
        value = strrep(value, '"', '""');
        fprintf(fid, '"%s"', value);
    end
    fprintf(fid, '\n');
end

function out = fmt(value)
    if isempty(value) || ~isfinite(value)
        out = 'nan';
    else
        out = sprintf('%.17g', value);
    end
end

function out = fmt_vec(x)
    if isempty(x)
        out = '';
        return;
    end
    x = reshape(x, 1, []);
    parts = arrayfun(@(v) sprintf('%.17g', v), x, 'UniformOutput', false);
    out = strjoin(parts, ';');
end

function out = bool_text(value)
    if value
        out = 'true';
    else
        out = 'false';
    end
end

function write_text(pathName, text)
    fid = fopen(pathName, 'w');
    if fid < 0
        error('Cannot open %s for writing.', pathName);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%s', text);
end

function append_log(pathName, text)
    fid = fopen(pathName, 'a');
    if fid < 0
        error('Cannot open %s for writing.', pathName);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '[%s] %s\n', datestr(now, 31), text);
end

function text = sanitize_text(text)
    text = regexprep(char(string(text)), '[\r\n,"]+', ' ');
end
