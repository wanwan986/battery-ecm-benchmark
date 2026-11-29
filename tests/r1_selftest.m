function r1_selftest()
% Self-test of the functions of code/r1_driver.m.
%
% The self-test checks that deliberately faulty implementations ("mutants")
% trigger the expected failures.
% Run with:  matlab -nojvm -batch "addpath(<code>); addpath(<tests>); r1_selftest"
% R1_ROOT must point to the root of the repository.

    root = getenv('R1_ROOT');
    H = r1_driver('--handles');
    rng(20261116, 'twister');
    nPass = 0;
    nPenaltyMaskDiffers = 0;
    log = {};

    cfgDefault = H.complete_config(struct('arm_id', 'T', 'algorithms', {{'Original_RDEx'}}, 'jobs', struct([])));
    man = jsondecode(fileread(fullfile(root, 'bundles', 'bundle_manifest.json')));
    bundles = {'b_59294_10c_1C_dec.mat', 'b_60403_40c_1C_dec.mat', 'b_59690_25c_1C_dec.mat'};

    for bi = 1:numel(bundles)
        data = load(fullfile(root, 'bundles', bundles{bi}));
        rawBase = H.build_public_dynamic_base(data);

        % ---------- T0: simulate_cached returns the values of simulate_profile ----------
        cfg = cfgDefault;
        for model = {'model_1rc', 'model_2rc', 'model_3rc'}
            cfg.model = model{1};
            base = H.attach_caches(rawBase, cfg);
            cfgS = cfg; cfgS.constraint_mode = 'soft';
            task = H.build_task(base, cfgS, 'base');
            for q = 1:12
                x = task.lb + rand(1, task.dim) .* (task.ub - task.lb);
                [params, ~, ~] = H.decode_dynamic_params(task, x, false);
                vA = H.simulate_profile(task, task.train, params);
                vB = H.simulate_cached(task.train, params);
                must(isequal(vA, vB), 'T0 cached simulator differs from archived simulator (train)');
                for k = 1:numel(task.tests)
                    vA = H.simulate_profile(task, task.tests(k), params);
                    vB = H.simulate_cached(task.tests(k), params);
                    must(isequal(vA, vB), 'T0 cached simulator differs from archived simulator (test)');
                end
            end
            % mutant: a simulator that recomputes tau as R*C after a repair must differ
            pm = params; pm.tau = pm.tau * (1 + 1e-12);
            must(~isequal(H.simulate_cached(task.train, pm), H.simulate_cached(task.train, params)), ...
                'T0 mutant not detected: simulator ignores params.tau');
        end
        nPass = nPass + 1; log{end+1} = sprintf('T0 ok (%s)', bundles{bi}); %#ok<AGROW>

        % ---------- T1: objective_mode 'clean' against 'archived' at interior points ----------
        cfg = cfgDefault; cfg.model = 'model_2rc'; cfg.constraint_mode = 'soft';
        base = H.attach_caches(rawBase, cfg);
        cfgA = cfg; cfgA.objective_mode = 'archived';
        nChecked = 0; maxLeak = 0;
        for q = 1:40
            x = interior_point(cfg);
            for kind = {'base', 'pa_blockrobust'}
                tC = H.build_task(base, cfg, kind{1});
                tA = H.build_task(base, cfgA, kind{1});
                H.reset_counters();
                mC = H.metrics_r1(tC, x, true);
                mA = H.dynamic_metrics(tA, x);
                fA = H.dynamic_objective(tA, x);
                if mA.physical_penalty ~= 0
                    continue;      % only points where the penalty of objective_mode 'archived' is exactly zero
                end
                if strcmp(kind{1}, 'base')
                    must(mC.value == fA, 'T1 base objective differs from archived at an interior point');
                else
                    leak = fA - mC.value;
                    must(abs(leak - 0.01 * mA.max_voltage_error) <= 1e-13, ...
                        'T1 block-robust objective does not differ from archived by exactly 0.01*e_max');
                    must(leak > 1e-6, 'T1 mutant not detected: the clean block-robust objective contains the held-out term');
                    maxLeak = max(maxLeak, leak);
                end
                must(mC.train_rmse == mA.train_rmse && mC.mean_test_rmse == mA.mean_test_rmse ...
                    && mC.max_voltage_error == mA.max_voltage_error, 'T1 metrics differ from archived metrics');
                nChecked = nChecked + 1;
            end
        end
        must(nChecked >= 40, 'T1 too few interior points checked');
        nPass = nPass + 1; log{end+1} = sprintf('T1 ok (%s; %d comparisons; held-out term up to %.3g V)', bundles{bi}, nChecked, maxLeak); %#ok<AGROW>

        % ---------- T2: projection repair ----------
        cfg = cfgDefault; cfg.model = 'model_2rc'; cfg.constraint_mode = 'repair';
        base = H.attach_caches(rawBase, cfg);
        task = H.build_task(base, cfg, 'base');
        cfgS = cfg; cfgS.constraint_mode = 'soft';
        taskSoftPA = H.build_task(base, cfgS, 'pa_blockrobust');
        % (a) inside the window: identical to decode_dynamic_params with sorting
        for q = 1:20
            x = interior_point(cfg);
            [pR, nRep] = H.decode_repair(task, x);
            [pS, ~, ~] = H.decode_dynamic_params(taskSoftPA, x, true);
            must(nRep == 0 && isequal(pR.R, pS.R) && isequal(pR.C, pS.C) && isequal(pR.tau, pS.tau) && pR.R0 == pS.R0, ...
                'T2a repair changed a point that lies inside the window');
        end
        % (b) below the window: tau assigned exactly, resistance untouched, C = tau_min/R
        for q = 1:20
            x = interior_point(cfg);
            x(3) = log10(0.02) - x(2) - 0.3 * rand();          % branch 1: tau well below 0.2 s
            x = min(max(x, task.lb), task.ub);
            vals = 10 .^ x;
            if vals(2) * vals(3) >= cfg.tau_min; continue; end
            [pR, nRep] = H.decode_repair(task, x);
            must(nRep == 1, 'T2b repair count wrong');
            must(pR.tau(1) == cfg.tau_min, 'T2b repaired tau is not exactly tau_min');
            must(any(pR.R == vals(2)) && pR.R(1) == vals(2), 'T2b repair altered the branch resistance');
            must(pR.C(1) == cfg.tau_min / vals(2), 'T2b repaired capacitance is not tau_min/R');
            must(all(diff(pR.tau) >= 0), 'T2b branches not sorted');
            % mutant: C := tau_min*R would break the exact identity above
            must(pR.C(1) ~= cfg.tau_min * vals(2), 'T2b mutant not detected');
            % objective equals the objective at the projected genotype (soft mode, no penalty there)
            xProj = x; xProj(3) = log10(cfg.tau_min / vals(2));
            H.reset_counters();
            fRep = H.metrics_r1(task, x, false);
            taskSoft = H.build_task(base, cfgS, 'base');
            fProj = H.metrics_r1(taskSoft, xProj, false);
            must(abs(fRep.train_rmse - fProj.train_rmse) <= 1e-12, 'T2b repaired objective differs from projected point');
        end
        % (c) swapping the two branches of the genotype leaves the objective bit-identical
        for q = 1:20
            x = task.lb + rand(1, 5) .* (task.ub - task.lb);
            xs = x([1 4 5 2 3]);
            H.reset_counters();
            for kind = {'base', 'pa_blockrobust'}
                tk = H.build_task(base, cfg, kind{1});
                m1 = H.metrics_r1(tk, x, false);
                m2 = H.metrics_r1(tk, xs, false);
                must(m1.value == m2.value, 'T2c objective not invariant to branch permutation under repair');
            end
        end
        % (d) upper window edge
        taskU = task; taskU.tau_max = 10;
        x = [-3, -2, 4.5, -2.5, 4.9];
        [pU, nRepU] = H.decode_repair(taskU, x);
        must(nRepU == 2 && all(pU.tau == 10), 'T2d upper-edge repair not exact');
        % (e) window limits come from the configuration, not from a constant
        cfg1 = cfg; cfg1.tau_min = 1.0;
        task1 = H.build_task(H.attach_caches(rawBase, cfg1), cfg1, 'base');
        x = [-3, -3.5, 3.0, -3, 4.5];                 % tau1 = 10^-0.5 = 0.316 s
        p02 = H.decode_repair(task, x);
        p10 = H.decode_repair(task1, x);
        valsE = 10 .^ x;
        must(p02.tau(1) == valsE(2) * valsE(3) && p10.tau(1) == 1.0, 'T2e tau_min not taken from the configuration');
        cfgR = cfg; cfgR.R_branch_lb_log10 = -6;
        taskR = H.build_task(H.attach_caches(rawBase, cfgR), cfgR, 'base');
        must(isequal(taskR.lb, [-4, -6, 1, -6, 1]) && isequal(task.lb, [-4, -4, 1, -4, 1]), 'T2e resistance lower bound plumbing');
        for s = [198001, 198017, 300030]
            must(isequal(H.seeded_start(taskR, s), H.seeded_start(task, s)), ...
                'T2e relaxed resistance bound moved the least-squares start');
        end
        % (f) relaxed resistance bound: below R = tau_min/1e5 the repaired capacitance leaves the
        %     search box and the start projection cannot leave the flat region
        xW = [-3, -6, 5, -3, 4.5];                                  % R1 = 1e-6 ohm, C1 = 1e5 F: tau1 = 0.1 s
        pW = H.decode_repair(taskR, xW);
        must(pW.tau(1) == cfgR.tau_min && pW.R(1) == 10^(-6) && pW.C(1) == cfgR.tau_min / 10^(-6) && pW.C(1) > 1e5, ...
            'T2f repaired capacitance of a vanishing branch');
        xWp = H.project_start(taskR, xW);
        must(xWp(3) == taskR.ub(3) && xWp(2) + xWp(3) < log10(cfgR.tau_min), 'T2f start projection at a vanishing branch');
        % (g) analysis evaluator 'none': equal to the repair evaluator on admissible points, and it
        %     continues smoothly below the bound where the repair holds tau fixed
        cfgN = cfg; cfgN.constraint_mode = 'none';
        taskN = H.build_task(base, cfgN, 'base');
        H.reset_counters();
        for q = 1:10
            xa = interior_point(cfg);
            must(H.metrics_r1(taskN, xa, false).value == H.metrics_r1(task, xa, false).value, ...
                'T2g plain evaluator differs from the repair evaluator at an admissible point');
        end
        xf = interior_point(cfg);
        xf(3) = log10(cfg.tau_min) - xf(2);                         % branch 1 on the bound
        dlt = 1e-2;
        xDown = xf; xDown(2) = xDown(2) - dlt;                      % smaller R1 at the same genotype C1
        xFace = xDown; xFace(3) = xFace(3) + dlt;                   % the same R1 with tau1 back on the bound
        fRepDown = H.metrics_r1(task, xDown, false).value;
        must(abs(fRepDown - H.metrics_r1(taskN, xFace, false).value) < 1e-12, ...
            'T2g under repair a step to smaller R must be the move along the bound');
        must(abs(fRepDown - H.metrics_r1(taskN, xDown, false).value) > 1e-10, ...
            'T2g mutant not detected: plain evaluator does not go below the bound');
        % timing of one training-only evaluation (information only)
        xt = interior_point(cfg);
        tStart = tic;
        for q = 1:200
            H.metrics_r1(task, xt, false);
        end
        msPerEval = 1000 * toc(tStart) / 200;
        nPass = nPass + 1; log{end+1} = sprintf('T2 ok (%s; %d samples, %d distinct intervals, %.2f ms per evaluation)', ...
            bundles{bi}, base.train.n, numel(base.train.udt), msPerEval); %#ok<AGROW>

        % ---------- T3: training mask ----------
        cfgM = cfgDefault; cfgM.model = 'model_2rc'; cfgM.constraint_mode = 'repair'; cfgM.mask_soc_min = 0.05;
        baseM = H.attach_caches(rawBase, cfgM);
        baseF = H.attach_caches(rawBase, cfgDefault);
        row = man(strcmp({man.bundle}, bundles{bi}));
        must(baseM.train.n_mask == row.n_soc_ge_0p05, 'T3 mask count differs from the Python manifest');
        must(baseF.train.n_mask == baseF.train.n && all(baseF.train.mask), 'T3 default mask is not all-true');
        cfgM10 = cfgM; cfgM10.mask_soc_min = 0.10;
        baseM10 = H.attach_caches(rawBase, cfgM10);
        must(baseM10.train.n_mask == row.n_soc_ge_0p10, 'T3 mask count (0.10) differs from the Python manifest');
        for q = 1:10
            x = interior_point(cfgM);
            H.reset_counters();
            for kind = {'base', 'pa_blockrobust'}
                tM = H.build_task(baseM, cfgM, kind{1});
                tF = H.build_task(baseF, cfgDefault, kind{1});
                mM = H.metrics_r1(tM, x, false);
                mF = H.metrics_r1(tF, x, false);
                must(isequal(mM.train_err, mF.train_err) && mM.train_rmse == mF.train_rmse, 'T3 mask changed the simulation');
                eM = mF.train_err(baseM.train.mask);
                if strcmp(kind{1}, 'base')
                    must(mM.value == sqrt(mean(eM.^2)) + 10.0 * mM.physical_penalty, 'T3 masked base objective wrong');
                else
                    bl = ref_block_rmse(eM, 8);
                    must(mM.value == mean(bl) + 0.50 * std(bl) + 0.25 * max(bl) + 10.0 * mM.physical_penalty, ...
                        'T3 masked block-robust objective wrong');
                end
                if baseM.train.n_mask < baseM.train.n
                    % mutant: an objective that ignores the mask would equal the full-window value
                    must(mM.value ~= mF.value, 'T3 mutant not detected: mask has no effect on the objective');
                end
            end
        end
        % plausibility penalty: evaluated on the retained samples only
        xBad = [-1, -3, 3, -3, 4];            % R0 = 0.1 ohm: predicted voltage far below 1.5 V under load
        H.reset_counters();
        tMb = H.build_task(baseM, cfgM, 'base');
        tFb = H.build_task(baseF, cfgDefault, 'base');
        mMb = H.metrics_r1(tMb, xBad, false);
        mFb = H.metrics_r1(tFb, xBad, false);
        predF = H.simulate_cached(baseF.train, mFb.params);
        pm = predF(baseM.train.mask);
        sm = baseM.train.soc(baseM.train.mask);
        expectM = max(0, 1.5 - min(pm))^2 + max(0, max(pm) - 5.0)^2 + max(0, -0.05 - min(sm))^2 + max(0, max(sm) - 1.05)^2;
        expectF = max(0, 1.5 - min(predF))^2 + max(0, max(predF) - 5.0)^2 ...
            + max(0, -0.05 - min(baseF.train.soc))^2 + max(0, max(baseF.train.soc) - 1.05)^2;
        must(mMb.physical_penalty == expectM && mMb.physical_penalty > 0, 'T3 masked plausibility penalty wrong');
        must(mFb.physical_penalty == expectF, 'T3 full-window plausibility penalty wrong');
        cnt = H.get_counters();
        must(cnt.n_range_penalty_evals == 2, 'T3 plausibility-penalty counter wrong');
        if mMb.physical_penalty ~= mFb.physical_penalty
            nPenaltyMaskDiffers = nPenaltyMaskDiffers + 1;   % mutant "penalty ignores the mask" would be caught here
        end
        nPass = nPass + 1; log{end+1} = sprintf('T3 ok (%s; kept %d of %d samples)', bundles{bi}, baseM.train.n_mask, baseM.train.n); %#ok<AGROW>

        % ---------- T4: least-squares residual ----------
        cfg = cfgDefault; cfg.model = 'model_2rc'; cfg.constraint_mode = 'soft';
        base = H.attach_caches(rawBase, cfg);
        tC = H.build_task(base, cfg, 'base');
        cfgA = cfg; cfgA.objective_mode = 'archived';
        tA = H.build_task(base, cfgA, 'base');
        H.reset_counters();
        [rC, ~] = H.make_counted_residual(tC, 'always_append');
        [rA, ~] = H.make_counted_residual(tA, 'always_append');
        for q = 1:10
            x = interior_point(cfg);
            a = rA(x); c = rC(x);
            must(numel(c) == base.train.n + 1, 'T4 residual length');
            mA = H.dynamic_metrics(tA, x);
            if mA.physical_penalty == 0
                must(isequal(a, c), 'T4 clean residual differs from archived residual at an interior point');
            end
        end
        % positive penalty: last component, and exactly one simulation and one count per call
        cfgRp = cfgDefault; cfgRp.model = 'model_2rc'; cfgRp.constraint_mode = 'repair';
        tRp = H.build_task(baseF, cfgRp, 'base');
        H.reset_counters();
        [rP, getP] = H.make_counted_residual(tRp, 'always_append');
        resBad = rP(xBad);
        mBad = H.metrics_r1(tRp, xBad, false);
        cntP = H.get_counters();
        stP = getP();
        must(mBad.physical_penalty > 0 && resBad(end) == 10 * sqrt(mBad.physical_penalty), 'T4 penalty component of the residual');
        must(stP.eval_count == 1 && cntP.n_eval == 2, 'T4 one residual call must be one model evaluation');
        must(stP.best_value == mBad.value, 'T4 bookkeeping value must be the base objective');
        [rM, ~] = H.make_counted_residual(H.build_task(baseM, cfgM, 'base'), 'always_append');
        x = interior_point(cfgM);
        rm = rM(x);
        mM = H.metrics_r1(H.build_task(baseM, cfgM, 'base'), x, false);
        sM = max(std(baseM.train.voltage_v(baseM.train.mask)), 1e-3);
        must(numel(rm) == baseM.train.n_mask + 1 && isequal(rm(1:end-1), mM.train_err(baseM.train.mask) ./ sM) ...
            && rm(end) == 10 * sqrt(max(mM.physical_penalty, 0)), 'T4 masked residual wrong');
        nPass = nPass + 1; log{end+1} = sprintf('T4 ok (%s)', bundles{bi}); %#ok<AGROW>

        % ---------- T5: block partition and noise ----------
        e = randn(1000 + bi, 1);
        must(isequal(H.block_rmse_shifted(e, 8, 0), ref_block_rmse(e, 8)), 'T5 block_rmse_shifted(.,8,0) differs from block_rmse');
        must(~isequal(H.block_rmse_shifted(e, 8, 0.25), ref_block_rmse(e, 8)), 'T5 mutant not detected: shift ignored');
        must(numel(H.block_rmse_shifted(e, 6, 0)) == 6 && numel(H.block_rmse_shifted(e, 10, 0)) == 10, 'T5 block count');
        % signed oracle: 16 samples, 4 blocks, shift of a quarter block = one sample towards earlier indices
        e16 = (1:16)';
        rmsOf = @(v) sqrt(mean(v.^2));
        expectP = [rmsOf([2 3 4 5]), rmsOf([6 7 8 9]), rmsOf([10 11 12 13]), rmsOf([14 15 16 1])];
        expectM = [rmsOf([16 1 2 3]), rmsOf([4 5 6 7]), rmsOf([8 9 10 11]), rmsOf([12 13 14 15])];
        must(isequal(H.block_rmse_shifted(e16, 4, 0.25), expectP), 'T5 positive block shift has the wrong sign or size');
        must(isequal(H.block_rmse_shifted(e16, 4, -0.25), expectM), 'T5 negative block shift has the wrong sign or size');
        nb1 = H.apply_train_noise(baseF, 'gauss', 1e-3, 310123);
        nb2 = H.apply_train_noise(baseF, 'gauss', 1e-3, 310123);
        nb3 = H.apply_train_noise(baseF, 'gauss', 1e-3, 310124);
        d1 = nb1.train.voltage_v - baseF.train.voltage_v;
        must(isequal(nb1.train.voltage_v, nb2.train.voltage_v) && ~isequal(nb1.train.voltage_v, nb3.train.voltage_v), 'T5 noise seeding');
        must(abs(std(d1) - 1e-3) < 5e-5, 'T5 Gaussian noise scale');
        nq = H.apply_train_noise(baseF, 'quant', 1e-3, nan);
        must(max(abs(nq.train.voltage_v / 1e-3 - round(nq.train.voltage_v / 1e-3))) < 1e-9, 'T5 quantisation');
        must(isequal(nb1.train.current_a, baseF.train.current_a) && isequal(nb1.tests(1).voltage_v, baseF.tests(1).voltage_v), ...
            'T5 noise touched something other than the training voltage');
        nPass = nPass + 1; log{end+1} = sprintf('T5 ok (%s)', bundles{bi}); %#ok<AGROW>

        % ---------- T7: starting point of the derivative-based solver under repair ----------
        cfg2 = cfgDefault; cfg2.model = 'model_2rc'; cfg2.constraint_mode = 'repair'; cfg2.tau_min = 2.0;
        base2 = H.attach_caches(rawBase, cfg2);
        task2 = H.build_task(base2, cfg2, 'base');
        H.reset_counters();
        [rf, ~] = H.make_counted_residual(task2, 'always_append');
        nProj = 0; nFlatChecked = 0;
        for s = 1:30
            x0 = H.seeded_start(task2, 198000 + s);
            xp = H.project_start(task2, x0);
            must(isequal(xp([1 2 4]), x0([1 2 4])), 'T7 projection altered a resistance');
            p0 = H.decode_repair(task2, x0);
            pp = H.decode_repair(task2, xp);
            must(max(abs(pp.tau ./ p0.tau - 1)) < 1e-12 && isequal(pp.R, p0.R), 'T7 projection changed the phenotype');
            logTau0 = x0(2:2:end) + x0(3:2:end);
            j = find(logTau0 < log10(cfg2.tau_min), 1);
            if ~isempty(j)
                nProj = nProj + 1;
                iC = 2 * j + 1;
                e = zeros(1, 5); e(iC) = 1e-6;
                dIn = rf(xp + e) - rf(xp);
                must(any(dIn ~= 0), 'T7 projected start does not see the time constant');
                if log10(cfg2.tau_min) - logTau0(j) > 1e-3
                    dOut = rf(x0 + e) - rf(x0);
                    must(all(dOut == 0), 'T7 raw start expected to lie in the flat region of the repair');
                    nFlatChecked = nFlatChecked + 1;
                end
            else
                must(isequal(xp, x0), 'T7 projection moved an admissible start');
            end
        end
        must(nProj >= 20 && nFlatChecked >= 15, 'T7 expected most seeded starts below tau_min = 2 s');
        cfgS2 = cfg2; cfgS2.constraint_mode = 'soft';
        must(isequal(H.project_start(H.build_task(base2, cfgS2, 'base'), x0), x0), 'T7 projection active in soft mode');
        cfgA2 = cfgDefault; cfgA2.objective_mode = 'archived'; cfgA2.constraint_mode = 'soft';
        must(isequal(H.project_start(H.build_task(H.attach_caches(rawBase, cfgA2), cfgA2, 'base'), x0), x0), ...
            'T7 projection active in archived mode');
        nPass = nPass + 1; log{end+1} = sprintf('T7 ok (%s; %d of 30 starts projected)', bundles{bi}, nProj); %#ok<AGROW>
    end
    must(nPenaltyMaskDiffers >= 1, 'T3 no bundle distinguishes the masked from the full-window plausibility penalty');

    % ---------- T6: no held-out quantity can reach the optimisation (one bundle, all configurations) ----------
    data = load(fullfile(root, 'bundles', bundles{1}));
    rawBase = H.build_public_dynamic_base(data);
    pert = rawBase;
    for k = 1:numel(pert.tests)
        pert.tests(k).voltage_v = 3 * pert.tests(k).voltage_v + 1;     % perturbed held-out voltages
        pert.tests(k).current_a = -2 * pert.tests(k).current_a;
        pert.tests(k).soc0 = 0.5;
    end
    codeDir = fullfile(root, 'code');
    proxyDir = fullfile(codeDir, 'proxy');
    alg2025Root = fullfile(codeDir, 'algorithms', 'cec2025');
    alg2017Dir = fullfile(codeDir, 'algorithms', 'cec2017');
    basePath = path;
    algNames = {'Original_RDEx', 'PA_RDEx_dynamic_blockrobust', 'PA_RDEx_dynamic_hybrid_lsq', 'lsqnonlin_reference', ...
        'RDE', 'L_SRTDE', 'mLSHADE_LR', 'JSO', 'L_SHADE', 'LSHADE_SPACMA', 'PSO_basic'};
    % configurations whose optimizer implementation is not in the code folder are left out and named at the end
    present = true(1, numel(algNames));
    for a = 1:numel(algNames)
        alg = H.alg_spec(algNames{a}, alg2025Root);
        switch alg.kind
            case {'proxy2025', 'hybrid_lsq'}
                present(a) = exist(fullfile(alg.source, [alg.entry '.m']), 'file') == 2;
            case 'generic2017'
                present(a) = exist(fullfile(alg2017Dir, [alg.entry '.m']), 'file') == 2;
        end
    end
    absent = algNames(~present);
    algNames = algNames(present);
    nLeakRuns = 0; nObserved = 0;
    for mode = {'repair', 'soft'}
        cfgL = cfgDefault; cfgL.model = 'model_2rc'; cfgL.max_fes = 420; cfgL.constraint_mode = mode{1};
        baseL = H.attach_caches(rawBase, cfgL);
        baseQ = H.attach_caches(pert, cfgL);
        % every scalar objective and every residual vector, at points with and without penalties
        for kind = {'base', 'pa_blockrobust'}
            tL = H.build_task(baseL, cfgL, kind{1});
            tQ = H.build_task(baseQ, cfgL, kind{1});
            [rfL, ~] = H.make_counted_residual(tL, 'always_append');
            [rfQ, ~] = H.make_counted_residual(tQ, 'always_append');
            for q = 1:25
                x = tL.lb + rand(1, tL.dim) .* (tL.ub - tL.lb);
                must(isequal(tL.fobj(x), tQ.fobj(x)) && isequal(rfL(x), rfQ(x)), ...
                    'T6 held-out data changed an objective value or a residual vector');
            end
        end
        for a = 1:numel(algNames)
            alg = H.alg_spec(algNames{a}, alg2025Root);
            H.reset_counters();
            r1 = H.run_one_algorithm(alg, H.build_task(baseL, cfgL, alg.objective_kind), cfgL, 424242, proxyDir, alg2017Dir, basePath);
            cnt = H.get_counters();
            r2 = H.run_one_algorithm(alg, H.build_task(baseQ, cfgL, alg.objective_kind), cfgL, 424242, proxyDir, alg2017Dir, basePath);
            must(strcmp(r1.status, 'ok') && strcmp(r2.status, 'ok'), ['T6 run failed: ' algNames{a} ' ' r1.blocker ' ' r2.blocker]);
            must(isequal(r1.best_x, r2.best_x) && isequal(r1.final_objective, r2.final_objective) ...
                && isequal(r1.conv_best, r2.conv_best) && isequal(r1.actual_evals, r2.actual_evals), ...
                ['T6 held-out data changed the optimisation of ' algNames{a} ' (' mode{1} ')']);
            nLeakRuns = nLeakRuns + 1;
            % T10 accounting identities: evaluations charged to the budget against all objective calls
            switch alg.kind
                case 'lsqnonlin'
                    must(cnt.n_eval == r1.actual_evals + 1, 'T10 lsqnonlin: one reporting evaluation expected beyond the budget');
                case 'hybrid_lsq'
                    must(cnt.n_eval == r1.actual_evals + 3, 'T10 hybrid: two acceptance evaluations and one reporting evaluation expected');
                    must(r1.hybrid_global_evals + r1.hybrid_local_evals == r1.actual_evals, 'T10 hybrid stage accounting');
                    must(isequal(r1.hybrid_local_accepted, r1.hybrid_base_local <= r1.hybrid_base_global), 'T10 hybrid acceptance record');
                    must(max(r1.report_conv_fe) == r1.hybrid_global_evals, 'T10 hybrid reported trace must stop at the global stage');
                otherwise
                    must(cnt.n_eval == r1.actual_evals, ['T10 evaluation count of ' algNames{a} ' differs from the objective calls']);
            end
            % T8 the plateau observer only observes
            if any(strcmp(alg.kind, {'lsqnonlin', 'hybrid_lsq'}))
                cfgO = cfgL; cfgO.lsq_observer = false;
                r3 = H.run_one_algorithm(alg, H.build_task(baseL, cfgO, alg.objective_kind), cfgO, 424242, proxyDir, alg2017Dir, basePath);
                must(isequal(r1.best_x, r3.best_x) && isequal(r1.final_objective, r3.final_objective) ...
                    && isequal(r1.conv_best, r3.conv_best) && isequal(r1.actual_evals, r3.actual_evals) ...
                    && isequal(r1.lsq_exitflag, r3.lsq_exitflag) && isequal(r1.lsq_iterations, r3.lsq_iterations), ...
                    ['T8 the observer changed the result of ' algNames{a}]);
                must(isnan(r3.observed.n_iter), 'T8 observer reported although switched off');
                if strcmp(mode{1}, 'repair')
                    must(r1.observed.n_iter >= 1 && r1.observed.n_in_plateau <= r1.observed.n_iter, 'T8 observer counts implausible');
                    nObserved = nObserved + 1;
                else
                    must(isnan(r1.observed.n_iter), 'T8 observer attached outside repair mode');
                end
            end
        end
    end
    must(nObserved == 2, 'T8 observer expected for lsqnonlin and the hybrid in repair mode');

    % ---------- T9: training voltages outside the training window cannot reach the optimisation ----------
    cfgW = cfgDefault; cfgW.model = 'model_2rc'; cfgW.max_fes = 420; cfgW.mask_soc_min = 0.05;
    data40 = load(fullfile(root, 'bundles', bundles{2}));          % 40 degC record with a long low-SOC tail
    raw40 = H.build_public_dynamic_base(data40);
    baseW = H.attach_caches(raw40, cfgW);
    pertW = raw40;
    outside = ~baseW.train.mask;
    must(nnz(outside) > 1000, 'T9 fixture has no excluded samples');
    pertW.train.voltage_v(outside) = 9 - 2 * pertW.train.voltage_v(outside);       % perturbed training voltages outside the window
    baseWQ = H.attach_caches(pertW, cfgW);
    nWindowRuns = 0;
    for a = 1:numel(algNames)
        alg = H.alg_spec(algNames{a}, alg2025Root);
        H.reset_counters();
        r1 = H.run_one_algorithm(alg, H.build_task(baseW, cfgW, alg.objective_kind), cfgW, 424242, proxyDir, alg2017Dir, basePath);
        r2 = H.run_one_algorithm(alg, H.build_task(baseWQ, cfgW, alg.objective_kind), cfgW, 424242, proxyDir, alg2017Dir, basePath);
        must(strcmp(r1.status, 'ok') && strcmp(r2.status, 'ok'), ['T9 run failed: ' algNames{a}]);
        must(isequal(r1.best_x, r2.best_x) && isequal(r1.final_objective, r2.final_objective) && isequal(r1.conv_best, r2.conv_best), ...
            ['T9 voltages outside the training window changed the optimisation of ' algNames{a}]);
        nWindowRuns = nWindowRuns + 1;
    end
    % mutant: without the mask the same corruption must change the result
    cfgNoMask = cfgW; cfgNoMask.mask_soc_min = [];
    alg = H.alg_spec('Original_RDEx', alg2025Root);
    r1 = H.run_one_algorithm(alg, H.build_task(H.attach_caches(raw40, cfgNoMask), cfgNoMask, 'base'), cfgNoMask, 424242, proxyDir, alg2017Dir, basePath);
    r2 = H.run_one_algorithm(alg, H.build_task(H.attach_caches(pertW, cfgNoMask), cfgNoMask, 'base'), cfgNoMask, 424242, proxyDir, alg2017Dir, basePath);
    must(~isequal(r1.best_x, r2.best_x), 'T9 mutant not detected: the test cannot see a dependence on excluded samples');
    path(basePath);
    nPass = nPass + 1; log{end+1} = sprintf('T9 ok (%d paired runs with corrupted voltages outside the training window)', nWindowRuns);

    % ---------- T11: file checksum and resume validation ----------
    tmpDir = tempname; mkdir(tmpDir);
    fW = fullfile(tmpDir, 'w.bin');
    fid = fopen(fW, 'w'); fwrite(fid, uint8('Wikipedia')); fclose(fid);
    [nB, aV] = H.file_adler32(fW);
    must(nB == 9 && aV == 300286872, 'T11 Adler-32 of the reference string');       % 0x11E60398
    rng(5, 'twister');
    big = uint8(randi([0 255], 3 * 2^20 + 12345, 1));
    fB = fullfile(tmpDir, 'b.bin');
    fid = fopen(fB, 'w'); fwrite(fid, big); fclose(fid);
    A = 1; B = 0;
    for k = 1:numel(big)
        A = A + double(big(k)); if A >= 65521; A = A - 65521; end
        B = B + A; if B >= 65521; B = B - 65521; end
    end
    [nB, aV] = H.file_adler32(fB);
    must(nB == numel(big) && aV == B * 65536 + A, 'T11 chunked Adler-32 differs from the byte-by-byte definition');
    big(1234567) = bitxor(big(1234567), uint8(1));
    fid = fopen(fB, 'w'); fwrite(fid, big); fclose(fid);
    [~, aV2] = H.file_adler32(fB);
    must(aV2 ~= aV, 'T11 a flipped bit must change the checksum');

    csvF = fullfile(tmpDir, 'job.csv'); doneF = [csvF '.done'];
    body = sprintf('"h1","h2"\n"1","2"\n"3","4"\n');
    fid = fopen(csvF, 'w'); fprintf(fid, '%s', body); fclose(fid);
    [cB, cA] = H.file_adler32(csvF);
    marker = @(rows, hash, dig, nb, ad) sprintf('rows=%d\ncode_hash=%s\nconfig_digest=%s\ncsv_bytes=%d\ncsv_adler32=%d\n', rows, hash, dig, nb, ad);
    put(doneF, marker(2, 'hashA', 'digA', cB, cA));
    must(H.job_is_done(doneF, csvF, 'hashA', 'digA', 2), 'T11 a consistent job must count as finished');
    must(~H.job_is_done(doneF, csvF, 'hashB', 'digA', 2), 'T11 other code must not be accepted');
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digB', 2), 'T11 other configuration must not be accepted');
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digA', 3), 'T11 other row count must not be accepted');
    put(csvF, sprintf('"h1","h2"\n"1","2"\n'));                                   % truncated table
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digA', 2), 'T11 a truncated table must not be accepted');
    put(csvF, sprintf('"h1","h2"\n"1","2"\n"3","5"\n'));                           % same length, other content
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digA', 2), 'T11 a substituted table of the same length must not be accepted');
    delete(csvF);
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digA', 2), 'T11 a missing table must not be accepted');
    put(doneF, sprintf('rows=2\ncode_hash=hashA\n'));                              % completion record without configuration digest and table checksum
    put(csvF, body);
    must(~H.job_is_done(doneF, csvF, 'hashA', 'digA', 2), 'T11 an incomplete completion record must not be accepted');
    rmdir(tmpDir, 's');
    nPass = nPass + 1; log{end+1} = 'T11 ok (Adler-32 against its definition; resume validation rejects 7 kinds of mismatch)';
    % mutant: the block-robust objective of objective_mode 'archived' reads the held-out records and must be caught
    cfgA = cfgDefault; cfgA.model = 'model_2rc'; cfgA.max_fes = 420; cfgA.objective_mode = 'archived'; cfgA.constraint_mode = 'soft';
    alg = H.alg_spec('PA_RDEx_dynamic_blockrobust', alg2025Root);
    r1 = H.run_one_algorithm(alg, H.build_task(H.attach_caches(rawBase, cfgA), cfgA, alg.objective_kind), cfgA, 424242, proxyDir, alg2017Dir, basePath);
    r2 = H.run_one_algorithm(alg, H.build_task(H.attach_caches(pert, cfgA), cfgA, alg.objective_kind), cfgA, 424242, proxyDir, alg2017Dir, basePath);
    must(strcmp(r1.status, 'ok') && strcmp(r2.status, 'ok'), 'T6 archived-mode run failed');
    must(~isequal(r1.best_x, r2.best_x), 'T6 mutant not detected: the test cannot see a held-out leak');
    path(basePath);
    nPass = nPass + 1; log{end+1} = sprintf('T6 ok (%d paired runs, %d configurations x 2 constraint modes; archived objective caught)', nLeakRuns, numel(algNames));

    fprintf('%s\n', log{:});
    if ~isempty(absent)
        fprintf('not run, no implementation in the code folder: %s\n', strjoin(absent, ', '));
    end
    fprintf('R1 SELFTEST PASSED: %d test groups\n', nPass);
end

function x = interior_point(cfg)
    % A point with both time constants inside [1, 100] s and tau1 < tau2 (no penalty, no repair).
    R0 = -3.3 + 0.6 * rand();
    R1 = -3.6 + 0.8 * rand();
    R2 = -3.6 + 0.8 * rand();
    t1 = log10(max(cfg.tau_min, 0.2) * 5) + 0.5 * rand();
    t2 = t1 + 0.3 + 0.8 * rand();
    x = [R0, R1, t1 - R1, R2, t2 - R2];
end

function blocks = ref_block_rmse(err, nBlocks)
    % Root-mean-square error in consecutive blocks, written out separately from the driver.
    n = numel(err);
    edges = round(linspace(1, n + 1, nBlocks + 1));
    blocks = nan(1, nBlocks);
    for b = 1:nBlocks
        idx = edges(b):(edges(b+1)-1);
        idx = idx(idx >= 1 & idx <= n);
        blocks(b) = sqrt(mean(err(idx).^2));
    end
end

function must(cond, msg)
    if ~cond
        error('R1:SelfTest', 'SELFTEST FAILED: %s', msg);
    end
end

function put(pathName, text)
    fid = fopen(pathName, 'w');
    fprintf(fid, '%s', text);
    fclose(fid);
end
