function varargout = r1_certify(armList, tag)
% Constrained first-order check of the returned least-squares solutions.
% The run tables and the bundles are read and not changed.
%
% Why a separate evaluator.  The run code enforces the time-constant bound by projecting the
% decoded parameters (repair).  That map has a kink on the bound and is flat beyond it, so finite
% differences of it are not derivatives of the constrained problem.  Everything here therefore
% evaluates the model WITHOUT repair (constraint_mode 'none': no clipping, no projection, no decode
% penalty) and treats the bound as an exact linear constraint in the coordinates
% x = log10([R0, R1, C1, R2, C2, ...]):   log10 R_j + log10 C_j >= log10 tau_min.
%
% The decision quantity is the criticality measure
%     chi(x) = max { -g'd :  x + d feasible,  |d_j| <= 1 decade for every coordinate }      [volts]
% with g the gradient of the base training objective (volts per decade, central differences) and
% "feasible" meaning the box and the time-constant constraints.  chi is the largest first-order
% decrease of the objective that any feasible move of at most one decade per coordinate can
% obtain.  It is zero exactly at first-order stationary points, it needs no decision about which
% constraints count as active, and a point that sits slightly inside a bound is charged for the
% decrease still available on the way to that bound.  The problem separates into one interval for
% R0 and one small polygon per branch, so chi is computed exactly by vertex enumeration.
% A point is called first-order stationary when chi <= CHI_TOL = 1e-5 V (10 microvolts).
%
% For every lsqnonlin and hybrid run of the listed repair-mode arms:
%   1. chi at the RETURNED point; as a diagnostic also the classical KKT residual with non-negative
%      least-squares multipliers on the constraints within 1e-6 decades of their limit (the
%      multiplier of a time-constant constraint is the local sensitivity of the objective to that
%      bound, in volts per decade; it is not the gain of relaxing the bound by a decade);
%   2. one-sided slope of the base objective along log10 C_j (R_j fixed) at every branch whose time
%      constant sits at the bound, step h = 1e-3 from the returned value;
%   3. constrained polish from the returned phenotype: fmincon (SQP, central differences) on the
%      run's own sum of squared scaled residuals, box plus linear constraints, at most 600
%      evaluations; then chi and the KKT diagnostic at the polished point;
%   4. a status of the polish:
%        polished          the solver stopped normally, the polished point is feasible, its chi is
%                          at most CHI_TOL, the base objective did not get worse and the
%                          plausibility penalty is zero at both ends
%        not_converged     anything else that was polished (no statement is made for the run)
%        vanishing_branch  a branch resistance lies below tau_min/C_max (arm A2_Rlb1e-6):
%                          its time constant is fixed at the bound by construction; no polish
%        junction          the polish ended where the two-dimensional admissible set meets the
%                          vanishing-branch segment (no statement is made for the run)
%   5. a separate classification of the returned point (returned_check): stationary, not_stationary,
%      not_assessed_junction (the returned point is on that junction: the admissible set is not the
%      polygon there), not_assessed_penalty (plausibility penalty active: the objective is not
%      smooth), or vanishing_branch.
% What a 'polished' row supports: the polished point is a numerically first-order-converged
% solution of the constrained problem, and the recorded differences say how far the returned
% solution is from it in training objective and held-out error.  First-order stationarity is not
% optimality.  The raw outcome of the polish is always recorded, with signed changes.
% Every row carries the code hash and the configuration digest of its source row, and a tag of
% this file (bytes and Adler-32).
%
% Output: <R1_ROOT>/certify/certify_<tag>.csv, one row per run, 17 significant digits.
% Usage : r1_certify('A2_tau1,A2_tau2', 'check') writes certify/certify_check.csv;
%         r1_certify('--handles') returns handles to the local functions.

    if strcmp(armList, '--handles')
        varargout{1} = struct('polish', @polish, 'slopes', @slopes_at_bound, 'classify', @classify, ...
            'certify_one', @certify_one, 'default_options', @default_options, 'kkt', @kkt_residual, ...
            'chi', @criticality, 'branch_lp', @branch_lp, 'gradient', @gradient_central, 'chi_tol', chi_tol());
        return;
    end
    root = getenv('R1_ROOT');
    H = r1_driver('--handles');
    arms = strsplit(armList, ',');
    outDir = fullfile(root, 'certify');
    if ~isfolder(outDir); [~, ~] = mkdir(outDir); end
    outCsv = fullfile(outDir, sprintf('certify_%s.csv', tag));
    fid = fopen([outCsv '.partial'], 'w');
    rev = revision_tag(H);
    headers = {'arm_id','cell_id','temp_label','algorithm','seed','code_hash','config_digest','analysis_revision','tau_min', ...
        'status_certificate','n_tau_at_bound','returned_check','returned_stationary','chi_returned_v', ...
        'kkt_returned_v_per_decade','kkt_comp_returned_v','lambda_tau_returned','slopes_v_per_decade','min_slope', ...
        'f_base_returned','f_base_polished','dF_base','sse_returned','sse_polished','dSSE','penalty_returned','penalty_polished', ...
        'train_rmse_obj_run_table','remap_error','mean_test_rmse_run_table','mean_test_rmse_returned','mean_test_rmse_polished', ...
        'drive_short_polished','drive_mid_polished','drive_long_polished','polish_evals','polish_exitflag', ...
        'polish_firstorderopt_solver','chi_polished_v','kkt_polished_v_per_decade','kkt_comp_polished_v','constraint_violation_polished','lambda_tau_solver', ...
        'lambda_tau_polished','polished_tau_at_bound','vanishing_branch_max_voltage','pol_R0','pol_R','pol_C','pol_tau','polished_x'};
    write_line(fid, headers);
    H.reset_counters();
    nDone = 0;
    for ai = 1:numel(arms)
        arm = strtrim(arms{ai});
        files = dir(fullfile(root, 'runs', arm, [arm '__cell*.csv']));
        for fi = 1:numel(files)
            T = read_runs(fullfile(files(fi).folder, files(fi).name));
            keep = (strcmp(T.algorithm, 'lsqnonlin_reference') | strcmp(T.algorithm, 'PA_RDEx_dynamic_hybrid_lsq')) ...
                & strcmp(T.constraint_mode, 'repair') & strcmp(T.status, 'ok');
            idx = find(keep);
            if isempty(idx); continue; end
            r1 = idx(1);
            cfg = struct('arm_id', arm, 'algorithms', {{'lsqnonlin_reference'}}, 'jobs', struct([]), ...
                'objective_mode', 'clean', 'constraint_mode', 'none', 'model', T.model{r1}, ...
                'tau_min', str2double(T.tau_min{r1}), 'R_branch_lb_log10', str2double(T.R_branch_lb_log10{r1}), ...
                'max_fes', str2double(T.max_fes{r1}));
            if ~isempty(T.mask_soc_min{r1})
                cfg.mask_soc_min = str2double(T.mask_soc_min{r1});
            end
            cfg = H.complete_config(cfg);
            data = load(fullfile(root, 'bundles', T.bundle{r1}));
            cleanBase = H.attach_caches(H.build_public_dynamic_base(data), cfg);
            for q = 1:numel(idx)
                r = idx(q);
                base = cleanBase;
                if ~strcmp(T.noise_kind{r}, 'none')
                    base = H.apply_train_noise(cleanBase, T.noise_kind{r}, str2double(T.noise_param{r}), str2double(T.noise_seed{r}));
                end
                task = H.build_task(base, cfg, 'base');
                phen = struct('R0', str2double(T.phen_R0{r}), 'R', vec(T.phen_R{r}), 'C', vec(T.phen_C{r}), 'tau', vec(T.phen_tau{r}));
                c = certify_one(H, task, phen, str2double(T.train_rmse_obj{r}));
                row = {arm, T.cell_id{r}, T.temp_label{r}, T.algorithm{r}, T.seed{r}, T.code_hash{r}, T.config_digest{r}, rev, g(task.tau_min), ...
                    c.status, c.n_at_bound, c.returned_check, bt(c.returned_stationary), g(c.chi_returned), ...
                    g(c.kkt_returned), g(c.comp_returned), gv(c.lambda_returned), gv(c.slopes), g(c.min_slope), ...
                    g(c.f0), g(c.fp), g(c.f0 - c.fp), g(c.sse0), g(c.ssep), g(c.sse0 - c.ssep), g(c.penalty0), g(c.penaltyp), ...
                    T.train_rmse_obj{r}, g(c.remap_error), T.mean_test_rmse{r}, g(c.test0), g(c.testp), ...
                    g(c.drive_p(1)), g(c.drive_p(2)), g(c.drive_p(3)), g(c.evals), g(c.exitflag), ...
                    g(c.firstorderopt), g(c.chi_polished), g(c.kkt_polished), g(c.comp_polished), g(c.violation), gv(c.lambda), ...
                    gv(c.lambda_polished), bt(c.polished_at_bound), g(c.vanishing_voltage), ...
                    g(c.pol.R0), gv(c.pol.R), gv(c.pol.C), gv(c.pol.tau), gv(c.xp)};
                write_line(fid, row);
                nDone = nDone + 1;
            end
        end
        fprintf('certified arm %s (%d runs so far)\n', arm, nDone);
    end
    fclose(fid);
    movefile([outCsv '.partial'], outCsv, 'f');
    fprintf('R1 CERTIFY DONE %s rows=%d\n', tag, nDone);
end

function tag = revision_tag(H)
    % <bytes>-<Adler-32> of this file
    [nBytes, adler] = H.file_adler32([mfilename('fullpath') '.m']);
    tag = sprintf('%d-%08x', nBytes, uint32(adler));
end

function t = chi_tol()
    t = 1e-5;       % volts: no feasible move of at most one decade per coordinate gains more than 10 microvolts to first order
end

% ---------------------------------------------------------------------------------------
function c = certify_one(H, task, phen, trainRmseObjRow, opts)
    % task must use constraint_mode 'none'; phen is the returned phenotype (sorted by tau).
    % opts (optional): fmincon options in place of default_options().
    assert(strcmp(task.constraint_mode, 'none'), 'the certificate needs the unprojected evaluator');
    if nargin < 5; opts = default_options(); end
    nB = numel(phen.R);
    xg = zeros(1, task.dim);
    xg(1) = log10(phen.R0);
    for j = 1:nB
        xg(2 * j) = log10(phen.R(j));
        xg(2 * j + 1) = log10(phen.C(j));
    end
    m0 = H.metrics_r1(task, xg, true);
    scale = max(std(task.train.voltage_v(task.train.mask)), 1e-3);
    sseOf = @(m) sum((m.train_err(task.train.mask) ./ scale).^2) + 100 * m.physical_penalty;
    fBase = @(x) getfield(H.metrics_r1(task, x, false), 'value'); %#ok<GFLD>
    logTauMin = log10(task.tau_min);
    cMaxLog = task.ub(3);                                  % capacitance ceiling of the search box
    c = struct();
    c.remap_error = abs(m0.train_rmse_obj - trainRmseObjRow);
    c.f0 = m0.value; c.sse0 = sseOf(m0); c.test0 = m0.mean_test_rmse; c.penalty0 = m0.physical_penalty;
    c.fp = nan; c.ssep = nan; c.testp = nan; c.drive_p = nan(1, 3); c.penaltyp = nan;
    c.evals = nan; c.exitflag = nan; c.firstorderopt = nan; c.lambda = nan(1, nB);
    c.chi_returned = nan; c.kkt_returned = nan; c.comp_returned = nan; c.returned_stationary = false; c.lambda_returned = nan(1, nB);
    c.chi_polished = nan; c.kkt_polished = nan; c.comp_polished = nan; c.lambda_polished = nan(1, nB); c.violation = nan;
    c.polished_at_bound = false; c.vanishing_voltage = nan; c.pol = phen; c.xp = xg;
    atBound = find(phen.tau <= task.tau_min * 10^(1e-3));
    c.n_at_bound = numel(atBound);
    kind = classify(phen, task.tau_min, 10^cMaxLog);
    if strcmp(kind, 'vanishing_branch')
        c.status = 'vanishing_branch';
        c.returned_check = 'vanishing_branch';
        jv = phen.C > 10^cMaxLog * (1 + 1e-9);
        c.vanishing_voltage = max(phen.R(jv)) * max(abs(task.train.current_a));
        c.slopes = nan(1, numel(atBound)); c.min_slope = nan;
        return;
    end
    % ---- the returned point ----------------------------------------------------------------
    g0 = gradient_central(fBase, xg);
    c.chi_returned = criticality(g0, xg, task.lb, task.ub, logTauMin);
    k0 = kkt_residual(g0, xg, task.lb, task.ub, logTauMin);
    c.kkt_returned = k0.residual;
    c.comp_returned = k0.comp_gap;
    c.lambda_returned = k0.lambda_tau;
    if at_junction(phen, task.tau_min, 10^cMaxLog)
        c.returned_check = 'not_assessed_junction';
    elseif m0.physical_penalty > 0
        c.returned_check = 'not_assessed_penalty';
    elseif isfinite(c.chi_returned) && c.chi_returned <= chi_tol()
        c.returned_check = 'stationary';
    else
        c.returned_check = 'not_stationary';
    end
    c.returned_stationary = strcmp(c.returned_check, 'stationary');
    c.slopes = slopes_at_bound(fBase, xg, atBound, cMaxLog, 1e-3);
    c.min_slope = min([c.slopes, inf]);

    % ---- the polish -------------------------------------------------------------------------
    A = zeros(nB, task.dim);
    for j = 1:nB
        A(j, 2 * j) = -1;
        A(j, 2 * j + 1) = -1;
    end
    b = -logTauMin * ones(nB, 1);
    [xp, out] = polish(@(x) sseOf(H.metrics_r1(task, x, false)), xg, A, b, task.lb, task.ub, opts);
    mp = H.metrics_r1(task, xp, true);
    c.fp = mp.value; c.ssep = sseOf(mp); c.testp = mp.mean_test_rmse; c.penaltyp = mp.physical_penalty;
    c.drive_p = [mp.drive_short_rmse, mp.drive_mid_rmse, mp.drive_long_rmse];
    c.evals = out.evals; c.exitflag = out.exitflag; c.firstorderopt = out.firstorderopt; c.lambda = out.lambda(:)';
    c.pol = mp.params; c.xp = xp;
    c.polished_at_bound = any(mp.params.tau <= task.tau_min * 10^(1e-3));
    c.violation = max([0, task.lb - xp, xp - task.ub, logTauMin - (xp(2:2:end) + xp(3:2:end))]);
    gp = gradient_central(fBase, xp);
    % chi is evaluated at the nearest feasible point (the polish may sit outside by its own tolerance)
    xf = min(max(xp, task.lb), task.ub);
    c.chi_polished = criticality(gp, xf, task.lb, task.ub, logTauMin);
    kp = kkt_residual(gp, xp, task.lb, task.ub, logTauMin);
    c.kkt_polished = kp.residual;
    c.comp_polished = kp.comp_gap;
    c.lambda_polished = kp.lambda_tau;
    % The unprojected evaluator still carries the plausibility penalty (hinge terms on the predicted
    % voltage range).  If the penalty is positive at the starting point or the refined point,
    % the refinement is classified as 'not_converged'.
    penaltyActive = m0.physical_penalty > 0 || mp.physical_penalty > 0;
    converged = out.exitflag >= 1 && isfinite(c.chi_polished) && c.chi_polished <= chi_tol() && c.violation <= 1e-9;
    if ~converged || ~(c.fp <= c.f0 + 1e-12) || penaltyActive
        c.status = 'not_converged';
    elseif at_junction(mp.params, task.tau_min, 10^cMaxLog)
        c.status = 'junction';
    else
        c.status = 'polished';
    end
end

function tf = at_junction(p, tauMin, cMax)
    % A branch with the capacitance at its ceiling and the time constant at the bound: where the
    % two-dimensional admissible set meets the vanishing-branch segment of arm A2_Rlb1e-6.
    tf = any(p.C >= cMax * (1 - 1e-6) & p.tau <= tauMin * 10^(1e-6));
end

function gvec = gradient_central(f, x)
    % Central differences with step 1e-4 in every coordinate; f must be smooth around x.
    x = reshape(x, 1, []);
    n = numel(x);
    h = 1e-4;
    gvec = zeros(n, 1);
    for j = 1:n
        e = zeros(1, n); e(j) = h;
        gvec(j) = (f(x + e) - f(x - e)) / (2 * h);
    end
end

function chi = criticality(gvec, x, lb, ub, logTauMin)
    % chi = max { -g'd : lb <= x + d <= ub,  (x+d)(2j) + (x+d)(2j+1) >= logTauMin,  |d_j| <= 1 }.
    % x = [R0, R1, C1, R2, C2, ...] in decades.  x must be feasible up to rounding; slacks are
    % clamped at zero.  The problem separates: an interval for R0 and a polygon for every branch.
    x = reshape(x, 1, []); gvec = reshape(gvec, 1, []);
    lo = max(lb(:)' - x, -1); lo = min(lo, 0);
    hi = min(ub(:)' - x, 1);  hi = max(hi, 0);
    best = min(gvec(1) * lo(1), gvec(1) * hi(1));
    nB = (numel(x) - 1) / 2;
    for j = 1:nB
        iR = 2 * j; iC = 2 * j + 1;
        slack = max(x(iR) + x(iC) - logTauMin, 0);
        best = best + branch_lp(gvec(iR), gvec(iC), lo(iR), hi(iR), lo(iC), hi(iC), slack);
    end
    chi = max(-best, 0);
end

function v = branch_lp(gR, gC, lR, uR, lC, uC, slack)
    % min gR*dR + gC*dC  subject to  lR <= dR <= uR,  lC <= dC <= uC,  dR + dC >= -slack.
    % (lR, lC <= 0 <= uR, uC and slack >= 0, so d = 0 is feasible.)  Exact, by vertex enumeration.
    cand = [0, 0; lR, lC; lR, uC; uR, lC; uR, uC; ...
            lR, -slack - lR; uR, -slack - uR; -slack - lC, lC; -slack - uC, uC];
    tol = 1e-12;
    ok = cand(:, 1) >= lR - tol & cand(:, 1) <= uR + tol & cand(:, 2) >= lC - tol & cand(:, 2) <= uC + tol ...
        & (cand(:, 1) + cand(:, 2)) >= -slack - tol;
    v = min(gR * cand(ok, 1) + gC * cand(ok, 2));
end

function k = kkt_residual(gvec, x, lb, ub, logTauMin)
    % Diagnostic.  Classical first-order balance for:  min f  s.t.  lb <= x <= ub,
    % x(2j) + x(2j+1) >= logTauMin.  Constraints within 1e-6 decades of their limit are treated as
    % active.  With N the matrix of their inward normals, lambda is the non-negative least-squares
    % solution of g = N*lambda and the residual is norm(g - N*lambda, inf), in volts per decade.
    % comp_gap = max(lambda .* slack) is the first-order decrease still available on the way to
    % those constraints, in volts.  The stationarity decision does not use this function.
    x = reshape(x, 1, []);
    gvec = reshape(gvec, [], 1);
    n = numel(x);
    tolA = 1e-6;
    N = zeros(n, 0);
    isTau = false(1, 0);
    tauBranch = zeros(1, 0);
    slack = zeros(1, 0);
    for j = 1:n
        if x(j) - lb(j) <= tolA
            e = zeros(n, 1); e(j) = 1;
            N(:, end+1) = e; isTau(end+1) = false; tauBranch(end+1) = 0; slack(end+1) = max(x(j) - lb(j), 0); %#ok<AGROW>
        end
        if ub(j) - x(j) <= tolA
            e = zeros(n, 1); e(j) = -1;
            N(:, end+1) = e; isTau(end+1) = false; tauBranch(end+1) = 0; slack(end+1) = max(ub(j) - x(j), 0); %#ok<AGROW>
        end
    end
    nB = (n - 1) / 2;
    for j = 1:nB
        s = x(2 * j) + x(2 * j + 1) - logTauMin;
        if s <= tolA
            e = zeros(n, 1); e(2 * j) = 1; e(2 * j + 1) = 1;
            N(:, end+1) = e; isTau(end+1) = true; tauBranch(end+1) = j; slack(end+1) = max(s, 0); %#ok<AGROW>
        end
    end
    lambdaTau = nan(1, nB);
    comp = 0;
    if isempty(N)
        r = gvec;
    else
        lam = lsqnonneg(N, gvec);
        r = gvec - N * lam;
        lambdaTau(tauBranch(isTau)) = lam(isTau)';
        comp = max(lam(:)' .* slack);
    end
    k = struct('residual', norm(r, inf), 'comp_gap', comp, 'lambda_tau', lambdaTau, 'n_active', size(N, 2));
end

function kind = classify(phen, tauMin, cMax)
    % 'vanishing_branch' if a branch needs a capacitance above the search ceiling to reach tau_min
    % (possible only with the relaxed resistance bound), otherwise 'regular'.
    if any(phen.C > cMax * (1 + 1e-9)) || any(phen.R < tauMin / cMax * (1 - 1e-9))
        kind = 'vanishing_branch';
    else
        kind = 'regular';
    end
end

function s = slopes_at_bound(f, xg, atBound, cMaxLog, h)
    % One-sided slope along log10 C_j (R_j fixed, so tau_j grows by the factor 10^h), taken from the
    % RETURNED point.  NaN where the step would leave the capacitance box.
    f0 = f(xg);
    s = nan(1, numel(atBound));
    for a = 1:numel(atBound)
        iC = 2 * atBound(a) + 1;
        if xg(iC) + h <= cMaxLog
            xh = xg;
            xh(iC) = xg(iC) + h;
            s(a) = (f(xh) - f0) / h;
        end
    end
end

function opts = default_options()
    opts = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', 'MaxFunctionEvaluations', 600, ...
        'MaxIterations', 200, 'OptimalityTolerance', 1e-9, 'StepTolerance', 1e-12, 'ConstraintTolerance', 1e-10, ...
        'FiniteDifferenceType', 'central');
end

function [xp, out] = polish(F, x0, A, b, lb, ub, opts)
    % Constrained local solve of a smooth objective; returns the raw solver outcome.
    lam = struct('ineqlin', nan(size(A, 1), 1));
    try
        [xp, fval, flag, output, lam] = fmincon(F, x0, A, b, [], [], lb, ub, [], opts);
        out = struct('fval', fval, 'exitflag', flag, 'evals', output.funcCount, 'firstorderopt', output.firstorderopt, ...
            'lambda', lam.ineqlin);
    catch err
        xp = x0;
        out = struct('fval', nan, 'exitflag', -99, 'evals', nan, 'firstorderopt', nan, 'lambda', lam.ineqlin);
        warning('R1:Polish', 'polish failed: %s', err.message);
    end
    xp = reshape(xp, 1, []);
end

% ---------------------------------------------------------------------------------------
function T = read_runs(pathName)
    % Reader for the driver's run tables: every field is quoted, fields never contain '","'.
    txt = strsplit(strtrim(fileread(pathName)), newline);
    head = split_line(txt{1});
    n = numel(txt) - 1;
    T = struct();
    for c = 1:numel(head)
        T.(head{c}) = cell(n, 1);
    end
    for k = 1:n
        f = split_line(txt{k + 1});
        if numel(f) ~= numel(head)
            error('R1:Csv', 'Row %d of %s has %d fields, expected %d.', k, pathName, numel(f), numel(head));
        end
        for c = 1:numel(head)
            T.(head{c}){k} = f{c};
        end
    end
end

function f = split_line(line)
    line = strtrim(line);
    line = line(2:end-1);
    f = strsplit(line, '","', 'CollapseDelimiters', false);
end

function v = vec(s)
    v = cellfun(@str2double, strsplit(s, ';'));
end

function out = g(v)
    if isempty(v) || ~isfinite(v)
        out = 'nan';
    else
        out = sprintf('%.17g', v);
    end
end

function out = gv(x)
    if isempty(x)
        out = '';
        return;
    end
    parts = cell(1, numel(x));
    for q = 1:numel(x)
        if isfinite(x(q)); parts{q} = sprintf('%.17g', x(q)); else; parts{q} = 'nan'; end
    end
    out = strjoin(parts, ';');
end

function out = bt(v)
    if v; out = 'true'; else; out = 'false'; end
end

function write_line(fid, values)
    for j = 1:numel(values)
        if j > 1; fprintf(fid, ','); end
        value = values{j};
        if isnumeric(value); value = num2str(value, '%.17g'); end
        fprintf(fid, '"%s"', strrep(char(string(value)), '"', '""'));
    end
    fprintf(fid, '\n');
end
