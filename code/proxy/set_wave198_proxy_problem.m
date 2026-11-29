function set_wave198_proxy_problem(problem)
% Store or clear the objective that the interface evaluates, with its record of evaluations.

    global WAVE198_PROXY_STATE

    if nargin < 1 || isempty(problem)
        WAVE198_PROXY_STATE = [];
        return;
    end

    WAVE198_PROXY_STATE = struct();
    WAVE198_PROXY_STATE.lb = reshape(problem.lb, 1, []);
    WAVE198_PROXY_STATE.ub = reshape(problem.ub, 1, []);
    WAVE198_PROXY_STATE.fobj = problem.fobj;
    WAVE198_PROXY_STATE.eval_count = 0;
    WAVE198_PROXY_STATE.best_value = inf;
    WAVE198_PROXY_STATE.best_x = nan(1, numel(problem.lb));
    WAVE198_PROXY_STATE.conv_fe = [];
    WAVE198_PROXY_STATE.conv_best = [];
end

