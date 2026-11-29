function value = wave198_proxy_eval(x)
% Map an optimizer vector from [-100, 100] onto the search box, evaluate the objective there and record the evaluation.

    global WAVE198_PROXY_STATE

    if isempty(WAVE198_PROXY_STATE) || ~isstruct(WAVE198_PROXY_STATE)
        error('Battery objective interface is not initialized.');
    end

    lb = WAVE198_PROXY_STATE.lb;
    ub = WAVE198_PROXY_STATE.ub;
    x = reshape(x, 1, []);
    if numel(x) ~= numel(lb)
        error('Battery objective received %d input variables, expected %d.', numel(x), numel(lb));
    end

    xScaled = lb + ((x + 100) / 200) .* (ub - lb);
    xScaled = min(max(xScaled, lb), ub);
    value = WAVE198_PROXY_STATE.fobj(xScaled);
    if ~isfinite(value)
        value = realmax('double') / 10;
    end

    WAVE198_PROXY_STATE.eval_count = WAVE198_PROXY_STATE.eval_count + 1;
    if value < WAVE198_PROXY_STATE.best_value
        WAVE198_PROXY_STATE.best_value = value;
        WAVE198_PROXY_STATE.best_x = xScaled;
    end
    WAVE198_PROXY_STATE.conv_fe(end+1, 1) = WAVE198_PROXY_STATE.eval_count;
    WAVE198_PROXY_STATE.conv_best(end+1, 1) = WAVE198_PROXY_STATE.best_value;
end

