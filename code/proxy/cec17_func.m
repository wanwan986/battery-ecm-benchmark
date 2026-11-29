function value = cec17_func(x, varargin)
% Interface for the optimizers in code/algorithms/cec2025/ that call cec17_func(x, func_num): the
% battery objective is evaluated in place of the benchmark function.

    if isvector(x)
        value = wave198_proxy_eval(x);
        return;
    end

    n = size(x, 2);
    value = zeros(1, n);
    for j = 1:n
        value(j) = wave198_proxy_eval(x(:, j));
    end
end

