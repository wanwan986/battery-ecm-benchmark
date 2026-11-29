function value = cec17_test_func(x, ~, ~)
% Interface for the optimizers in code/algorithms/cec2025/ that call cec17_test_func(x, D, func_num):
% the battery objective is evaluated in place of the benchmark function.

    value = wave198_proxy_eval(x);
end

