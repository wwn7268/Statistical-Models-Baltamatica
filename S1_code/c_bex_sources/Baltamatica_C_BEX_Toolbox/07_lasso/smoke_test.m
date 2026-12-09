clear;
clc;

X = [-2 0; -1 1; 0 -1; 1 1; 2 -1; 3 0];
y = 3 * X(:, 1) + [0.1; -0.1; 0.0; 0.1; -0.1; 0.0];

[beta, intercept, fitted, objective, iterations] = ...
    lasso_cd_bex_c(X, y, 0.05, 2000, 1e-10, 1);

if beta(1) < 2 || abs(beta(2)) > 0.5
    error('Lasso smoke test failed.');
end

fprintf('SMOKE_PASS 07 Lasso\n');
fprintf('beta = %.9f %.9f, intercept = %.9f, objective = %.9f\n', ...
    beta(1), beta(2), intercept, objective);
