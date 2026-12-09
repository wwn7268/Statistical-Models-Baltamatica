clear;
clc;

X = [-2.1 -1.9; -2.0 -2.2; -1.8 -2.0; ...
      2.0  2.1;  2.2  1.9;  1.9  2.2];

[labels, means, weights, variances, log_likelihood, iterations] = ...
    gmm_em_bex_c(X, 2, 200, 1e-7, 11, 1e-5);

if abs(sum(weights) - 1) > 1e-10 || ~isfinite(log_likelihood)
    error('GMM EM smoke test failed.');
end

fprintf('SMOKE_PASS 03 GMM EM\n');
fprintf('log-likelihood = %.9f, iterations = %.0f\n', ...
    log_likelihood, iterations);
