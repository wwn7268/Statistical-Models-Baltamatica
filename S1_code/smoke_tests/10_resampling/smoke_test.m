clear;
clc;

folds = kfold_indices_bex_c(12, 3, 23, 1);
bootstrap_indices = bootstrap_indices_bex_c(8, 20, 23);
permutation_indices = permutation_indices_bex_c(8, 20, 23);

x = [1; 2; 3; 4; 5; 6];
y = [1; 2; 3; 4; 5; 6];
[observed, p_value, bootstrap_r, permutation_r] = ...
    pearson_resampling_bex_c(x, y, 100, 200, 23);

if sum(folds == 1) ~= 4 || min(min(bootstrap_indices)) < 1 || ...
        max(max(bootstrap_indices)) > 8 || ...
        min(min(permutation_indices)) < 1 || ...
        max(max(permutation_indices)) > 8 || ...
        abs(observed - 1) > 1e-12 || p_value > 0.2
    error('Resampling smoke test failed.');
end

fprintf('SMOKE_PASS 10 resampling\n');
fprintf('observed r = %.12f, permutation p = %.9f\n', ...
    observed, p_value);
