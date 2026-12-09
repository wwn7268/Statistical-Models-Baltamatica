clear;
clc;

x = [1; 2; 2; 3; 4];
y = [1; 2; 2; 3; 4];
r = pearson_corr_bex_c(x, y);
[dcor, dcov2] = distance_correlation_bex_c(x, y);
[tau, concordant, discordant] = kendall_tau_bex_c(x, y);

if abs(r - 1) > 1e-12 || abs(tau - 1) > 1e-12 || ...
        dcor < 0 || dcor > 1 || discordant ~= 0
    error('Correlation smoke test failed.');
end

fprintf('SMOKE_PASS 04 correlation\n');
fprintf('Pearson = %.12f, distance correlation = %.12f, Kendall = %.12f\n', ...
    r, dcor, tau);
