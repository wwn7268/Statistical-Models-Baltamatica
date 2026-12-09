clear;
clc;

V = [1 2 3 4; 2 4 6 8; 0.5 1 1.5 2];
[W, H, reconstruction_error, iterations] = ...
    nmf_bex_c(V, 1, 1000, 1e-9, 17);

if reconstruction_error > 1e-3
    error('NMF smoke test failed.');
end

fprintf('SMOKE_PASS 05 NMF\n');
fprintf('reconstruction error = %.12f, iterations = %.0f\n', ...
    reconstruction_error, iterations);
