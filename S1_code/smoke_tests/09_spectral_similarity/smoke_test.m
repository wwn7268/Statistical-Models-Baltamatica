clear;
clc;

X = [0 0; 0.2 0.1; 3 3; 3.1 2.9];
[W, degree, L] = spectral_similarity_bex_c(X, 1.0, 2);

symmetry_error = max(max(abs(W - W')));
laplacian_symmetry_error = max(max(abs(L - L')));
if symmetry_error > 1e-12 || laplacian_symmetry_error > 1e-12 || ...
        min(degree) <= 0
    error('Spectral similarity smoke test failed.');
end

fprintf('SMOKE_PASS 09 spectral similarity\n');
fprintf('W symmetry error = %.3e, L symmetry error = %.3e\n', ...
    symmetry_error, laplacian_symmetry_error);
