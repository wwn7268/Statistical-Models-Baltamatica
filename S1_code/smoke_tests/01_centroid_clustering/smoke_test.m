clear;
clc;

X = [0.0 0.0; 0.1 0.2; -0.1 0.1; ...
     5.0 5.0; 5.2 4.9; 4.8 5.1];

[labels_km, centers_km, sse_km] = kmeans_bex_c(X, 2, 100, 1, 7);
[labels_med, medoids, medoid_indices, cost_med] = ...
    kmedoids_bex_c(X, 2, 100, 7);
[centers_fcm, U, objective_fcm] = ...
    fuzzy_cmeans_bex_c(X, 2, 2.0, 200, 1e-7, 7);

membership_error = max(abs(sum(U, 2) - 1));
if sse_km > 1 || cost_med > 3 || membership_error > 1e-8
    error('Centroid clustering smoke test failed.');
end

fprintf('SMOKE_PASS 01 centroid clustering\n');
fprintf('kmeans SSE = %.9f\n', sse_km);
fprintf('kmedoids cost = %.9f\n', cost_med);
fprintf('fuzzy C-means objective = %.9f\n', objective_fcm);
