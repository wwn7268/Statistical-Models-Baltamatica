clear;
clc;

X = [0.0 0.0; 0.1 0.1; -0.1 0.0; ...
     4.9 5.0; 5.0 5.1; 5.1 4.9; ...
     10.0 0.0];

[labels_db, cluster_count, core_mask] = dbscan_bex_c(X, 0.35, 3);
[labels_ap, exemplars, iterations_ap, converged_ap] = ...
    affinity_propagation_bex_c(X, -1.0, 500, 0.75, 20);

if cluster_count ~= 2 || length(exemplars) < 1
    error('Density/message clustering smoke test failed.');
end

fprintf('SMOKE_PASS 02 density and message clustering\n');
fprintf('DBSCAN clusters = %.0f\n', cluster_count);
fprintf('AP exemplars = %.0f, iterations = %.0f, converged = %.0f\n', ...
    length(exemplars), iterations_ap, converged_ap);
