clear;
clc;

X = [0; 1; 2; 3];
[geodesic, neighbors, adjacency] = isomap_graph_bex_c(X, 1);

if abs(geodesic(1, 4) - 3) > 1e-12 || ...
        abs(geodesic(1, 4) - geodesic(4, 1)) > 1e-12
    error('ISOMAP graph smoke test failed.');
end

fprintf('SMOKE_PASS 08 ISOMAP graph\n');
fprintf('endpoint geodesic distance = %.9f\n', geodesic(1, 4));
