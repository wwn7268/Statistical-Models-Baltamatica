clear;
clc;

% Reproduce the four-cluster, partially overlapping simulation data.
rng(20260725);

k = 4;
n_per_cluster = 30000;
dimensions = 2;
noise_scale = 1.45;
true_centers = [
    0.0,  0.0;
    2.2,  0.0;
    1.1,  1.9;
    1.1, -1.9
];

X = zeros(k * n_per_cluster, dimensions);
for cluster = 1:k
    rows = (cluster - 1) * n_per_cluster + (1:n_per_cluster);
    X(rows, :) = noise_scale * randn(n_per_cluster, dimensions) + ...
        repmat(true_centers(cluster, :), n_per_cluster, 1);
end

order = randperm(size(X, 1));
X = X(order, :);

writematrix(X, 'kmeans_regenerated.csv');

fprintf('Wrote %d rows with seed 20260725.\n', size(X, 1));
