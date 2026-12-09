clear;
clc;

X_all = readmatrix('kmeans_overlap_120k.csv');
stacked_starts = readmatrix('kmeans_common_initial_centers.csv');

sizes = [3000, 30000, 120000];
trial_counts = [10, 7, 5];
k = 4;
max_iterations = 100;
restarts = 5;
seed = 2026;
method_count = 4;

% Load functions and compiled modules before timing.
for method_id = 1:method_count
    [warm_idx, warm_centers, warm_sse] = run_kmeans_method( ...
        X_all(1:3000, :), stacked_starts, k, max_iterations, ...
        restarts, seed, method_id);
end

raw = zeros(sum(trial_counts) * method_count, 7);
row = 0;
full_labels = zeros(sizes(end), method_count);
full_centers = zeros(k * method_count, size(X_all, 2) + 1);

for size_index = 1:length(sizes)
    n = sizes(size_index);
    X = X_all(1:n, :);
    timed_trials = trial_counts(size_index);

    for trial = 1:timed_trials
        % Rotate execution order to reduce fixed-order thermal bias.
        for position = 1:method_count
            method_id = mod(position + trial - 2, method_count) + 1;
            tic;
            [idx, centers, sse, best_iterations, total_iterations] = ...
                run_kmeans_method( ...
                    X, stacked_starts, k, max_iterations, ...
                    restarts, seed, method_id);
            elapsed = toc;

            row = row + 1;
            raw(row, :) = [ ...
                n, method_id, trial, elapsed, sse, ...
                best_iterations, total_iterations ...
            ];

            if n == sizes(end)
                full_labels(:, method_id) = idx;
                center_rows = (method_id - 1) * k + (1:k);
                full_centers(center_rows, :) = [ ...
                    method_id * ones(k, 1), centers ...
                ];
            end
        end
    end
end

writematrix(raw, 'kmeans_baltamatica_multiscale_raw.csv');
writematrix(full_labels, 'kmeans_baltamatica_full_labels.csv');
writematrix(full_centers, 'kmeans_baltamatica_full_centers.csv');

fprintf('K-means multiscale Baltamatica benchmark complete.\n');
fprintf('Rows written: %d\n', size(raw, 1));
