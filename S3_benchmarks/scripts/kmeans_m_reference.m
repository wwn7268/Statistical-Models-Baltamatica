function [best_idx, best_centers, best_sse, best_iterations] = ...
    kmeans_m_reference( ...
        X, k, max_iterations, replicates, seed, initial_centers)
%KMEANS_M_REFERENCE Pure M-language K-Means reference implementation.
%   This implementation uses K-Means++ initialization, Lloyd iterations,
%   empty-cluster reseeding, and multiple restarts. It intentionally keeps
%   the algorithm in an .m file for comparison with the native C++ BEX.

if nargin < 3
    max_iterations = 300;
end
if nargin < 4
    replicates = 10;
end
if nargin < 5
    seed = 5489;
end
has_initial_centers = nargin >= 6;
if has_initial_centers
    replicates = 1;
end

[n, dimensions] = size(X);
rng(seed);

best_idx = zeros(n, 1);
best_centers = zeros(k, dimensions);
best_sse = Inf;
best_iterations = 0;

for replicate = 1:replicates
    if has_initial_centers
        centers = initial_centers;
    else
        % K-Means++ initialization.
        centers = zeros(k, dimensions);
        first_index = floor(rand() * n) + 1;
        centers(1, :) = X(first_index, :);
        minimum_distances = Inf(n, 1);

        for cluster = 1:k
            differences = X - repmat(centers(cluster, :), n, 1);
            distances = sum(differences .* differences, 2);
            minimum_distances = min(minimum_distances, distances);

            if cluster < k
                total_weight = sum(minimum_distances);
                if total_weight <= 0 || ~isfinite(total_weight)
                    next_index = floor(rand() * n) + 1;
                else
                    target = rand() * total_weight;
                    cumulative_weights = cumsum(minimum_distances);
                    candidates = find(cumulative_weights > target);
                    if isempty(candidates)
                        next_index = n;
                    else
                        next_index = candidates(1);
                    end
                end
                centers(cluster + 1, :) = X(next_index, :);
            end
        end
    end

    idx = zeros(n, 1);
    point_distances = zeros(n, 1);
    completed_iterations = 0;

    for iteration = 1:max_iterations
        distance_matrix = zeros(n, k);
        for cluster = 1:k
            differences = X - repmat(centers(cluster, :), n, 1);
            distance_matrix(:, cluster) = ...
                sum(differences .* differences, 2);
        end

        [point_distances, new_idx] = min(distance_matrix, [], 2);
        new_centers = zeros(k, dimensions);
        reseeded_rows = false(n, 1);

        for cluster = 1:k
            members = new_idx == cluster;
            if any(members)
                new_centers(cluster, :) = mean(X(members, :), 1);
            else
                candidate_distances = point_distances;
                candidate_distances(reseeded_rows) = -Inf;
                [unused_distance, farthest_index] = ...
                    max(candidate_distances);
                reseeded_rows(farthest_index) = true;
                new_centers(cluster, :) = X(farthest_index, :);
            end
        end

        changed_count = sum(new_idx ~= idx);
        idx = new_idx;
        centers = new_centers;
        completed_iterations = iteration;

        if changed_count == 0
            break;
        end
    end

    % Reassign once using the final centers.
    distance_matrix = zeros(n, k);
    for cluster = 1:k
        differences = X - repmat(centers(cluster, :), n, 1);
        distance_matrix(:, cluster) = ...
            sum(differences .* differences, 2);
    end
    [point_distances, idx] = min(distance_matrix, [], 2);
    candidate_sse = sum(point_distances);

    if candidate_sse < best_sse
        best_idx = idx;
        best_centers = centers;
        best_sse = candidate_sse;
        best_iterations = completed_iterations;
    end
end

end
