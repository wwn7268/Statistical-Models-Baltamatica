function [best_idx, best_centers, best_sse, best_iterations, total_iterations] = ...
    run_kmeans_method(X, stacked_starts, k, max_iterations, restarts, seed, method_id)

best_sse = Inf;
best_idx = zeros(size(X, 1), 1);
best_centers = zeros(k, size(X, 2));
best_iterations = NaN;
total_iterations = 0;

for restart = 1:restarts
    rows = (restart - 1) * k + (1:k);
    initial_centers = stacked_starts(rows, :);

    if method_id == 1
        [candidate_idx, candidate_centers, candidate_sse, candidate_iterations] = ...
            kmeans_m_reference(X, k, max_iterations, 1, seed, initial_centers);
    elseif method_id == 2
        [candidate_idx, candidate_centers, sumd] = kmeans( ...
            X, k, ...
            'Start', initial_centers, ...
            'Replicates', 1, ...
            'MaxIter', max_iterations, ...
            'Distance', 'sqeuclidean', ...
            'EmptyAction', 'singleton', ...
            'OnlinePhase', 'off', ...
            'Display', 'off');
        candidate_sse = sum(sumd);
        candidate_iterations = NaN;
    elseif method_id == 3
        [candidate_idx, candidate_centers, candidate_sse, candidate_iterations] = ...
            kmeans_bex(X, k, max_iterations, 1, seed, initial_centers);
    elseif method_id == 4
        [candidate_idx, candidate_centers, candidate_sse, candidate_iterations] = ...
            kmeans_bex_c(X, k, max_iterations, 1, seed, initial_centers);
    else
        error('Unknown K-means method id.');
    end

    if ~isnan(candidate_iterations)
        total_iterations = total_iterations + candidate_iterations;
    else
        total_iterations = NaN;
    end

    if candidate_sse < best_sse
        best_idx = candidate_idx;
        best_centers = candidate_centers;
        best_sse = candidate_sse;
        best_iterations = candidate_iterations;
    end
end
end
