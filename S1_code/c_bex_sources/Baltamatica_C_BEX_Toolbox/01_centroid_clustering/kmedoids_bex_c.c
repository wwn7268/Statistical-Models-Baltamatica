#include "../common/bex_utils.h"

static int row_is_medoid(
    const size_t* medoid_indices,
    size_t k,
    size_t row) {
    size_t cluster;

    for (cluster = 0; cluster < k; ++cluster) {
        if (medoid_indices[cluster] == row) {
            return 1;
        }
    }
    return 0;
}

static void initialize_farthest_first(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    uint64_t* seed,
    size_t* medoid_indices) {
    size_t cluster;

    medoid_indices[0] = bu_random_index(seed, n);
    for (cluster = 1; cluster < k; ++cluster) {
        size_t row;
        size_t best_row = 0;
        double best_minimum_distance = -1.0;

        for (row = 0; row < n; ++row) {
            size_t existing;
            double minimum_distance = DBL_MAX;

            if (row_is_medoid(medoid_indices, cluster, row)) {
                continue;
            }
            for (existing = 0; existing < cluster; ++existing) {
                double distance = bu_squared_distance_rows(
                    data,
                    n,
                    dimensions,
                    row,
                    medoid_indices[existing]);
                if (distance < minimum_distance) {
                    minimum_distance = distance;
                }
            }
            if (minimum_distance > best_minimum_distance) {
                best_minimum_distance = minimum_distance;
                best_row = row;
            }
        }
        medoid_indices[cluster] = best_row;
    }
}

static double assign_to_medoids(
    const double* data,
    size_t n,
    size_t dimensions,
    const size_t* medoid_indices,
    size_t k,
    size_t* labels,
    double* nearest_distances) {
    size_t row;
    double total_cost = 0.0;

    for (row = 0; row < n; ++row) {
        size_t cluster;
        size_t best_cluster = 0;
        double best_distance = sqrt(bu_squared_distance_rows(
            data,
            n,
            dimensions,
            row,
            medoid_indices[0]));

        for (cluster = 1; cluster < k; ++cluster) {
            double distance = sqrt(bu_squared_distance_rows(
                data,
                n,
                dimensions,
                row,
                medoid_indices[cluster]));
            if (distance < best_distance) {
                best_distance = distance;
                best_cluster = cluster;
            }
        }
        labels[row] = best_cluster;
        nearest_distances[row] = best_distance;
        total_cost += best_distance;
    }
    return total_cost;
}

static size_t choose_empty_cluster_medoid(
    const size_t* medoid_indices,
    size_t k,
    const double* nearest_distances,
    size_t n) {
    size_t row;
    size_t best_row = 0;
    double farthest = -1.0;

    for (row = 0; row < n; ++row) {
        if (!row_is_medoid(medoid_indices, k, row) &&
            nearest_distances[row] > farthest) {
            farthest = nearest_distances[row];
            best_row = row;
        }
    }
    return best_row;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    size_t n;
    size_t dimensions;
    size_t k;
    size_t max_iterations = 100;
    uint64_t seed = UINT64_C(5489);
    size_t* medoid_indices = NULL;
    size_t* labels = NULL;
    double* nearest_distances = NULL;
    size_t iteration;
    double total_cost = 0.0;

    if (nlhs < 1 || nlhs > 5) {
        bxErrMsgTxt("kmedoids_bex_c returns 1 to 5 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 4) {
        bxErrMsgTxt(
            "Usage: [labels, medoids, medoidIndices, cost, iterations] = "
            "kmedoids_bex_c(X, k, maxIter, seed)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions) ||
        !bu_read_positive_size(prhs[1], "k", &k)) {
        return;
    }
    if (k > n) {
        bxErrMsgTxt("k must not exceed size(X,1).");
        return;
    }
    if (nrhs >= 3 &&
        !bu_read_positive_size(prhs[2], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 4 && !bu_read_seed(prhs[3], "seed", &seed)) {
        return;
    }

    medoid_indices = (size_t*)malloc(k * sizeof(size_t));
    labels = (size_t*)malloc(n * sizeof(size_t));
    nearest_distances = (double*)malloc(n * sizeof(double));
    if (medoid_indices == NULL || labels == NULL ||
        nearest_distances == NULL) {
        free(medoid_indices);
        free(labels);
        free(nearest_distances);
        bxErrMsgTxt("Memory allocation failed in kmedoids_bex_c.");
        return;
    }

    initialize_farthest_first(
        data,
        n,
        dimensions,
        k,
        &seed,
        medoid_indices);

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t cluster;
        size_t changes = 0;

        total_cost = assign_to_medoids(
            data,
            n,
            dimensions,
            medoid_indices,
            k,
            labels,
            nearest_distances);

        for (cluster = 0; cluster < k; ++cluster) {
            size_t candidate;
            size_t best_candidate = SIZE_MAX;
            double best_cost = DBL_MAX;

            for (candidate = 0; candidate < n; ++candidate) {
                size_t row;
                double candidate_cost = 0.0;

                if (labels[candidate] != cluster) {
                    continue;
                }
                for (row = 0; row < n; ++row) {
                    if (labels[row] == cluster) {
                        candidate_cost += sqrt(bu_squared_distance_rows(
                            data,
                            n,
                            dimensions,
                            candidate,
                            row));
                    }
                }
                if (candidate_cost < best_cost) {
                    best_cost = candidate_cost;
                    best_candidate = candidate;
                }
            }

            if (best_candidate == SIZE_MAX) {
                best_candidate = choose_empty_cluster_medoid(
                    medoid_indices,
                    k,
                    nearest_distances,
                    n);
            }
            if (best_candidate != medoid_indices[cluster]) {
                medoid_indices[cluster] = best_candidate;
                ++changes;
            }
        }
        if (changes == 0) {
            ++iteration;
            break;
        }
    }

    total_cost = assign_to_medoids(
        data,
        n,
        dimensions,
        medoid_indices,
        k,
        labels,
        nearest_distances);

    plhs[0] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t row;
        for (row = 0; row < n; ++row) {
            output[row] = (double)(labels[row] + 1);
        }
    }
    if (nlhs >= 2) {
        double* output;
        size_t cluster;
        size_t column;

        plhs[1] = bxCreateDoubleMatrix(
            (baSize)k,
            (baSize)dimensions,
            bxREAL);
        output = bxGetDoublesRW(plhs[1]);
        for (column = 0; column < dimensions; ++column) {
            for (cluster = 0; cluster < k; ++cluster) {
                output[column * k + cluster] =
                    data[column * n + medoid_indices[cluster]];
            }
        }
    }
    if (nlhs >= 3) {
        double* output;
        size_t cluster;

        plhs[2] = bxCreateDoubleMatrix((baSize)k, 1, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        for (cluster = 0; cluster < k; ++cluster) {
            output[cluster] = (double)(medoid_indices[cluster] + 1);
        }
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar(total_cost);
    }
    if (nlhs >= 5) {
        plhs[4] = bxCreateDoubleScalar((double)iteration);
    }

    free(medoid_indices);
    free(labels);
    free(nearest_distances);
}
