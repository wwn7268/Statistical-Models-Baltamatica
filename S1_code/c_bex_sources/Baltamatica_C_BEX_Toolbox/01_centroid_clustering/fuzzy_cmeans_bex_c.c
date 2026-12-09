#include "../common/bex_utils.h"

static void initialize_centers(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    uint64_t* seed,
    double* centers) {
    size_t* selected = (size_t*)malloc(k * sizeof(size_t));
    size_t cluster;

    selected[0] = bu_random_index(seed, n);
    bu_copy_row_to_center(
        data,
        n,
        dimensions,
        selected[0],
        centers,
        k,
        0);

    for (cluster = 1; cluster < k; ++cluster) {
        size_t row;
        size_t best_row = 0;
        double best_distance = -1.0;

        for (row = 0; row < n; ++row) {
            size_t previous;
            double minimum_distance = DBL_MAX;

            for (previous = 0; previous < cluster; ++previous) {
                double distance = bu_squared_distance_row_center(
                    data,
                    n,
                    dimensions,
                    row,
                    centers,
                    k,
                    previous);
                if (distance < minimum_distance) {
                    minimum_distance = distance;
                }
            }
            if (minimum_distance > best_distance) {
                best_distance = minimum_distance;
                best_row = row;
            }
        }
        selected[cluster] = best_row;
        bu_copy_row_to_center(
            data,
            n,
            dimensions,
            best_row,
            centers,
            k,
            cluster);
    }
    free(selected);
}

static double update_memberships(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    double fuzziness,
    const double* centers,
    double* memberships) {
    double* distances = (double*)malloc(k * sizeof(double));
    double exponent = 1.0 / (fuzziness - 1.0);
    size_t row;
    double objective = 0.0;

    for (row = 0; row < n; ++row) {
        size_t cluster;
        size_t zero_count = 0;

        for (cluster = 0; cluster < k; ++cluster) {
            distances[cluster] = bu_squared_distance_row_center(
                data,
                n,
                dimensions,
                row,
                centers,
                k,
                cluster);
            if (distances[cluster] <= DBL_EPSILON) {
                ++zero_count;
            }
        }

        if (zero_count > 0) {
            for (cluster = 0; cluster < k; ++cluster) {
                memberships[cluster * n + row] =
                    distances[cluster] <= DBL_EPSILON
                    ? 1.0 / (double)zero_count
                    : 0.0;
            }
        } else {
            for (cluster = 0; cluster < k; ++cluster) {
                size_t other;
                double denominator = 0.0;

                for (other = 0; other < k; ++other) {
                    denominator += pow(
                        distances[cluster] / distances[other],
                        exponent);
                }
                memberships[cluster * n + row] = 1.0 / denominator;
            }
        }

        for (cluster = 0; cluster < k; ++cluster) {
            double membership = memberships[cluster * n + row];
            objective += pow(membership, fuzziness) * distances[cluster];
        }
    }
    free(distances);
    return objective;
}

static void update_centers(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    double fuzziness,
    const double* memberships,
    double* centers) {
    size_t cluster;

    for (cluster = 0; cluster < k; ++cluster) {
        size_t column;
        double denominator = 0.0;

        for (column = 0; column < dimensions; ++column) {
            centers[column * k + cluster] = 0.0;
        }
        {
            size_t row;
            for (row = 0; row < n; ++row) {
                double weight = pow(
                    memberships[cluster * n + row],
                    fuzziness);
                denominator += weight;
                for (column = 0; column < dimensions; ++column) {
                    centers[column * k + cluster] +=
                        weight * data[column * n + row];
                }
            }
        }
        if (denominator > 0.0) {
            for (column = 0; column < dimensions; ++column) {
                centers[column * k + cluster] /= denominator;
            }
        }
    }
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
    double fuzziness = 2.0;
    size_t max_iterations = 300;
    double tolerance = 1e-6;
    uint64_t seed = UINT64_C(5489);
    double* centers = NULL;
    double* new_centers = NULL;
    double* memberships = NULL;
    size_t iteration;
    double objective = 0.0;

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt("fuzzy_cmeans_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 6) {
        bxErrMsgTxt(
            "Usage: [centers, U, objective, iterations] = "
            "fuzzy_cmeans_bex_c(X, k, m, maxIter, tol, seed)");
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
        !bu_read_finite_scalar(prhs[2], "m", &fuzziness)) {
        return;
    }
    if (fuzziness <= 1.0) {
        bxErrMsgTxt("m must be greater than 1.");
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_positive_size(prhs[3], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 5 &&
        !bu_read_finite_scalar(prhs[4], "tol", &tolerance)) {
        return;
    }
    if (tolerance <= 0.0) {
        bxErrMsgTxt("tol must be positive.");
        return;
    }
    if (nrhs >= 6 && !bu_read_seed(prhs[5], "seed", &seed)) {
        return;
    }

    centers = (double*)malloc(k * dimensions * sizeof(double));
    new_centers = (double*)malloc(k * dimensions * sizeof(double));
    memberships = (double*)malloc(n * k * sizeof(double));
    if (centers == NULL || new_centers == NULL || memberships == NULL) {
        free(centers);
        free(new_centers);
        free(memberships);
        bxErrMsgTxt("Memory allocation failed in fuzzy_cmeans_bex_c.");
        return;
    }

    initialize_centers(
        data,
        n,
        dimensions,
        k,
        &seed,
        centers);

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t index;
        double maximum_shift = 0.0;

        objective = update_memberships(
            data,
            n,
            dimensions,
            k,
            fuzziness,
            centers,
            memberships);
        update_centers(
            data,
            n,
            dimensions,
            k,
            fuzziness,
            memberships,
            new_centers);

        for (index = 0; index < k * dimensions; ++index) {
            double difference = new_centers[index] - centers[index];
            double shift = difference * difference;
            if (shift > maximum_shift) {
                maximum_shift = shift;
            }
        }
        memcpy(centers, new_centers, k * dimensions * sizeof(double));
        if (maximum_shift <= tolerance * tolerance) {
            ++iteration;
            break;
        }
    }

    objective = update_memberships(
        data,
        n,
        dimensions,
        k,
        fuzziness,
        centers,
        memberships);

    plhs[0] = bxCreateDoubleMatrix(
        (baSize)k,
        (baSize)dimensions,
        bxREAL);
    memcpy(
        bxGetDoublesRW(plhs[0]),
        centers,
        k * dimensions * sizeof(double));
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleMatrix((baSize)n, (baSize)k, bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[1]),
            memberships,
            n * k * sizeof(double));
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar(objective);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar((double)iteration);
    }

    free(centers);
    free(new_centers);
    free(memberships);
}
