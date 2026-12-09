#include "../common/bex_utils.h"

#define BU_LOG_TWO_PI 1.83787706640934548356

static void initialize_means_farthest(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    uint64_t* seed,
    double* means) {
    size_t cluster;
    size_t first = bu_random_index(seed, n);

    bu_copy_row_to_center(
        data,
        n,
        dimensions,
        first,
        means,
        k,
        0);
    for (cluster = 1; cluster < k; ++cluster) {
        size_t row;
        size_t best_row = 0;
        double best_minimum_distance = -1.0;

        for (row = 0; row < n; ++row) {
            size_t previous;
            double minimum_distance = DBL_MAX;

            for (previous = 0; previous < cluster; ++previous) {
                double distance = bu_squared_distance_row_center(
                    data,
                    n,
                    dimensions,
                    row,
                    means,
                    k,
                    previous);
                if (distance < minimum_distance) {
                    minimum_distance = distance;
                }
            }
            if (minimum_distance > best_minimum_distance) {
                best_minimum_distance = minimum_distance;
                best_row = row;
            }
        }
        bu_copy_row_to_center(
            data,
            n,
            dimensions,
            best_row,
            means,
            k,
            cluster);
    }
}

static void calculate_global_variance(
    const double* data,
    size_t n,
    size_t dimensions,
    double variance_floor,
    double* global_variance) {
    size_t column;

    for (column = 0; column < dimensions; ++column) {
        size_t row;
        double mean = 0.0;
        double variance = 0.0;

        for (row = 0; row < n; ++row) {
            mean += data[column * n + row];
        }
        mean /= (double)n;
        for (row = 0; row < n; ++row) {
            double difference = data[column * n + row] - mean;
            variance += difference * difference;
        }
        variance /= (double)n;
        global_variance[column] =
            variance > variance_floor ? variance : variance_floor;
    }
}

static double log_diagonal_gaussian(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t row,
    const double* means,
    const double* variances,
    size_t k,
    size_t cluster) {
    size_t column;
    double value = -(double)dimensions * BU_LOG_TWO_PI;

    for (column = 0; column < dimensions; ++column) {
        double variance = variances[column * k + cluster];
        double difference =
            data[column * n + row] - means[column * k + cluster];
        value -= log(variance) + difference * difference / variance;
    }
    return 0.5 * value;
}

static double expectation_step(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    const double* means,
    const double* weights,
    const double* variances,
    double* responsibilities) {
    size_t row;
    double log_likelihood = 0.0;

    for (row = 0; row < n; ++row) {
        size_t cluster;
        double largest = -DBL_MAX;
        double normalizer = 0.0;

        for (cluster = 0; cluster < k; ++cluster) {
            double log_probability =
                log(weights[cluster]) +
                log_diagonal_gaussian(
                    data,
                    n,
                    dimensions,
                    row,
                    means,
                    variances,
                    k,
                    cluster);
            responsibilities[cluster * n + row] = log_probability;
            if (log_probability > largest) {
                largest = log_probability;
            }
        }
        for (cluster = 0; cluster < k; ++cluster) {
            normalizer += exp(
                responsibilities[cluster * n + row] - largest);
        }
        {
            double log_denominator = largest + log(normalizer);
            log_likelihood += log_denominator;
            for (cluster = 0; cluster < k; ++cluster) {
                responsibilities[cluster * n + row] = exp(
                    responsibilities[cluster * n + row] -
                    log_denominator);
            }
        }
    }
    return log_likelihood;
}

static void maximization_step(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    const double* responsibilities,
    const double* global_variance,
    double variance_floor,
    uint64_t* seed,
    double* means,
    double* weights,
    double* variances,
    double* component_sizes) {
    size_t cluster;
    double weight_sum = 0.0;

    for (cluster = 0; cluster < k; ++cluster) {
        size_t row;
        size_t column;
        double component_size = 0.0;

        for (row = 0; row < n; ++row) {
            component_size += responsibilities[cluster * n + row];
        }
        component_sizes[cluster] = component_size;

        if (component_size <= 1e-10) {
            size_t replacement = bu_random_index(seed, n);
            bu_copy_row_to_center(
                data,
                n,
                dimensions,
                replacement,
                means,
                k,
                cluster);
            for (column = 0; column < dimensions; ++column) {
                variances[column * k + cluster] =
                    global_variance[column];
            }
            weights[cluster] = 1.0 / (double)n;
            weight_sum += weights[cluster];
            continue;
        }

        for (column = 0; column < dimensions; ++column) {
            double weighted_sum = 0.0;

            for (row = 0; row < n; ++row) {
                weighted_sum +=
                    responsibilities[cluster * n + row] *
                    data[column * n + row];
            }
            means[column * k + cluster] =
                weighted_sum / component_size;
        }

        for (column = 0; column < dimensions; ++column) {
            double weighted_variance = 0.0;
            double mean = means[column * k + cluster];

            for (row = 0; row < n; ++row) {
                double difference = data[column * n + row] - mean;
                weighted_variance +=
                    responsibilities[cluster * n + row] *
                    difference * difference;
            }
            weighted_variance /= component_size;
            variances[column * k + cluster] =
                weighted_variance > variance_floor
                ? weighted_variance
                : variance_floor;
        }

        weights[cluster] = component_size / (double)n;
        weight_sum += weights[cluster];
    }

    for (cluster = 0; cluster < k; ++cluster) {
        weights[cluster] /= weight_sum;
        if (weights[cluster] < DBL_MIN) {
            weights[cluster] = DBL_MIN;
        }
    }
    {
        double normalized_sum = 0.0;
        for (cluster = 0; cluster < k; ++cluster) {
            normalized_sum += weights[cluster];
        }
        for (cluster = 0; cluster < k; ++cluster) {
            weights[cluster] /= normalized_sum;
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
    size_t max_iterations = 300;
    double tolerance = 1e-6;
    uint64_t seed = UINT64_C(5489);
    double variance_floor = 1e-6;
    double* means = NULL;
    double* weights = NULL;
    double* variances = NULL;
    double* responsibilities = NULL;
    double* global_variance = NULL;
    double* component_sizes = NULL;
    size_t iteration;
    double previous_log_likelihood = -DBL_MAX;
    double log_likelihood = -DBL_MAX;

    if (nlhs < 1 || nlhs > 6) {
        bxErrMsgTxt("gmm_em_bex_c returns 1 to 6 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 6) {
        bxErrMsgTxt(
            "Usage: [labels, means, weights, variances, logLik, iterations] "
            "= gmm_em_bex_c(X, k, maxIter, tol, seed, varianceFloor)");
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
    if (n > SIZE_MAX / k) {
        bxErrMsgTxt("The responsibility matrix is too large.");
        return;
    }
    if (nrhs >= 3 &&
        !bu_read_positive_size(prhs[2], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_finite_scalar(prhs[3], "tol", &tolerance)) {
        return;
    }
    if (tolerance <= 0.0) {
        bxErrMsgTxt("tol must be positive.");
        return;
    }
    if (nrhs >= 5 && !bu_read_seed(prhs[4], "seed", &seed)) {
        return;
    }
    if (nrhs >= 6 &&
        !bu_read_finite_scalar(
            prhs[5],
            "varianceFloor",
            &variance_floor)) {
        return;
    }
    if (variance_floor <= 0.0) {
        bxErrMsgTxt("varianceFloor must be positive.");
        return;
    }

    means = (double*)malloc(k * dimensions * sizeof(double));
    weights = (double*)malloc(k * sizeof(double));
    variances = (double*)malloc(k * dimensions * sizeof(double));
    responsibilities = (double*)malloc(n * k * sizeof(double));
    global_variance = (double*)malloc(dimensions * sizeof(double));
    component_sizes = (double*)malloc(k * sizeof(double));
    if (means == NULL || weights == NULL || variances == NULL ||
        responsibilities == NULL || global_variance == NULL ||
        component_sizes == NULL) {
        free(means);
        free(weights);
        free(variances);
        free(responsibilities);
        free(global_variance);
        free(component_sizes);
        bxErrMsgTxt("Memory allocation failed in gmm_em_bex_c.");
        return;
    }

    initialize_means_farthest(
        data,
        n,
        dimensions,
        k,
        &seed,
        means);
    calculate_global_variance(
        data,
        n,
        dimensions,
        variance_floor,
        global_variance);
    {
        size_t cluster;
        size_t column;
        for (cluster = 0; cluster < k; ++cluster) {
            weights[cluster] = 1.0 / (double)k;
            for (column = 0; column < dimensions; ++column) {
                variances[column * k + cluster] =
                    global_variance[column];
            }
        }
    }

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        log_likelihood = expectation_step(
            data,
            n,
            dimensions,
            k,
            means,
            weights,
            variances,
            responsibilities);
        maximization_step(
            data,
            n,
            dimensions,
            k,
            responsibilities,
            global_variance,
            variance_floor,
            &seed,
            means,
            weights,
            variances,
            component_sizes);

        if (iteration > 0 &&
            fabs(log_likelihood - previous_log_likelihood) <=
            tolerance * (1.0 + fabs(previous_log_likelihood))) {
            ++iteration;
            break;
        }
        previous_log_likelihood = log_likelihood;
    }

    log_likelihood = expectation_step(
        data,
        n,
        dimensions,
        k,
        means,
        weights,
        variances,
        responsibilities);

    plhs[0] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t row;
        for (row = 0; row < n; ++row) {
            size_t cluster;
            size_t best_cluster = 0;
            double best_value = responsibilities[row];

            for (cluster = 1; cluster < k; ++cluster) {
                double value = responsibilities[cluster * n + row];
                if (value > best_value) {
                    best_value = value;
                    best_cluster = cluster;
                }
            }
            output[row] = (double)(best_cluster + 1);
        }
    }
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleMatrix(
            (baSize)k,
            (baSize)dimensions,
            bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[1]),
            means,
            k * dimensions * sizeof(double));
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleMatrix((baSize)k, 1, bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[2]),
            weights,
            k * sizeof(double));
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleMatrix(
            (baSize)k,
            (baSize)dimensions,
            bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[3]),
            variances,
            k * dimensions * sizeof(double));
    }
    if (nlhs >= 5) {
        plhs[4] = bxCreateDoubleScalar(log_likelihood);
    }
    if (nlhs >= 6) {
        plhs[5] = bxCreateDoubleScalar((double)iteration);
    }

    free(means);
    free(weights);
    free(variances);
    free(responsibilities);
    free(global_variance);
    free(component_sizes);
}
