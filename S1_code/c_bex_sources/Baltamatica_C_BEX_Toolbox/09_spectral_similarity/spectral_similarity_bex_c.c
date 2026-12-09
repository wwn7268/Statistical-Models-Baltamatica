#include "../common/bex_utils.h"

static void insert_neighbor(
    size_t* indices,
    double* distances,
    size_t k,
    size_t candidate_index,
    double candidate_distance) {
    size_t position = k;
    size_t current;

    for (current = 0; current < k; ++current) {
        if (candidate_distance < distances[current] ||
            (candidate_distance == distances[current] &&
             candidate_index < indices[current])) {
            position = current;
            break;
        }
    }
    if (position == k) {
        return;
    }
    for (current = k - 1; current > position; --current) {
        distances[current] = distances[current - 1];
        indices[current] = indices[current - 1];
    }
    distances[position] = candidate_distance;
    indices[position] = candidate_index;
}

static double gaussian_weight(double squared_distance, double sigma) {
    double weight = exp(-squared_distance / (2.0 * sigma * sigma));
    return weight < DBL_MIN ? DBL_MIN : weight;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    size_t n;
    size_t dimensions;
    double sigma;
    size_t k = 0;
    double* weights = NULL;
    double* degrees = NULL;
    double* laplacian = NULL;
    size_t row;

    if (nlhs < 1 || nlhs > 3) {
        bxErrMsgTxt(
            "spectral_similarity_bex_c returns 1 to 3 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 3) {
        bxErrMsgTxt(
            "Usage: [W, degree, L] = "
            "spectral_similarity_bex_c(X, sigma, k)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions) ||
        !bu_read_finite_scalar(prhs[1], "sigma", &sigma)) {
        return;
    }
    if (sigma <= 0.0) {
        bxErrMsgTxt("sigma must be positive.");
        return;
    }
    if (nrhs >= 3 &&
        !bu_read_nonnegative_size(prhs[2], "k", &k)) {
        return;
    }
    if (k >= n && k != 0) {
        bxErrMsgTxt("k must be zero or satisfy 1 <= k < size(X,1).");
        return;
    }
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double)) {
        bxErrMsgTxt("The spectral similarity matrix is too large.");
        return;
    }

    weights = (double*)calloc(n * n, sizeof(double));
    degrees = (double*)calloc(n, sizeof(double));
    laplacian = (double*)malloc(n * n * sizeof(double));
    if (weights == NULL || degrees == NULL || laplacian == NULL) {
        free(weights);
        free(degrees);
        free(laplacian);
        bxErrMsgTxt(
            "Memory allocation failed in spectral_similarity_bex_c.");
        return;
    }

    if (k == 0) {
        for (row = 0; row + 1 < n; ++row) {
            size_t other;
            for (other = row + 1; other < n; ++other) {
                double weight = gaussian_weight(
                    bu_squared_distance_rows(
                        data,
                        n,
                        dimensions,
                        row,
                        other),
                    sigma);
                weights[row * n + other] = weight;
                weights[other * n + row] = weight;
            }
        }
    } else {
        size_t* neighbor_indices =
            (size_t*)malloc(n * k * sizeof(size_t));
        double* neighbor_distances =
            (double*)malloc(n * k * sizeof(double));

        if (neighbor_indices == NULL || neighbor_distances == NULL) {
            free(neighbor_indices);
            free(neighbor_distances);
            free(weights);
            free(degrees);
            free(laplacian);
            bxErrMsgTxt(
                "Memory allocation failed in spectral_similarity_bex_c.");
            return;
        }
        for (row = 0; row < n; ++row) {
            size_t slot;
            size_t other;
            for (slot = 0; slot < k; ++slot) {
                neighbor_indices[row * k + slot] = SIZE_MAX;
                neighbor_distances[row * k + slot] = DBL_MAX;
            }
            for (other = 0; other < n; ++other) {
                if (other != row) {
                    insert_neighbor(
                        neighbor_indices + row * k,
                        neighbor_distances + row * k,
                        k,
                        other,
                        bu_squared_distance_rows(
                            data,
                            n,
                            dimensions,
                            row,
                            other));
                }
            }
        }
        for (row = 0; row < n; ++row) {
            size_t slot;
            for (slot = 0; slot < k; ++slot) {
                size_t other = neighbor_indices[row * k + slot];
                double weight = gaussian_weight(
                    neighbor_distances[row * k + slot],
                    sigma);
                if (weight > weights[row * n + other]) {
                    weights[row * n + other] = weight;
                    weights[other * n + row] = weight;
                }
            }
        }
        free(neighbor_indices);
        free(neighbor_distances);
    }

    for (row = 0; row < n; ++row) {
        size_t column;
        for (column = 0; column < n; ++column) {
            degrees[row] += weights[row * n + column];
        }
    }
    for (row = 0; row < n; ++row) {
        size_t column;
        for (column = 0; column < n; ++column) {
            double normalized_weight = 0.0;
            if (degrees[row] > 0.0 && degrees[column] > 0.0) {
                normalized_weight =
                    weights[row * n + column] /
                    sqrt(degrees[row] * degrees[column]);
            }
            laplacian[row * n + column] =
                (row == column ? 1.0 : 0.0) - normalized_weight;
        }
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)n, (baSize)n, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t column;
        for (column = 0; column < n; ++column) {
            for (row = 0; row < n; ++row) {
                output[column * n + row] =
                    weights[row * n + column];
            }
        }
    }
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[1]),
            degrees,
            n * sizeof(double));
    }
    if (nlhs >= 3) {
        double* output;
        size_t column;
        plhs[2] = bxCreateDoubleMatrix((baSize)n, (baSize)n, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        for (column = 0; column < n; ++column) {
            for (row = 0; row < n; ++row) {
                output[column * n + row] =
                    laplacian[row * n + column];
            }
        }
    }

    free(weights);
    free(degrees);
    free(laplacian);
}
