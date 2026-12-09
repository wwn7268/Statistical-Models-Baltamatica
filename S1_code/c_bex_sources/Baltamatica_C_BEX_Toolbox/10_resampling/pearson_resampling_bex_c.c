#include "../common/bex_utils.h"

static double pearson_correlation(
    const double* x,
    const double* y,
    size_t n) {
    size_t index;
    double mean_x = 0.0;
    double mean_y = 0.0;
    double cross = 0.0;
    double square_x = 0.0;
    double square_y = 0.0;

    for (index = 0; index < n; ++index) {
        mean_x += x[index];
        mean_y += y[index];
    }
    mean_x /= (double)n;
    mean_y /= (double)n;
    for (index = 0; index < n; ++index) {
        double centered_x = x[index] - mean_x;
        double centered_y = y[index] - mean_y;
        cross += centered_x * centered_y;
        square_x += centered_x * centered_x;
        square_y += centered_y * centered_y;
    }
    if (square_x <= 0.0 || square_y <= 0.0) {
        return NAN;
    }
    return cross / sqrt(square_x * square_y);
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* x;
    const double* y;
    size_t n_x;
    size_t n_y;
    size_t bootstrap_count;
    size_t permutation_count;
    uint64_t seed = UINT64_C(5489);
    double observed;
    double p_value;
    double* sampled_x = NULL;
    double* sampled_y = NULL;
    size_t* order = NULL;
    double* bootstrap_values = NULL;
    double* permutation_values = NULL;
    size_t replicate;
    size_t extreme_count = 0;

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt(
            "pearson_resampling_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs < 4 || nrhs > 5) {
        bxErrMsgTxt(
            "Usage: [observed, pValue, bootstrapR, permutationR] = "
            "pearson_resampling_bex_c(x, y, Bboot, Bperm, seed)");
        return;
    }
    if (!bu_get_vector(prhs[0], "x", &x, &n_x) ||
        !bu_get_vector(prhs[1], "y", &y, &n_y) ||
        !bu_read_nonnegative_size(prhs[2], "Bboot", &bootstrap_count) ||
        !bu_read_nonnegative_size(prhs[3], "Bperm", &permutation_count)) {
        return;
    }
    if (n_x != n_y) {
        bxErrMsgTxt("x and y must have the same length.");
        return;
    }
    if (n_x < 3) {
        bxErrMsgTxt("x and y must contain at least three observations.");
        return;
    }
    if (nrhs >= 5 && !bu_read_seed(prhs[4], "seed", &seed)) {
        return;
    }

    observed = pearson_correlation(x, y, n_x);
    if (!isfinite(observed)) {
        bxErrMsgTxt(
            "Pearson correlation is undefined for a constant vector.");
        return;
    }

    sampled_x = (double*)malloc(n_x * sizeof(double));
    sampled_y = (double*)malloc(n_x * sizeof(double));
    order = (size_t*)malloc(n_x * sizeof(size_t));
    if (bootstrap_count > 0) {
        bootstrap_values =
            (double*)malloc(bootstrap_count * sizeof(double));
    }
    if (permutation_count > 0) {
        permutation_values =
            (double*)malloc(permutation_count * sizeof(double));
    }
    if (sampled_x == NULL || sampled_y == NULL || order == NULL ||
        (bootstrap_count > 0 && bootstrap_values == NULL) ||
        (permutation_count > 0 && permutation_values == NULL)) {
        free(sampled_x);
        free(sampled_y);
        free(order);
        free(bootstrap_values);
        free(permutation_values);
        bxErrMsgTxt(
            "Memory allocation failed in pearson_resampling_bex_c.");
        return;
    }

    for (replicate = 0; replicate < bootstrap_count; ++replicate) {
        size_t row;
        for (row = 0; row < n_x; ++row) {
            size_t sampled = bu_random_index(&seed, n_x);
            sampled_x[row] = x[sampled];
            sampled_y[row] = y[sampled];
        }
        bootstrap_values[replicate] =
            pearson_correlation(sampled_x, sampled_y, n_x);
    }

    for (replicate = 0; replicate < permutation_count; ++replicate) {
        size_t row;
        double value;

        for (row = 0; row < n_x; ++row) {
            order[row] = row;
        }
        bu_shuffle_size_t(order, n_x, &seed);
        for (row = 0; row < n_x; ++row) {
            sampled_y[row] = y[order[row]];
        }
        value = pearson_correlation(x, sampled_y, n_x);
        permutation_values[replicate] = value;
        if (isfinite(value) && fabs(value) >= fabs(observed)) {
            ++extreme_count;
        }
    }
    p_value = permutation_count > 0
        ? ((double)extreme_count + 1.0) /
          ((double)permutation_count + 1.0)
        : NAN;

    plhs[0] = bxCreateDoubleScalar(observed);
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleScalar(p_value);
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleMatrix(
            (baSize)bootstrap_count,
            1,
            bxREAL);
        if (bootstrap_count > 0) {
            memcpy(
                bxGetDoublesRW(plhs[2]),
                bootstrap_values,
                bootstrap_count * sizeof(double));
        }
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleMatrix(
            (baSize)permutation_count,
            1,
            bxREAL);
        if (permutation_count > 0) {
            memcpy(
                bxGetDoublesRW(plhs[3]),
                permutation_values,
                permutation_count * sizeof(double));
        }
    }

    free(sampled_x);
    free(sampled_y);
    free(order);
    free(bootstrap_values);
    free(permutation_values);
}
