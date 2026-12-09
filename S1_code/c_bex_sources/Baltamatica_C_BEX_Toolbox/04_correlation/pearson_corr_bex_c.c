#include "bex/bex.h"

#include <math.h>
#include <stddef.h>

static int is_real_double_vector(const bxArray* value) {
    baSize rows;
    baSize columns;

    if (!bxIsRealDouble(value) || bxIsEmpty(value) ||
        bxGetNumberOfDimensions(value) != 2) {
        return 0;
    }

    rows = bxGetM(value);
    columns = bxGetN(value);
    return rows == 1 || columns == 1;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* x;
    const double* y;
    baSize n_ba;
    size_t n;
    size_t i;
    double sum_x = 0.0;
    double sum_y = 0.0;
    double mean_x;
    double mean_y;
    double sum_xy = 0.0;
    double sum_xx = 0.0;
    double sum_yy = 0.0;
    double correlation;

    if (nrhs != 2) {
        bxErrMsgTxt("Usage: r = pearson_corr_bex_c(x, y)");
        return;
    }
    if (nlhs != 1) {
        bxErrMsgTxt("pearson_corr_bex_c returns exactly one output.");
        return;
    }
    if (!is_real_double_vector(prhs[0]) ||
        !is_real_double_vector(prhs[1])) {
        bxErrMsgTxt("x and y must be nonempty real double vectors.");
        return;
    }

    n_ba = bxGetNumberOfElements(prhs[0]);
    if (n_ba != bxGetNumberOfElements(prhs[1])) {
        bxErrMsgTxt("x and y must have the same length.");
        return;
    }
    if (n_ba < 2) {
        bxErrMsgTxt("x and y must contain at least two observations.");
        return;
    }

    n = (size_t)n_ba;
    x = bxGetDoublesRO(prhs[0]);
    y = bxGetDoublesRO(prhs[1]);
    if (x == NULL || y == NULL) {
        bxErrMsgTxt("Unable to read x or y.");
        return;
    }

    for (i = 0; i < n; ++i) {
        if (!isfinite(x[i]) || !isfinite(y[i])) {
            bxErrMsgTxt("x and y must contain only finite values.");
            return;
        }
        sum_x += x[i];
        sum_y += y[i];
    }

    mean_x = sum_x / (double)n;
    mean_y = sum_y / (double)n;

    for (i = 0; i < n; ++i) {
        double centered_x = x[i] - mean_x;
        double centered_y = y[i] - mean_y;
        sum_xy += centered_x * centered_y;
        sum_xx += centered_x * centered_x;
        sum_yy += centered_y * centered_y;
    }

    if (sum_xx <= 0.0 || sum_yy <= 0.0) {
        bxErrMsgTxt(
            "Pearson correlation is undefined for a constant vector.");
        return;
    }

    correlation = sum_xy / sqrt(sum_xx * sum_yy);
    plhs[0] = bxCreateDoubleScalar(correlation);
}
