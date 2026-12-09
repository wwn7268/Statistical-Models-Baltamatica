#include "bex/bex.h"

#include <math.h>
#include <stddef.h>
#include <stdlib.h>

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
    double* mean_x;
    double* mean_y;
    baSize n_ba;
    size_t n;
    size_t i;
    double total_x = 0.0;
    double total_y = 0.0;
    double grand_x;
    double grand_y;
    double sum_ab = 0.0;
    double sum_aa = 0.0;
    double sum_bb = 0.0;
    double n_squared;
    double dcov2;
    double dvarx2;
    double dvary2;
    double dcor = 0.0;

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt(
            "distance_correlation_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs != 2) {
        bxErrMsgTxt(
            "Usage: [dcor, dcov2, dvarx2, dvary2] = "
            "distance_correlation_bex_c(x, y)");
        return;
    }
    if (!is_real_double_vector(prhs[0]) ||
        !is_real_double_vector(prhs[1])) {
        bxErrMsgTxt("x and y must be nonempty real double vectors.");
        return;
    }

    n_ba = bxGetNumberOfElements(prhs[0]);
    if (n_ba != bxGetNumberOfElements(prhs[1])) {
        bxErrMsgTxt("x and y must have the same number of elements.");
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
    }

    mean_x = (double*)calloc(n, sizeof(double));
    mean_y = (double*)calloc(n, sizeof(double));
    if (mean_x == NULL || mean_y == NULL) {
        free(mean_x);
        free(mean_y);
        bxErrMsgTxt(
            "Memory allocation failed in distance_correlation_bex_c.");
        return;
    }

    for (i = 0; i + 1 < n; ++i) {
        size_t j;
        double xi = x[i];
        double yi = y[i];
        double row_sum_x = mean_x[i];
        double row_sum_y = mean_y[i];

        for (j = i + 1; j < n; ++j) {
            double distance_x = fabs(xi - x[j]);
            double distance_y = fabs(yi - y[j]);

            row_sum_x += distance_x;
            mean_x[j] += distance_x;
            row_sum_y += distance_y;
            mean_y[j] += distance_y;
        }
        mean_x[i] = row_sum_x;
        mean_y[i] = row_sum_y;
    }

    for (i = 0; i < n; ++i) {
        total_x += mean_x[i];
        total_y += mean_y[i];
    }
    n_squared = (double)n * (double)n;
    grand_x = total_x / n_squared;
    grand_y = total_y / n_squared;
    for (i = 0; i < n; ++i) {
        mean_x[i] /= (double)n;
        mean_y[i] /= (double)n;
    }

    for (i = 0; i < n; ++i) {
        size_t j;
        double diagonal_a = -2.0 * mean_x[i] + grand_x;
        double diagonal_b = -2.0 * mean_y[i] + grand_y;

        sum_ab += diagonal_a * diagonal_b;
        sum_aa += diagonal_a * diagonal_a;
        sum_bb += diagonal_b * diagonal_b;

        for (j = i + 1; j < n; ++j) {
            double centered_a =
                fabs(x[i] - x[j]) - mean_x[i] - mean_x[j] + grand_x;
            double centered_b =
                fabs(y[i] - y[j]) - mean_y[i] - mean_y[j] + grand_y;

            sum_ab += 2.0 * centered_a * centered_b;
            sum_aa += 2.0 * centered_a * centered_a;
            sum_bb += 2.0 * centered_b * centered_b;
        }
    }

    free(mean_x);
    free(mean_y);

    dcov2 = sum_ab / n_squared;
    dvarx2 = sum_aa / n_squared;
    dvary2 = sum_bb / n_squared;
    if (dcov2 > 0.0 && dvarx2 > 0.0 && dvary2 > 0.0) {
        dcor = sqrt(dcov2 / sqrt(dvarx2 * dvary2));
    }

    plhs[0] = bxCreateDoubleScalar(dcor);
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleScalar(dcov2);
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar(dvarx2);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar(dvary2);
    }
}
