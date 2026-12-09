#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* x;
    const double* y;
    size_t n_x;
    size_t n_y;
    size_t concordant = 0;
    size_t discordant = 0;
    size_t ties_x = 0;
    size_t ties_y = 0;
    size_t ties_both = 0;
    size_t first;
    double tau;
    double denominator;

    if (nlhs < 1 || nlhs > 6) {
        bxErrMsgTxt("kendall_tau_bex_c returns 1 to 6 outputs.");
        return;
    }
    if (nrhs != 2) {
        bxErrMsgTxt(
            "Usage: [tau, concordant, discordant, tiesX, tiesY, tiesBoth] "
            "= kendall_tau_bex_c(x, y)");
        return;
    }
    if (!bu_get_vector(prhs[0], "x", &x, &n_x) ||
        !bu_get_vector(prhs[1], "y", &y, &n_y)) {
        return;
    }
    if (n_x != n_y) {
        bxErrMsgTxt("x and y must have the same length.");
        return;
    }
    if (n_x < 2) {
        bxErrMsgTxt("x and y must contain at least two observations.");
        return;
    }

    for (first = 0; first + 1 < n_x; ++first) {
        size_t second;

        for (second = first + 1; second < n_x; ++second) {
            double difference_x = x[second] - x[first];
            double difference_y = y[second] - y[first];

            if (difference_x == 0.0 && difference_y == 0.0) {
                ++ties_both;
            } else if (difference_x == 0.0) {
                ++ties_x;
            } else if (difference_y == 0.0) {
                ++ties_y;
            } else if (
                (difference_x > 0.0 && difference_y > 0.0) ||
                (difference_x < 0.0 && difference_y < 0.0)) {
                ++concordant;
            } else {
                ++discordant;
            }
        }
    }

    denominator = sqrt(
        ((double)concordant + (double)discordant + (double)ties_x) *
        ((double)concordant + (double)discordant + (double)ties_y));
    if (denominator <= 0.0) {
        bxErrMsgTxt(
            "Kendall tau-b is undefined because a vector is constant.");
        return;
    }
    tau = ((double)concordant - (double)discordant) / denominator;

    plhs[0] = bxCreateDoubleScalar(tau);
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleScalar((double)concordant);
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar((double)discordant);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar((double)ties_x);
    }
    if (nlhs >= 5) {
        plhs[4] = bxCreateDoubleScalar((double)ties_y);
    }
    if (nlhs >= 6) {
        plhs[5] = bxCreateDoubleScalar((double)ties_both);
    }
}
