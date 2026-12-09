#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    size_t n;
    size_t replicates;
    uint64_t seed = UINT64_C(5489);
    double* output;
    size_t replicate;

    if (nlhs != 1) {
        bxErrMsgTxt(
            "bootstrap_indices_bex_c returns exactly one output.");
        return;
    }
    if (nrhs < 2 || nrhs > 3) {
        bxErrMsgTxt(
            "Usage: indices = bootstrap_indices_bex_c(n, B, seed)");
        return;
    }
    if (!bu_read_positive_size(prhs[0], "n", &n) ||
        !bu_read_positive_size(prhs[1], "B", &replicates)) {
        return;
    }
    if (nrhs >= 3 && !bu_read_seed(prhs[2], "seed", &seed)) {
        return;
    }
    if (replicates > SIZE_MAX / n) {
        bxErrMsgTxt("The bootstrap index matrix is too large.");
        return;
    }

    plhs[0] = bxCreateDoubleMatrix(
        (baSize)n,
        (baSize)replicates,
        bxREAL);
    output = bxGetDoublesRW(plhs[0]);
    for (replicate = 0; replicate < replicates; ++replicate) {
        size_t row;
        for (row = 0; row < n; ++row) {
            output[replicate * n + row] =
                (double)(bu_random_index(&seed, n) + 1);
        }
    }
}
