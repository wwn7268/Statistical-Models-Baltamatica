#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    size_t n;
    size_t replicates;
    uint64_t seed = UINT64_C(5489);
    size_t* order = NULL;
    double* output;
    size_t replicate;

    if (nlhs != 1) {
        bxErrMsgTxt(
            "permutation_indices_bex_c returns exactly one output.");
        return;
    }
    if (nrhs < 2 || nrhs > 3) {
        bxErrMsgTxt(
            "Usage: indices = permutation_indices_bex_c(n, B, seed)");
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
        bxErrMsgTxt("The permutation index matrix is too large.");
        return;
    }

    order = (size_t*)malloc(n * sizeof(size_t));
    if (order == NULL) {
        bxErrMsgTxt(
            "Memory allocation failed in permutation_indices_bex_c.");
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
            order[row] = row;
        }
        bu_shuffle_size_t(order, n, &seed);
        for (row = 0; row < n; ++row) {
            output[replicate * n + row] = (double)(order[row] + 1);
        }
    }
    free(order);
}
