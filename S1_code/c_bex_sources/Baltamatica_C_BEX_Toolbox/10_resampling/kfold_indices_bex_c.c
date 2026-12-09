#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    size_t n;
    size_t k;
    uint64_t seed = UINT64_C(5489);
    double shuffle_value = 1.0;
    size_t* order = NULL;
    double* output;
    size_t position;

    if (nlhs != 1) {
        bxErrMsgTxt("kfold_indices_bex_c returns exactly one output.");
        return;
    }
    if (nrhs < 2 || nrhs > 4) {
        bxErrMsgTxt(
            "Usage: folds = kfold_indices_bex_c(n, k, seed, shuffle)");
        return;
    }
    if (!bu_read_positive_size(prhs[0], "n", &n) ||
        !bu_read_positive_size(prhs[1], "k", &k)) {
        return;
    }
    if (k > n) {
        bxErrMsgTxt("k must not exceed n.");
        return;
    }
    if (nrhs >= 3 && !bu_read_seed(prhs[2], "seed", &seed)) {
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_finite_scalar(prhs[3], "shuffle", &shuffle_value)) {
        return;
    }

    order = (size_t*)malloc(n * sizeof(size_t));
    if (order == NULL) {
        bxErrMsgTxt("Memory allocation failed in kfold_indices_bex_c.");
        return;
    }
    for (position = 0; position < n; ++position) {
        order[position] = position;
    }
    if (shuffle_value != 0.0) {
        bu_shuffle_size_t(order, n, &seed);
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
    output = bxGetDoublesRW(plhs[0]);
    for (position = 0; position < n; ++position) {
        output[order[position]] = (double)(position % k + 1);
    }
    free(order);
}
