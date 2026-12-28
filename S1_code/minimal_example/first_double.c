#include "bex/bex.h"
BEX_EXPORT void bexFunction(int nlhs, bxArray *plhs[],
                            int nrhs, const bxArray *prhs[]) {
    if (nrhs != 1 || nlhs != 1)
        bxErrMsgTxt("one input and one output required");
    if (!bxIsRealDouble(prhs[0]) ||
        bxGetNumberOfElements(prhs[0]) < 1)
        bxErrMsgTxt("nonempty real double input required");
    const double *x = bxGetDoublesRO(prhs[0]);
    plhs[0] = bxCreateDoubleScalar(x[0]);
}
