#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    size_t n;
    size_t dimensions;
    double epsilon;
    double epsilon_squared;
    size_t minimum_points;
    unsigned char* is_core = NULL;
    size_t* labels = NULL;
    size_t* queue = NULL;
    size_t cluster_count = 0;
    size_t row;

    if (nlhs < 1 || nlhs > 3) {
        bxErrMsgTxt("dbscan_bex_c returns 1 to 3 outputs.");
        return;
    }
    if (nrhs != 3) {
        bxErrMsgTxt(
            "Usage: [labels, clusterCount, coreMask] = "
            "dbscan_bex_c(X, epsilon, minPts)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions) ||
        !bu_read_finite_scalar(prhs[1], "epsilon", &epsilon) ||
        !bu_read_positive_size(prhs[2], "minPts", &minimum_points)) {
        return;
    }
    if (epsilon <= 0.0) {
        bxErrMsgTxt("epsilon must be positive.");
        return;
    }
    epsilon_squared = epsilon * epsilon;

    is_core = (unsigned char*)calloc(n, sizeof(unsigned char));
    labels = (size_t*)malloc(n * sizeof(size_t));
    queue = (size_t*)malloc(n * sizeof(size_t));
    if (is_core == NULL || labels == NULL || queue == NULL) {
        free(is_core);
        free(labels);
        free(queue);
        bxErrMsgTxt("Memory allocation failed in dbscan_bex_c.");
        return;
    }

    for (row = 0; row < n; ++row) {
        size_t other;
        size_t neighbor_count = 0;

        labels[row] = SIZE_MAX;
        for (other = 0; other < n; ++other) {
            if (bu_squared_distance_rows(
                    data,
                    n,
                    dimensions,
                    row,
                    other) <= epsilon_squared) {
                ++neighbor_count;
            }
        }
        is_core[row] = neighbor_count >= minimum_points ? 1 : 0;
    }

    for (row = 0; row < n; ++row) {
        size_t queue_head;
        size_t queue_tail;

        if (labels[row] != SIZE_MAX) {
            continue;
        }
        if (!is_core[row]) {
            labels[row] = 0;
            continue;
        }

        ++cluster_count;
        labels[row] = cluster_count;
        queue[0] = row;
        queue_head = 0;
        queue_tail = 1;

        while (queue_head < queue_tail) {
            size_t current = queue[queue_head++];
            size_t other;

            for (other = 0; other < n; ++other) {
                if (bu_squared_distance_rows(
                        data,
                        n,
                        dimensions,
                        current,
                        other) > epsilon_squared) {
                    continue;
                }
                if (labels[other] == SIZE_MAX) {
                    labels[other] = cluster_count;
                    if (is_core[other]) {
                        queue[queue_tail++] = other;
                    }
                } else if (labels[other] == 0) {
                    labels[other] = cluster_count;
                }
            }
        }
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        for (row = 0; row < n; ++row) {
            output[row] = (double)labels[row];
        }
    }
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleScalar((double)cluster_count);
    }
    if (nlhs >= 3) {
        double* output;

        plhs[2] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        for (row = 0; row < n; ++row) {
            output[row] = is_core[row] ? 1.0 : 0.0;
        }
    }

    free(is_core);
    free(labels);
    free(queue);
}
