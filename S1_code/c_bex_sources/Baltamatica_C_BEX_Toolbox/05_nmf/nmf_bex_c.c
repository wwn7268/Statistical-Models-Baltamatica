#include "../common/bex_utils.h"

static double reconstruction_error(
    const double* values,
    size_t rows,
    size_t columns,
    const double* w,
    const double* h,
    size_t rank) {
    size_t column;
    double squared_error = 0.0;

    for (column = 0; column < columns; ++column) {
        size_t row;
        for (row = 0; row < rows; ++row) {
            size_t component;
            double approximation = 0.0;

            for (component = 0; component < rank; ++component) {
                approximation +=
                    w[component * rows + row] *
                    h[column * rank + component];
            }
            {
                double difference =
                    values[column * rows + row] - approximation;
                squared_error += difference * difference;
            }
        }
    }
    return sqrt(squared_error);
}

static void normalize_factors(
    double* w,
    size_t rows,
    double* h,
    size_t columns,
    size_t rank) {
    size_t component;

    for (component = 0; component < rank; ++component) {
        size_t row;
        size_t column;
        double scale = 0.0;

        for (row = 0; row < rows; ++row) {
            scale += w[component * rows + row];
        }
        if (scale <= DBL_MIN) {
            continue;
        }
        for (row = 0; row < rows; ++row) {
            w[component * rows + row] /= scale;
        }
        for (column = 0; column < columns; ++column) {
            h[column * rank + component] *= scale;
        }
    }
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* values;
    size_t rows;
    size_t columns;
    size_t rank;
    size_t max_iterations = 500;
    double tolerance = 1e-6;
    uint64_t seed = UINT64_C(5489);
    double* w = NULL;
    double* h = NULL;
    double* gram_w = NULL;
    double* gram_h = NULL;
    size_t iteration;
    double error = DBL_MAX;
    double previous_error = DBL_MAX;
    double mean_value = 0.0;
    size_t index;

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt("nmf_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 5) {
        bxErrMsgTxt(
            "Usage: [W, H, error, iterations] = "
            "nmf_bex_c(V, rank, maxIter, tol, seed)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "V", &values, &rows, &columns) ||
        !bu_read_positive_size(prhs[1], "rank", &rank)) {
        return;
    }
    if (rank > rows || rank > columns) {
        bxErrMsgTxt("rank must not exceed min(size(V)).");
        return;
    }
    if (nrhs >= 3 &&
        !bu_read_positive_size(prhs[2], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_finite_scalar(prhs[3], "tol", &tolerance)) {
        return;
    }
    if (tolerance <= 0.0) {
        bxErrMsgTxt("tol must be positive.");
        return;
    }
    if (nrhs >= 5 && !bu_read_seed(prhs[4], "seed", &seed)) {
        return;
    }
    for (index = 0; index < rows * columns; ++index) {
        if (values[index] < 0.0) {
            bxErrMsgTxt("V must be elementwise nonnegative.");
            return;
        }
        mean_value += values[index];
    }
    mean_value /= (double)(rows * columns);

    if (rank > SIZE_MAX / rows || rank > SIZE_MAX / columns ||
        rank > SIZE_MAX / rank) {
        bxErrMsgTxt("The NMF workspace is too large.");
        return;
    }
    w = (double*)malloc(rows * rank * sizeof(double));
    h = (double*)malloc(rank * columns * sizeof(double));
    gram_w = (double*)malloc(rank * rank * sizeof(double));
    gram_h = (double*)malloc(rank * rank * sizeof(double));
    if (w == NULL || h == NULL || gram_w == NULL || gram_h == NULL) {
        free(w);
        free(h);
        free(gram_w);
        free(gram_h);
        bxErrMsgTxt("Memory allocation failed in nmf_bex_c.");
        return;
    }

    for (index = 0; index < rows * rank; ++index) {
        w[index] = 0.5 + bu_uniform(&seed);
    }
    for (index = 0; index < rank * columns; ++index) {
        h[index] =
            (mean_value > 0.0 ? mean_value : 1.0) *
            (0.5 + bu_uniform(&seed)) / (double)rank;
    }

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t first;

        for (first = 0; first < rank; ++first) {
            size_t second;
            for (second = 0; second < rank; ++second) {
                size_t row;
                double value = 0.0;
                for (row = 0; row < rows; ++row) {
                    value +=
                        w[first * rows + row] *
                        w[second * rows + row];
                }
                gram_w[second * rank + first] = value;
            }
        }

        {
            size_t column;
            for (column = 0; column < columns; ++column) {
                size_t component;
                for (component = 0; component < rank; ++component) {
                    size_t row;
                    size_t other;
                    double numerator = 0.0;
                    double denominator = 0.0;

                    for (row = 0; row < rows; ++row) {
                        numerator +=
                            w[component * rows + row] *
                            values[column * rows + row];
                    }
                    for (other = 0; other < rank; ++other) {
                        denominator +=
                            gram_w[other * rank + component] *
                            h[column * rank + other];
                    }
                    h[column * rank + component] *=
                        numerator / (denominator + 1e-15);
                    if (h[column * rank + component] < 1e-300) {
                        h[column * rank + component] = 1e-300;
                    }
                }
            }
        }

        for (first = 0; first < rank; ++first) {
            size_t second;
            for (second = 0; second < rank; ++second) {
                size_t column;
                double value = 0.0;
                for (column = 0; column < columns; ++column) {
                    value +=
                        h[column * rank + first] *
                        h[column * rank + second];
                }
                gram_h[second * rank + first] = value;
            }
        }

        {
            size_t component;
            for (component = 0; component < rank; ++component) {
                size_t row;
                for (row = 0; row < rows; ++row) {
                    size_t column;
                    size_t other;
                    double numerator = 0.0;
                    double denominator = 0.0;

                    for (column = 0; column < columns; ++column) {
                        numerator +=
                            values[column * rows + row] *
                            h[column * rank + component];
                    }
                    for (other = 0; other < rank; ++other) {
                        denominator +=
                            w[other * rows + row] *
                            gram_h[component * rank + other];
                    }
                    w[component * rows + row] *=
                        numerator / (denominator + 1e-15);
                    if (w[component * rows + row] < 1e-300) {
                        w[component * rows + row] = 1e-300;
                    }
                }
            }
        }

        normalize_factors(w, rows, h, columns, rank);
        error = reconstruction_error(
            values,
            rows,
            columns,
            w,
            h,
            rank);
        if (iteration > 0 &&
            fabs(previous_error - error) <=
            tolerance * (1.0 + previous_error)) {
            ++iteration;
            break;
        }
        previous_error = error;
    }

    plhs[0] = bxCreateDoubleMatrix(
        (baSize)rows,
        (baSize)rank,
        bxREAL);
    memcpy(
        bxGetDoublesRW(plhs[0]),
        w,
        rows * rank * sizeof(double));
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleMatrix(
            (baSize)rank,
            (baSize)columns,
            bxREAL);
        memcpy(
            bxGetDoublesRW(plhs[1]),
            h,
            rank * columns * sizeof(double));
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar(error);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar((double)iteration);
    }

    free(w);
    free(h);
    free(gram_w);
    free(gram_h);
}
