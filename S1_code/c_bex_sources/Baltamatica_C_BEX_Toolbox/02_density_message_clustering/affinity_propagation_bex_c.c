#include "../common/bex_utils.h"

static int compare_doubles(const void* first, const void* second) {
    double a = *(const double*)first;
    double b = *(const double*)second;
    return (a > b) - (a < b);
}

static double median_off_diagonal(const double* similarity, size_t n) {
    size_t count = n * (n - 1);
    double* values = (double*)malloc(count * sizeof(double));
    size_t index = 0;
    size_t row;
    double result;

    if (values == NULL) {
        return NAN;
    }
    for (row = 0; row < n; ++row) {
        size_t column;
        for (column = 0; column < n; ++column) {
            if (row != column) {
                values[index++] = similarity[row * n + column];
            }
        }
    }
    qsort(values, count, sizeof(double), compare_doubles);
    if (count % 2 == 0) {
        result = 0.5 * (values[count / 2 - 1] + values[count / 2]);
    } else {
        result = values[count / 2];
    }
    free(values);
    return result;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    size_t n;
    size_t dimensions;
    double preference = NAN;
    size_t max_iterations = 200;
    double damping = 0.7;
    size_t convergence_iterations = 15;
    double* similarity = NULL;
    double* responsibility = NULL;
    double* availability = NULL;
    unsigned char* previous_exemplars = NULL;
    size_t* exemplars = NULL;
    size_t exemplar_count = 0;
    size_t stable_iterations = 0;
    size_t iteration;
    int converged = 0;

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt(
            "affinity_propagation_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs < 1 || nrhs > 5) {
        bxErrMsgTxt(
            "Usage: [labels, exemplars, iterations, converged] = "
            "affinity_propagation_bex_c("
            "X, preference, maxIter, damping, convIter)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions)) {
        return;
    }
    if (n < 2) {
        bxErrMsgTxt("X must contain at least two rows.");
        return;
    }
    if (n > SIZE_MAX / n ||
        n * n > SIZE_MAX / sizeof(double)) {
        bxErrMsgTxt("The AP similarity matrix is too large.");
        return;
    }
    if (nrhs >= 2 &&
        !bu_read_finite_scalar(prhs[1], "preference", &preference)) {
        return;
    }
    if (nrhs >= 3 &&
        !bu_read_positive_size(prhs[2], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_finite_scalar(prhs[3], "damping", &damping)) {
        return;
    }
    if (damping < 0.5 || damping >= 1.0) {
        bxErrMsgTxt("damping must be in [0.5, 1).");
        return;
    }
    if (nrhs >= 5 &&
        !bu_read_positive_size(
            prhs[4],
            "convIter",
            &convergence_iterations)) {
        return;
    }

    similarity = (double*)malloc(n * n * sizeof(double));
    responsibility = (double*)calloc(n * n, sizeof(double));
    availability = (double*)calloc(n * n, sizeof(double));
    previous_exemplars =
        (unsigned char*)malloc(n * sizeof(unsigned char));
    exemplars = (size_t*)malloc(n * sizeof(size_t));
    if (similarity == NULL || responsibility == NULL ||
        availability == NULL || previous_exemplars == NULL ||
        exemplars == NULL) {
        free(similarity);
        free(responsibility);
        free(availability);
        free(previous_exemplars);
        free(exemplars);
        bxErrMsgTxt(
            "Memory allocation failed in affinity_propagation_bex_c.");
        return;
    }

    {
        size_t row;
        for (row = 0; row < n; ++row) {
            size_t column;
            for (column = 0; column < n; ++column) {
                similarity[row * n + column] =
                    -bu_squared_distance_rows(
                        data,
                        n,
                        dimensions,
                        row,
                        column);
            }
            previous_exemplars[row] = 2;
        }
    }

    if (!isfinite(preference)) {
        preference = median_off_diagonal(similarity, n);
        if (!isfinite(preference)) {
            free(similarity);
            free(responsibility);
            free(availability);
            free(previous_exemplars);
            free(exemplars);
            bxErrMsgTxt("Unable to calculate the AP preference.");
            return;
        }
    }
    {
        size_t diagonal;
        for (diagonal = 0; diagonal < n; ++diagonal) {
            similarity[diagonal * n + diagonal] = preference;
        }
    }

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t row;

        for (row = 0; row < n; ++row) {
            size_t column;
            size_t largest_index = 0;
            double largest = -DBL_MAX;
            double second_largest = -DBL_MAX;

            for (column = 0; column < n; ++column) {
                double value =
                    availability[row * n + column] +
                    similarity[row * n + column];
                if (value > largest) {
                    second_largest = largest;
                    largest = value;
                    largest_index = column;
                } else if (value > second_largest) {
                    second_largest = value;
                }
            }

            for (column = 0; column < n; ++column) {
                size_t index = row * n + column;
                double candidate = similarity[index] -
                    (column == largest_index ? second_largest : largest);
                responsibility[index] =
                    damping * responsibility[index] +
                    (1.0 - damping) * candidate;
            }
        }

        {
            size_t column;
            for (column = 0; column < n; ++column) {
                double positive_sum = 0.0;

                for (row = 0; row < n; ++row) {
                    if (row != column &&
                        responsibility[row * n + column] > 0.0) {
                        positive_sum +=
                            responsibility[row * n + column];
                    }
                }
                for (row = 0; row < n; ++row) {
                    size_t index = row * n + column;
                    double candidate;

                    if (row == column) {
                        candidate = positive_sum;
                    } else {
                        double own_positive =
                            responsibility[index] > 0.0
                            ? responsibility[index]
                            : 0.0;
                        candidate =
                            responsibility[column * n + column] +
                            positive_sum - own_positive;
                        if (candidate > 0.0) {
                            candidate = 0.0;
                        }
                    }
                    availability[index] =
                        damping * availability[index] +
                        (1.0 - damping) * candidate;
                }
            }
        }

        {
            size_t current_count = 0;
            int unchanged = 1;

            for (row = 0; row < n; ++row) {
                unsigned char is_exemplar =
                    availability[row * n + row] +
                    responsibility[row * n + row] > 0.0
                    ? 1
                    : 0;
                if (is_exemplar != previous_exemplars[row]) {
                    unchanged = 0;
                }
                previous_exemplars[row] = is_exemplar;
                current_count += is_exemplar;
            }
            if (unchanged && current_count > 0) {
                ++stable_iterations;
            } else {
                stable_iterations = 0;
            }
            if (stable_iterations >= convergence_iterations) {
                converged = 1;
                ++iteration;
                break;
            }
        }
    }

    {
        size_t row;
        for (row = 0; row < n; ++row) {
            if (availability[row * n + row] +
                responsibility[row * n + row] > 0.0) {
                exemplars[exemplar_count++] = row;
            }
        }
        if (exemplar_count == 0) {
            size_t best = 0;
            double best_value =
                availability[0] + responsibility[0];
            for (row = 1; row < n; ++row) {
                double value =
                    availability[row * n + row] +
                    responsibility[row * n + row];
                if (value > best_value) {
                    best_value = value;
                    best = row;
                }
            }
            exemplars[0] = best;
            exemplar_count = 1;
        }
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t row;

        for (row = 0; row < n; ++row) {
            size_t exemplar_position;
            size_t best_position = 0;
            double best_similarity =
                similarity[row * n + exemplars[0]];

            for (exemplar_position = 1;
                 exemplar_position < exemplar_count;
                 ++exemplar_position) {
                double value = similarity[
                    row * n + exemplars[exemplar_position]];
                if (value > best_similarity) {
                    best_similarity = value;
                    best_position = exemplar_position;
                }
            }
            output[row] = (double)(best_position + 1);
        }
        {
            size_t exemplar_position;
            for (exemplar_position = 0;
                 exemplar_position < exemplar_count;
                 ++exemplar_position) {
                output[exemplars[exemplar_position]] =
                    (double)(exemplar_position + 1);
            }
        }
    }
    if (nlhs >= 2) {
        double* output;
        size_t exemplar_position;

        plhs[1] = bxCreateDoubleMatrix(
            (baSize)exemplar_count,
            1,
            bxREAL);
        output = bxGetDoublesRW(plhs[1]);
        for (exemplar_position = 0;
             exemplar_position < exemplar_count;
             ++exemplar_position) {
            output[exemplar_position] =
                (double)(exemplars[exemplar_position] + 1);
        }
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar((double)iteration);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar(converged ? 1.0 : 0.0);
    }

    free(similarity);
    free(responsibility);
    free(availability);
    free(previous_exemplars);
    free(exemplars);
}
