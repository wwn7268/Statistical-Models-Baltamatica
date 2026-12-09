#include "../common/bex_utils.h"

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    const double* response;
    size_t n;
    size_t dimensions;
    size_t response_length;
    double lambda;
    size_t max_iterations = 1000;
    double tolerance = 1e-7;
    double standardize_value = 1.0;
    int standardize;
    double* transformed = NULL;
    double* centered_response = NULL;
    double* feature_means = NULL;
    double* feature_scales = NULL;
    double* column_norms = NULL;
    double* coefficients = NULL;
    double* residual = NULL;
    double response_mean = 0.0;
    size_t iteration;
    double objective;
    double intercept;

    if (nlhs < 1 || nlhs > 5) {
        bxErrMsgTxt("lasso_cd_bex_c returns 1 to 5 outputs.");
        return;
    }
    if (nrhs < 3 || nrhs > 6) {
        bxErrMsgTxt(
            "Usage: [beta, intercept, fitted, objective, iterations] = "
            "lasso_cd_bex_c(X, y, lambda, maxIter, tol, standardize)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions) ||
        !bu_get_vector(prhs[1], "y", &response, &response_length) ||
        !bu_read_finite_scalar(prhs[2], "lambda", &lambda)) {
        return;
    }
    if (response_length != n) {
        bxErrMsgTxt("length(y) must equal size(X,1).");
        return;
    }
    if (lambda < 0.0) {
        bxErrMsgTxt("lambda must be nonnegative.");
        return;
    }
    if (nrhs >= 4 &&
        !bu_read_positive_size(prhs[3], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 5 &&
        !bu_read_finite_scalar(prhs[4], "tol", &tolerance)) {
        return;
    }
    if (tolerance <= 0.0) {
        bxErrMsgTxt("tol must be positive.");
        return;
    }
    if (nrhs >= 6 &&
        !bu_read_finite_scalar(
            prhs[5],
            "standardize",
            &standardize_value)) {
        return;
    }
    standardize = standardize_value != 0.0;

    transformed = (double*)malloc(n * dimensions * sizeof(double));
    centered_response = (double*)malloc(n * sizeof(double));
    feature_means = (double*)malloc(dimensions * sizeof(double));
    feature_scales = (double*)malloc(dimensions * sizeof(double));
    column_norms = (double*)malloc(dimensions * sizeof(double));
    coefficients = (double*)calloc(dimensions, sizeof(double));
    residual = (double*)malloc(n * sizeof(double));
    if (transformed == NULL || centered_response == NULL ||
        feature_means == NULL || feature_scales == NULL ||
        column_norms == NULL || coefficients == NULL ||
        residual == NULL) {
        free(transformed);
        free(centered_response);
        free(feature_means);
        free(feature_scales);
        free(column_norms);
        free(coefficients);
        free(residual);
        bxErrMsgTxt("Memory allocation failed in lasso_cd_bex_c.");
        return;
    }

    {
        size_t row;
        for (row = 0; row < n; ++row) {
            response_mean += response[row];
        }
        response_mean /= (double)n;
        for (row = 0; row < n; ++row) {
            centered_response[row] = response[row] - response_mean;
            residual[row] = centered_response[row];
        }
    }

    {
        size_t column;
        for (column = 0; column < dimensions; ++column) {
            size_t row;
            double mean = 0.0;
            double scale = 0.0;
            double norm = 0.0;

            for (row = 0; row < n; ++row) {
                mean += data[column * n + row];
            }
            mean /= (double)n;
            for (row = 0; row < n; ++row) {
                double difference = data[column * n + row] - mean;
                scale += difference * difference;
            }
            scale = standardize ? sqrt(scale / (double)n) : 1.0;
            if (scale <= 1e-15) {
                scale = 1.0;
            }
            feature_means[column] = mean;
            feature_scales[column] = scale;

            for (row = 0; row < n; ++row) {
                double value =
                    (data[column * n + row] - mean) / scale;
                transformed[column * n + row] = value;
                norm += value * value;
            }
            column_norms[column] = norm / (double)n;
        }
    }

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t column;
        double maximum_change = 0.0;

        for (column = 0; column < dimensions; ++column) {
            size_t row;
            double old_value = coefficients[column];
            double correlation = column_norms[column] * old_value;
            double new_value;
            double change;

            if (column_norms[column] <= 1e-20) {
                coefficients[column] = 0.0;
                continue;
            }
            for (row = 0; row < n; ++row) {
                correlation +=
                    transformed[column * n + row] * residual[row] /
                    (double)n;
            }
            new_value =
                bu_soft_threshold(correlation, lambda) /
                column_norms[column];
            change = new_value - old_value;
            coefficients[column] = new_value;

            if (change != 0.0) {
                for (row = 0; row < n; ++row) {
                    residual[row] -=
                        transformed[column * n + row] * change;
                }
            }
            if (fabs(change) > maximum_change) {
                maximum_change = fabs(change);
            }
        }
        if (maximum_change <= tolerance) {
            ++iteration;
            break;
        }
    }

    intercept = response_mean;
    {
        size_t column;
        for (column = 0; column < dimensions; ++column) {
            double original_coefficient =
                coefficients[column] / feature_scales[column];
            intercept -=
                original_coefficient * feature_means[column];
        }
    }

    objective = 0.0;
    {
        size_t row;
        for (row = 0; row < n; ++row) {
            double fitted = response_mean;
            size_t column;
            for (column = 0; column < dimensions; ++column) {
                fitted +=
                    transformed[column * n + row] *
                    coefficients[column];
            }
            {
                double difference = response[row] - fitted;
                objective += difference * difference / (2.0 * (double)n);
            }
        }
        {
            size_t column;
            for (column = 0; column < dimensions; ++column) {
                objective += lambda * fabs(coefficients[column]);
            }
        }
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)dimensions, 1, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t column;
        for (column = 0; column < dimensions; ++column) {
            output[column] =
                coefficients[column] / feature_scales[column];
        }
    }
    if (nlhs >= 2) {
        plhs[1] = bxCreateDoubleScalar(intercept);
    }
    if (nlhs >= 3) {
        double* output;
        size_t row;

        plhs[2] = bxCreateDoubleMatrix((baSize)n, 1, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        for (row = 0; row < n; ++row) {
            size_t column;
            double fitted = intercept;
            for (column = 0; column < dimensions; ++column) {
                fitted +=
                    data[column * n + row] *
                    coefficients[column] /
                    feature_scales[column];
            }
            output[row] = fitted;
        }
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar(objective);
    }
    if (nlhs >= 5) {
        plhs[4] = bxCreateDoubleScalar((double)iteration);
    }

    free(transformed);
    free(centered_response);
    free(feature_means);
    free(feature_scales);
    free(column_norms);
    free(coefficients);
    free(residual);
}
