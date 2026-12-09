#include "../common/bex_utils.h"

static int compare_doubles(const void* first, const void* second) {
    double a = *(const double*)first;
    double b = *(const double*)second;
    return (a > b) - (a < b);
}

static size_t find_class(
    const double* classes,
    size_t class_count,
    double label) {
    size_t lower = 0;
    size_t upper = class_count;

    while (lower < upper) {
        size_t middle = lower + (upper - lower) / 2;
        if (classes[middle] < label) {
            lower = middle + 1;
        } else {
            upper = middle;
        }
    }
    return lower;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* training;
    const double* labels;
    const double* test;
    size_t training_rows;
    size_t training_columns;
    size_t label_count;
    size_t test_rows;
    size_t test_columns;
    size_t k;
    double weighted_value = 0.0;
    int weighted;
    double* classes = NULL;
    size_t class_count = 0;
    double* best_distances = NULL;
    size_t* best_indices = NULL;
    double* votes = NULL;
    bxArray* prediction_array = NULL;
    bxArray* score_array = NULL;
    double* predictions;
    double* scores = NULL;
    size_t test_row;

    if (nlhs < 1 || nlhs > 3) {
        bxErrMsgTxt("knn_predict_bex_c returns 1 to 3 outputs.");
        return;
    }
    if (nrhs < 4 || nrhs > 5) {
        bxErrMsgTxt(
            "Usage: [predicted, scores, classes] = "
            "knn_predict_bex_c(Xtrain, ytrain, Xtest, k, weighted)");
        return;
    }
    if (!bu_get_matrix(
            prhs[0],
            "Xtrain",
            &training,
            &training_rows,
            &training_columns) ||
        !bu_get_vector(prhs[1], "ytrain", &labels, &label_count) ||
        !bu_get_matrix(
            prhs[2],
            "Xtest",
            &test,
            &test_rows,
            &test_columns) ||
        !bu_read_positive_size(prhs[3], "k", &k)) {
        return;
    }
    if (label_count != training_rows) {
        bxErrMsgTxt("length(ytrain) must equal size(Xtrain,1).");
        return;
    }
    if (test_columns != training_columns) {
        bxErrMsgTxt(
            "Xtrain and Xtest must have the same number of columns.");
        return;
    }
    if (k > training_rows) {
        bxErrMsgTxt("k must not exceed size(Xtrain,1).");
        return;
    }
    if (nrhs >= 5 &&
        !bu_read_finite_scalar(prhs[4], "weighted", &weighted_value)) {
        return;
    }
    weighted = weighted_value != 0.0;

    classes = (double*)malloc(training_rows * sizeof(double));
    best_distances = (double*)malloc(k * sizeof(double));
    best_indices = (size_t*)malloc(k * sizeof(size_t));
    votes = (double*)malloc(training_rows * sizeof(double));
    if (classes == NULL || best_distances == NULL ||
        best_indices == NULL || votes == NULL) {
        free(classes);
        free(best_distances);
        free(best_indices);
        free(votes);
        bxErrMsgTxt("Memory allocation failed in knn_predict_bex_c.");
        return;
    }

    memcpy(classes, labels, training_rows * sizeof(double));
    qsort(classes, training_rows, sizeof(double), compare_doubles);
    {
        size_t index;
        for (index = 0; index < training_rows; ++index) {
            if (index == 0 || classes[index] != classes[index - 1]) {
                classes[class_count++] = classes[index];
            }
        }
    }

    prediction_array = bxCreateDoubleMatrix((baSize)test_rows, 1, bxREAL);
    predictions = bxGetDoublesRW(prediction_array);
    plhs[0] = prediction_array;

    if (nlhs >= 2) {
        score_array = bxCreateDoubleMatrix(
            (baSize)test_rows,
            (baSize)class_count,
            bxREAL);
        scores = bxGetDoublesRW(score_array);
        memset(
            scores,
            0,
            test_rows * class_count * sizeof(double));
        plhs[1] = score_array;
    }

    for (test_row = 0; test_row < test_rows; ++test_row) {
        size_t neighbor;
        size_t training_row;
        double total_vote = 0.0;
        size_t best_class = 0;

        for (neighbor = 0; neighbor < k; ++neighbor) {
            best_distances[neighbor] = DBL_MAX;
            best_indices[neighbor] = SIZE_MAX;
        }
        for (training_row = 0;
             training_row < training_rows;
             ++training_row) {
            size_t column;
            size_t insertion = k;
            double distance = 0.0;

            for (column = 0; column < training_columns; ++column) {
                double difference =
                    test[column * test_rows + test_row] -
                    training[column * training_rows + training_row];
                distance += difference * difference;
            }
            for (neighbor = 0; neighbor < k; ++neighbor) {
                if (distance < best_distances[neighbor] ||
                    (distance == best_distances[neighbor] &&
                     training_row < best_indices[neighbor])) {
                    insertion = neighbor;
                    break;
                }
            }
            if (insertion < k) {
                for (neighbor = k - 1; neighbor > insertion; --neighbor) {
                    best_distances[neighbor] =
                        best_distances[neighbor - 1];
                    best_indices[neighbor] = best_indices[neighbor - 1];
                }
                best_distances[insertion] = distance;
                best_indices[insertion] = training_row;
            }
        }

        memset(votes, 0, class_count * sizeof(double));
        for (neighbor = 0; neighbor < k; ++neighbor) {
            size_t class_index = find_class(
                classes,
                class_count,
                labels[best_indices[neighbor]]);
            double vote = weighted
                ? 1.0 / (sqrt(best_distances[neighbor]) + 1e-12)
                : 1.0;
            votes[class_index] += vote;
            total_vote += vote;
        }
        for (neighbor = 1; neighbor < class_count; ++neighbor) {
            if (votes[neighbor] > votes[best_class]) {
                best_class = neighbor;
            }
        }
        predictions[test_row] = classes[best_class];
        if (scores != NULL) {
            size_t class_index;
            for (class_index = 0;
                 class_index < class_count;
                 ++class_index) {
                scores[class_index * test_rows + test_row] =
                    votes[class_index] / total_vote;
            }
        }
    }

    if (nlhs >= 3) {
        double* output;
        plhs[2] = bxCreateDoubleMatrix((baSize)class_count, 1, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        memcpy(output, classes, class_count * sizeof(double));
    }

    free(classes);
    free(best_distances);
    free(best_indices);
    free(votes);
}
