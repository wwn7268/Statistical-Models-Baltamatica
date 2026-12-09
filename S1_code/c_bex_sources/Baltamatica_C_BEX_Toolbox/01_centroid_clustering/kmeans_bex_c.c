#include "bex/bex.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    size_t* labels;
    double* centers;
    double sse;
    size_t iterations;
} KMeansResult;

static void initialize_result(KMeansResult* result) {
    result->labels = NULL;
    result->centers = NULL;
    result->sse = DBL_MAX;
    result->iterations = 0;
}

static void destroy_result(KMeansResult* result) {
    free(result->labels);
    free(result->centers);
    initialize_result(result);
}

static int read_positive_integer(
    const bxArray* value,
    const char* name,
    size_t* result) {
    double number;
    char message[128];

    if (!bxIsRealDouble(value) || !bxIsScalar(value)) {
        snprintf(
            message,
            sizeof(message),
            "%s must be a real double scalar.",
            name);
        bxErrMsgTxt(message);
        return 0;
    }

    number = bxGetScalar(value);
    if (!isfinite(number) || number < 1.0 || floor(number) != number ||
        number > (double)SIZE_MAX) {
        snprintf(
            message,
            sizeof(message),
            "%s must be a positive integer.",
            name);
        bxErrMsgTxt(message);
        return 0;
    }

    *result = (size_t)number;
    return 1;
}

static int read_seed(const bxArray* value, uint64_t* result) {
    double number;

    if (!bxIsRealDouble(value) || !bxIsScalar(value)) {
        bxErrMsgTxt("seed must be a real double scalar.");
        return 0;
    }

    number = bxGetScalar(value);
    if (!isfinite(number) || number < 0.0 || floor(number) != number ||
        number > 9007199254740991.0) {
        bxErrMsgTxt("seed must be an integer in [0, 2^53 - 1].");
        return 0;
    }

    *result = (uint64_t)number;
    return 1;
}

static uint64_t splitmix64_next(uint64_t* state) {
    uint64_t value;

    *state += UINT64_C(0x9e3779b97f4a7c15);
    value = *state;
    value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
    return value ^ (value >> 31);
}

static double uniform_unit(uint64_t* state) {
    return (double)(splitmix64_next(state) >> 11) *
        (1.0 / 9007199254740992.0);
}

static double squared_distance(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t row,
    const double* centers,
    size_t k,
    size_t cluster) {
    size_t column;
    double distance = 0.0;

    for (column = 0; column < dimensions; ++column) {
        double difference =
            data[column * n + row] - centers[column * k + cluster];
        distance += difference * difference;
    }
    return distance;
}

static void copy_row_to_center(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t row,
    double* centers,
    size_t cluster,
    size_t k) {
    size_t column;

    for (column = 0; column < dimensions; ++column) {
        centers[column * k + cluster] = data[column * n + row];
    }
}

static double* initialize_kmeans_plus_plus(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    uint64_t seed) {
    double* centers = NULL;
    double* minimum_distances = NULL;
    unsigned char* selected = NULL;
    size_t row;
    size_t cluster;
    size_t selected_row;

    centers = (double*)calloc(k * dimensions, sizeof(double));
    minimum_distances = (double*)malloc(n * sizeof(double));
    selected = (unsigned char*)calloc(n, sizeof(unsigned char));
    if (centers == NULL || minimum_distances == NULL || selected == NULL) {
        free(centers);
        free(minimum_distances);
        free(selected);
        return NULL;
    }

    for (row = 0; row < n; ++row) {
        minimum_distances[row] = DBL_MAX;
    }
    selected_row = (size_t)(splitmix64_next(&seed) % n);

    for (cluster = 0; cluster < k; ++cluster) {
        double total_weight = 0.0;

        selected[selected_row] = 1;
        copy_row_to_center(
            data,
            n,
            dimensions,
            selected_row,
            centers,
            cluster,
            k);

        for (row = 0; row < n; ++row) {
            double distance = squared_distance(
                data,
                n,
                dimensions,
                row,
                centers,
                k,
                cluster);
            if (distance < minimum_distances[row]) {
                minimum_distances[row] = distance;
            }
            if (!selected[row]) {
                total_weight += minimum_distances[row];
            }
        }

        if (cluster + 1 == k) {
            break;
        }

        if (total_weight <= 0.0 || !isfinite(total_weight)) {
            selected_row = 0;
            while (selected_row < n && selected[selected_row]) {
                ++selected_row;
            }
        } else {
            double target = uniform_unit(&seed) * total_weight;
            double cumulative = 0.0;

            selected_row = n - 1;
            for (row = 0; row < n; ++row) {
                if (selected[row]) {
                    continue;
                }
                cumulative += minimum_distances[row];
                if (cumulative >= target) {
                    selected_row = row;
                    break;
                }
            }
        }
    }

    free(minimum_distances);
    free(selected);
    return centers;
}

static double assign_points(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    const double* centers,
    size_t* labels,
    double* point_distances,
    size_t* changed_count) {
    size_t row;
    double sse = 0.0;

    *changed_count = 0;
    for (row = 0; row < n; ++row) {
        size_t cluster;
        size_t best_cluster = 0;
        double best_distance = squared_distance(
            data,
            n,
            dimensions,
            row,
            centers,
            k,
            0);

        for (cluster = 1; cluster < k; ++cluster) {
            double distance = squared_distance(
                data,
                n,
                dimensions,
                row,
                centers,
                k,
                cluster);
            if (distance < best_distance) {
                best_distance = distance;
                best_cluster = cluster;
            }
        }

        if (labels[row] != best_cluster) {
            ++(*changed_count);
            labels[row] = best_cluster;
        }
        point_distances[row] = best_distance;
        sse += best_distance;
    }

    return sse;
}

static int update_centers(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    const size_t* labels,
    const double* point_distances,
    double* centers) {
    double* sums = NULL;
    size_t* counts = NULL;
    unsigned char* reseeded_rows = NULL;
    size_t row;
    size_t cluster;

    sums = (double*)calloc(k * dimensions, sizeof(double));
    counts = (size_t*)calloc(k, sizeof(size_t));
    reseeded_rows = (unsigned char*)calloc(n, sizeof(unsigned char));
    if (sums == NULL || counts == NULL || reseeded_rows == NULL) {
        free(sums);
        free(counts);
        free(reseeded_rows);
        return 0;
    }

    for (row = 0; row < n; ++row) {
        size_t column;
        cluster = labels[row];
        ++counts[cluster];
        for (column = 0; column < dimensions; ++column) {
            sums[column * k + cluster] += data[column * n + row];
        }
    }

    for (cluster = 0; cluster < k; ++cluster) {
        size_t column;

        if (counts[cluster] == 0) {
            size_t farthest_row = 0;
            double farthest_distance = -1.0;

            for (row = 0; row < n; ++row) {
                if (!reseeded_rows[row] &&
                    point_distances[row] > farthest_distance) {
                    farthest_distance = point_distances[row];
                    farthest_row = row;
                }
            }
            reseeded_rows[farthest_row] = 1;
            copy_row_to_center(
                data,
                n,
                dimensions,
                farthest_row,
                centers,
                cluster,
                k);
            continue;
        }

        for (column = 0; column < dimensions; ++column) {
            size_t index = column * k + cluster;
            centers[index] = sums[index] / (double)counts[cluster];
        }
    }

    free(sums);
    free(counts);
    free(reseeded_rows);
    return 1;
}

static int run_from_centers(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    size_t max_iterations,
    const double* initial_centers,
    KMeansResult* result) {
    double* point_distances = NULL;
    size_t row;
    size_t iteration;

    initialize_result(result);
    result->labels = (size_t*)malloc(n * sizeof(size_t));
    result->centers = (double*)malloc(k * dimensions * sizeof(double));
    point_distances = (double*)malloc(n * sizeof(double));
    if (result->labels == NULL || result->centers == NULL ||
        point_distances == NULL) {
        free(point_distances);
        destroy_result(result);
        return 0;
    }

    for (row = 0; row < n; ++row) {
        result->labels[row] = SIZE_MAX;
    }
    memcpy(
        result->centers,
        initial_centers,
        k * dimensions * sizeof(double));

    for (iteration = 0; iteration < max_iterations; ++iteration) {
        size_t changed_count = 0;

        assign_points(
            data,
            n,
            dimensions,
            k,
            result->centers,
            result->labels,
            point_distances,
            &changed_count);
        if (!update_centers(
                data,
                n,
                dimensions,
                k,
                result->labels,
                point_distances,
                result->centers)) {
            free(point_distances);
            destroy_result(result);
            return 0;
        }

        result->iterations = iteration + 1;
        if (changed_count == 0) {
            break;
        }
    }

    {
        size_t ignored_changed_count = 0;
        result->sse = assign_points(
            data,
            n,
            dimensions,
            k,
            result->centers,
            result->labels,
            point_distances,
            &ignored_changed_count);
    }

    free(point_distances);
    return 1;
}

static int run_once(
    const double* data,
    size_t n,
    size_t dimensions,
    size_t k,
    size_t max_iterations,
    uint64_t seed,
    KMeansResult* result) {
    double* initial_centers = initialize_kmeans_plus_plus(
        data,
        n,
        dimensions,
        k,
        seed);
    int status;

    if (initial_centers == NULL) {
        return 0;
    }
    status = run_from_centers(
        data,
        n,
        dimensions,
        k,
        max_iterations,
        initial_centers,
        result);
    free(initial_centers);
    return status;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    baSize n_ba;
    baSize dimensions_ba;
    size_t n;
    size_t dimensions;
    size_t element_count;
    size_t k = 0;
    size_t max_iterations = 300;
    size_t replicates = 10;
    uint64_t seed = 5489;
    int has_initial_centers;
    size_t index;
    KMeansResult best;

    initialize_result(&best);

    if (nlhs < 1 || nlhs > 4) {
        bxErrMsgTxt("kmeans_bex_c returns 1 to 4 outputs.");
        return;
    }
    if (nrhs < 2 || nrhs > 6) {
        bxErrMsgTxt(
            "Usage: [idx, centers, sse, iterations] = "
            "kmeans_bex_c(X, k, maxIter, replicates, seed, "
            "initialCenters)");
        return;
    }
    if (!bxIsRealDouble(prhs[0]) || bxIsEmpty(prhs[0])) {
        bxErrMsgTxt("X must be a nonempty real double matrix.");
        return;
    }
    if (bxGetNumberOfDimensions(prhs[0]) != 2) {
        bxErrMsgTxt("X must be a two-dimensional matrix.");
        return;
    }

    n_ba = bxGetM(prhs[0]);
    dimensions_ba = bxGetN(prhs[0]);
    if (n_ba <= 0 || dimensions_ba <= 0) {
        bxErrMsgTxt("X must have at least one row and one column.");
        return;
    }
    n = (size_t)n_ba;
    dimensions = (size_t)dimensions_ba;
    if (dimensions > SIZE_MAX / n) {
        bxErrMsgTxt("X is too large for this platform.");
        return;
    }

    if (!read_positive_integer(prhs[1], "k", &k)) {
        return;
    }
    if (k > n) {
        bxErrMsgTxt("k must not exceed the number of rows in X.");
        return;
    }
    if (dimensions > SIZE_MAX / k) {
        bxErrMsgTxt("The center matrix is too large for this platform.");
        return;
    }

    if (nrhs >= 3 &&
        !read_positive_integer(prhs[2], "maxIter", &max_iterations)) {
        return;
    }
    if (nrhs >= 4 &&
        !read_positive_integer(prhs[3], "replicates", &replicates)) {
        return;
    }
    if (nrhs >= 5 && !read_seed(prhs[4], &seed)) {
        return;
    }

    has_initial_centers = nrhs == 6;
    if (has_initial_centers) {
        if (replicates != 1) {
            bxErrMsgTxt(
                "replicates must be 1 when initialCenters is provided.");
            return;
        }
        if (!bxIsRealDouble(prhs[5]) ||
            bxGetNumberOfDimensions(prhs[5]) != 2 ||
            bxGetM(prhs[5]) != (baSize)k ||
            bxGetN(prhs[5]) != dimensions_ba) {
            bxErrMsgTxt(
                "initialCenters must be a k-by-size(X,2) "
                "real double matrix.");
            return;
        }
    }

    data = bxGetDoublesRO(prhs[0]);
    if (data == NULL) {
        bxErrMsgTxt("Unable to read X as a real double matrix.");
        return;
    }

    element_count = n * dimensions;
    for (index = 0; index < element_count; ++index) {
        if (!isfinite(data[index])) {
            bxErrMsgTxt("X must contain only finite values.");
            return;
        }
    }

    if (has_initial_centers) {
        const double* initial_data = bxGetDoublesRO(prhs[5]);
        size_t initial_count = k * dimensions;

        if (initial_data == NULL) {
            bxErrMsgTxt("Unable to read initialCenters.");
            return;
        }
        for (index = 0; index < initial_count; ++index) {
            if (!isfinite(initial_data[index])) {
                bxErrMsgTxt(
                    "initialCenters must contain only finite values.");
                return;
            }
        }
        if (!run_from_centers(
                data,
                n,
                dimensions,
                k,
                max_iterations,
                initial_data,
                &best)) {
            bxErrMsgTxt("Memory allocation failed in kmeans_bex_c.");
            return;
        }
    } else {
        size_t replicate;

        for (replicate = 0; replicate < replicates; ++replicate) {
            uint64_t replicate_seed =
                seed + UINT64_C(0x9e3779b97f4a7c15) * replicate;
            KMeansResult candidate;

            initialize_result(&candidate);
            if (!run_once(
                    data,
                    n,
                    dimensions,
                    k,
                    max_iterations,
                    replicate_seed,
                    &candidate)) {
                destroy_result(&best);
                bxErrMsgTxt("Memory allocation failed in kmeans_bex_c.");
                return;
            }

            if (replicate == 0 || candidate.sse < best.sse) {
                destroy_result(&best);
                best = candidate;
                initialize_result(&candidate);
            }
            destroy_result(&candidate);
        }
    }

    plhs[0] = bxCreateDoubleMatrix(n_ba, 1, bxREAL);
    {
        double* output_labels = bxGetDoublesRW(plhs[0]);
        size_t row;
        for (row = 0; row < n; ++row) {
            output_labels[row] = (double)(best.labels[row] + 1);
        }
    }

    if (nlhs >= 2) {
        double* output_centers;
        plhs[1] = bxCreateDoubleMatrix((baSize)k, dimensions_ba, bxREAL);
        output_centers = bxGetDoublesRW(plhs[1]);
        memcpy(
            output_centers,
            best.centers,
            k * dimensions * sizeof(double));
    }
    if (nlhs >= 3) {
        plhs[2] = bxCreateDoubleScalar(best.sse);
    }
    if (nlhs >= 4) {
        plhs[3] = bxCreateDoubleScalar((double)best.iterations);
    }

    destroy_result(&best);
}
