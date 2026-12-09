#include "../common/bex_utils.h"

static void insert_neighbor(
    size_t* indices,
    double* distances,
    size_t k,
    size_t candidate_index,
    double candidate_distance) {
    size_t position = k;
    size_t current;

    for (current = 0; current < k; ++current) {
        if (candidate_distance < distances[current] ||
            (candidate_distance == distances[current] &&
             candidate_index < indices[current])) {
            position = current;
            break;
        }
    }
    if (position == k) {
        return;
    }
    for (current = k - 1; current > position; --current) {
        distances[current] = distances[current - 1];
        indices[current] = indices[current - 1];
    }
    distances[position] = candidate_distance;
    indices[position] = candidate_index;
}

BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    const double* data;
    size_t n;
    size_t dimensions;
    size_t k;
    size_t* neighbor_indices = NULL;
    double* neighbor_distances = NULL;
    double* adjacency = NULL;
    double* geodesic = NULL;
    unsigned char* visited = NULL;
    size_t row;

    if (nlhs < 1 || nlhs > 3) {
        bxErrMsgTxt("isomap_graph_bex_c returns 1 to 3 outputs.");
        return;
    }
    if (nrhs != 2) {
        bxErrMsgTxt(
            "Usage: [geodesic, neighbors, adjacency] = "
            "isomap_graph_bex_c(X, k)");
        return;
    }
    if (!bu_get_matrix(prhs[0], "X", &data, &n, &dimensions) ||
        !bu_read_positive_size(prhs[1], "k", &k)) {
        return;
    }
    if (n < 2 || k >= n) {
        bxErrMsgTxt("k must satisfy 1 <= k < size(X,1).");
        return;
    }
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double) ||
        k > SIZE_MAX / n) {
        bxErrMsgTxt("The ISOMAP graph workspace is too large.");
        return;
    }

    neighbor_indices = (size_t*)malloc(n * k * sizeof(size_t));
    neighbor_distances = (double*)malloc(n * k * sizeof(double));
    adjacency = (double*)malloc(n * n * sizeof(double));
    geodesic = (double*)malloc(n * n * sizeof(double));
    visited = (unsigned char*)malloc(n * sizeof(unsigned char));
    if (neighbor_indices == NULL || neighbor_distances == NULL ||
        adjacency == NULL || geodesic == NULL || visited == NULL) {
        free(neighbor_indices);
        free(neighbor_distances);
        free(adjacency);
        free(geodesic);
        free(visited);
        bxErrMsgTxt("Memory allocation failed in isomap_graph_bex_c.");
        return;
    }

    for (row = 0; row < n; ++row) {
        size_t slot;
        size_t other;

        for (slot = 0; slot < k; ++slot) {
            neighbor_indices[row * k + slot] = SIZE_MAX;
            neighbor_distances[row * k + slot] = DBL_MAX;
        }
        for (other = 0; other < n; ++other) {
            if (other != row) {
                insert_neighbor(
                    neighbor_indices + row * k,
                    neighbor_distances + row * k,
                    k,
                    other,
                    sqrt(bu_squared_distance_rows(
                        data,
                        n,
                        dimensions,
                        row,
                        other)));
            }
        }
    }

    for (row = 0; row < n; ++row) {
        size_t column;
        for (column = 0; column < n; ++column) {
            adjacency[row * n + column] =
                row == column ? 0.0 : INFINITY;
        }
    }
    for (row = 0; row < n; ++row) {
        size_t slot;
        for (slot = 0; slot < k; ++slot) {
            size_t other = neighbor_indices[row * k + slot];
            double distance = neighbor_distances[row * k + slot];
            if (distance < adjacency[row * n + other]) {
                adjacency[row * n + other] = distance;
                adjacency[other * n + row] = distance;
            }
        }
    }

    for (row = 0; row < n; ++row) {
        size_t index;
        double* source_distances = geodesic + row * n;

        for (index = 0; index < n; ++index) {
            source_distances[index] = INFINITY;
            visited[index] = 0;
        }
        source_distances[row] = 0.0;

        for (index = 0; index < n; ++index) {
            size_t candidate;
            size_t current = SIZE_MAX;
            double smallest = INFINITY;

            for (candidate = 0; candidate < n; ++candidate) {
                if (!visited[candidate] &&
                    source_distances[candidate] < smallest) {
                    smallest = source_distances[candidate];
                    current = candidate;
                }
            }
            if (current == SIZE_MAX) {
                break;
            }
            visited[current] = 1;

            for (candidate = 0; candidate < n; ++candidate) {
                double edge = adjacency[current * n + candidate];
                double proposed;
                if (visited[candidate] || !isfinite(edge)) {
                    continue;
                }
                proposed = smallest + edge;
                if (proposed < source_distances[candidate]) {
                    source_distances[candidate] = proposed;
                }
            }
        }
    }

    plhs[0] = bxCreateDoubleMatrix((baSize)n, (baSize)n, bxREAL);
    {
        double* output = bxGetDoublesRW(plhs[0]);
        size_t column;
        for (column = 0; column < n; ++column) {
            for (row = 0; row < n; ++row) {
                output[column * n + row] =
                    geodesic[row * n + column];
            }
        }
    }
    if (nlhs >= 2) {
        double* output;
        size_t slot;
        plhs[1] = bxCreateDoubleMatrix((baSize)n, (baSize)k, bxREAL);
        output = bxGetDoublesRW(plhs[1]);
        for (slot = 0; slot < k; ++slot) {
            for (row = 0; row < n; ++row) {
                output[slot * n + row] =
                    (double)(neighbor_indices[row * k + slot] + 1);
            }
        }
    }
    if (nlhs >= 3) {
        double* output;
        size_t column;
        plhs[2] = bxCreateDoubleMatrix((baSize)n, (baSize)n, bxREAL);
        output = bxGetDoublesRW(plhs[2]);
        for (column = 0; column < n; ++column) {
            for (row = 0; row < n; ++row) {
                output[column * n + row] =
                    adjacency[row * n + column];
            }
        }
    }

    free(neighbor_indices);
    free(neighbor_distances);
    free(adjacency);
    free(geodesic);
    free(visited);
}
