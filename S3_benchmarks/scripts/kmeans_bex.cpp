#include "bex/bex.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

struct KMeansResult {
    std::vector<std::size_t> labels;
    std::vector<double> centers;
    double sse = std::numeric_limits<double>::infinity();
    std::size_t iterations = 0;
};

bool read_positive_integer(
    const bxArray* value,
    const char* name,
    std::size_t* result) {
    if (!bxIsRealDouble(value) || !bxIsScalar(value)) {
        std::string message = std::string(name) + " must be a real double scalar.";
        bxErrMsgTxt(message.c_str());
        return false;
    }

    const double number = bxGetScalar(value);
    if (!std::isfinite(number) || number < 1.0 || std::floor(number) != number ||
        number > static_cast<double>(std::numeric_limits<std::size_t>::max())) {
        std::string message = std::string(name) + " must be a positive integer.";
        bxErrMsgTxt(message.c_str());
        return false;
    }

    *result = static_cast<std::size_t>(number);
    return true;
}

bool read_seed(const bxArray* value, std::uint64_t* result) {
    if (!bxIsRealDouble(value) || !bxIsScalar(value)) {
        bxErrMsgTxt("seed must be a real double scalar.");
        return false;
    }

    const double number = bxGetScalar(value);
    if (!std::isfinite(number) || number < 0.0 || std::floor(number) != number ||
        number > 9007199254740991.0) {
        bxErrMsgTxt("seed must be an integer in [0, 2^53 - 1].");
        return false;
    }

    *result = static_cast<std::uint64_t>(number);
    return true;
}

double squared_distance(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t row,
    const std::vector<double>& centers,
    std::size_t cluster) {
    double distance = 0.0;
    const std::size_t k = centers.size() / dimensions;
    for (std::size_t column = 0; column < dimensions; ++column) {
        const double difference =
            data[column * n + row] - centers[column * k + cluster];
        distance += difference * difference;
    }
    return distance;
}

void copy_row_to_center(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t row,
    std::vector<double>* centers,
    std::size_t cluster,
    std::size_t k) {
    for (std::size_t column = 0; column < dimensions; ++column) {
        (*centers)[column * k + cluster] = data[column * n + row];
    }
}

std::vector<double> initialize_kmeans_plus_plus(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t k,
    std::mt19937_64* generator) {
    std::vector<double> centers(k * dimensions, 0.0);
    std::vector<double> minimum_distances(
        n, std::numeric_limits<double>::infinity());
    std::vector<bool> selected(n, false);

    std::uniform_int_distribution<std::size_t> first_center(0, n - 1);
    std::size_t selected_row = first_center(*generator);

    for (std::size_t cluster = 0; cluster < k; ++cluster) {
        selected[selected_row] = true;
        copy_row_to_center(
            data, n, dimensions, selected_row, &centers, cluster, k);

        double total_weight = 0.0;
        for (std::size_t row = 0; row < n; ++row) {
            const double distance = squared_distance(
                data, n, dimensions, row, centers, cluster);
            minimum_distances[row] =
                std::min(minimum_distances[row], distance);
            if (!selected[row]) {
                total_weight += minimum_distances[row];
            }
        }

        if (cluster + 1 == k) {
            break;
        }

        if (total_weight <= 0.0 || !std::isfinite(total_weight)) {
            selected_row = 0;
            while (selected_row < n && selected[selected_row]) {
                ++selected_row;
            }
            continue;
        }

        std::uniform_real_distribution<double> weighted_pick(0.0, total_weight);
        const double target = weighted_pick(*generator);
        double cumulative = 0.0;
        selected_row = n - 1;
        for (std::size_t row = 0; row < n; ++row) {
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

    return centers;
}

double assign_points(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t k,
    const std::vector<double>& centers,
    std::vector<std::size_t>* labels,
    std::vector<double>* point_distances,
    std::size_t* changed_count) {
    double sse = 0.0;
    *changed_count = 0;

    for (std::size_t row = 0; row < n; ++row) {
        std::size_t best_cluster = 0;
        double best_distance = squared_distance(
            data, n, dimensions, row, centers, 0);

        for (std::size_t cluster = 1; cluster < k; ++cluster) {
            const double distance = squared_distance(
                data, n, dimensions, row, centers, cluster);
            if (distance < best_distance) {
                best_distance = distance;
                best_cluster = cluster;
            }
        }

        if ((*labels)[row] != best_cluster) {
            ++(*changed_count);
            (*labels)[row] = best_cluster;
        }
        (*point_distances)[row] = best_distance;
        sse += best_distance;
    }

    return sse;
}

double update_centers(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t k,
    const std::vector<std::size_t>& labels,
    const std::vector<double>& point_distances,
    std::vector<double>* centers) {
    std::vector<double> sums(k * dimensions, 0.0);
    std::vector<std::size_t> counts(k, 0);

    for (std::size_t row = 0; row < n; ++row) {
        const std::size_t cluster = labels[row];
        ++counts[cluster];
        for (std::size_t column = 0; column < dimensions; ++column) {
            sums[column * k + cluster] += data[column * n + row];
        }
    }

    std::vector<bool> reseeded_rows(n, false);
    double maximum_shift = 0.0;
    for (std::size_t cluster = 0; cluster < k; ++cluster) {
        if (counts[cluster] == 0) {
            std::size_t farthest_row = 0;
            double farthest_distance = -1.0;
            for (std::size_t row = 0; row < n; ++row) {
                if (!reseeded_rows[row] &&
                    point_distances[row] > farthest_distance) {
                    farthest_distance = point_distances[row];
                    farthest_row = row;
                }
            }
            reseeded_rows[farthest_row] = true;
            for (std::size_t column = 0; column < dimensions; ++column) {
                const std::size_t index = column * k + cluster;
                const double new_value = data[column * n + farthest_row];
                const double difference = new_value - (*centers)[index];
                maximum_shift = std::max(
                    maximum_shift, difference * difference);
                (*centers)[index] = new_value;
            }
            continue;
        }

        for (std::size_t column = 0; column < dimensions; ++column) {
            const std::size_t index = column * k + cluster;
            const double new_value =
                sums[index] / static_cast<double>(counts[cluster]);
            const double difference = new_value - (*centers)[index];
            maximum_shift = std::max(maximum_shift, difference * difference);
            (*centers)[index] = new_value;
        }
    }

    return maximum_shift;
}

KMeansResult run_from_centers(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t k,
    std::size_t max_iterations,
    std::vector<double> initial_centers) {
    KMeansResult result;
    result.labels.assign(n, std::numeric_limits<std::size_t>::max());
    result.centers = std::move(initial_centers);

    std::vector<double> point_distances(n, 0.0);

    for (std::size_t iteration = 0; iteration < max_iterations; ++iteration) {
        std::size_t changed_count = 0;
        assign_points(
            data,
            n,
            dimensions,
            k,
            result.centers,
            &result.labels,
            &point_distances,
            &changed_count);

        update_centers(
            data,
            n,
            dimensions,
            k,
            result.labels,
            point_distances,
            &result.centers);

        result.iterations = iteration + 1;
        if (changed_count == 0) {
            break;
        }
    }

    std::size_t ignored_changed_count = 0;
    result.sse = assign_points(
        data,
        n,
        dimensions,
        k,
        result.centers,
        &result.labels,
        &point_distances,
        &ignored_changed_count);
    return result;
}

KMeansResult run_once(
    const double* data,
    std::size_t n,
    std::size_t dimensions,
    std::size_t k,
    std::size_t max_iterations,
    std::uint64_t seed) {
    std::mt19937_64 generator(seed);
    std::vector<double> centers = initialize_kmeans_plus_plus(
        data, n, dimensions, k, &generator);
    return run_from_centers(
        data,
        n,
        dimensions,
        k,
        max_iterations,
        std::move(centers));
}

}  // namespace

extern "C" BEX_EXPORT void bexFunction(
    int nlhs,
    bxArray* plhs[],
    int nrhs,
    const bxArray* prhs[]) {
    try {
        if (nlhs < 1 || nlhs > 4) {
            bxErrMsgTxt("kmeans_bex returns 1 to 4 outputs.");
            return;
        }
        if (nrhs < 2 || nrhs > 6) {
            bxErrMsgTxt(
                "Usage: [idx, centers, sse, iterations] = "
                "kmeans_bex(X, k, maxIter, replicates, seed, "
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

        const baSize n_ba = bxGetM(prhs[0]);
        const baSize dimensions_ba = bxGetN(prhs[0]);
        if (n_ba <= 0 || dimensions_ba <= 0) {
            bxErrMsgTxt("X must have at least one row and one column.");
            return;
        }

        const std::size_t n = static_cast<std::size_t>(n_ba);
        const std::size_t dimensions =
            static_cast<std::size_t>(dimensions_ba);

        std::size_t k = 0;
        if (!read_positive_integer(prhs[1], "k", &k)) {
            return;
        }
        if (k > n) {
            bxErrMsgTxt("k must not exceed the number of rows in X.");
            return;
        }

        std::size_t max_iterations = 300;
        std::size_t replicates = 10;
        std::uint64_t seed = 5489;
        if (nrhs >= 3 &&
            !read_positive_integer(
                prhs[2], "maxIter", &max_iterations)) {
            return;
        }
        if (nrhs >= 4 &&
            !read_positive_integer(
                prhs[3], "replicates", &replicates)) {
            return;
        }
        if (nrhs >= 5 && !read_seed(prhs[4], &seed)) {
            return;
        }

        const bool has_initial_centers = nrhs == 6;
        if (has_initial_centers) {
            if (replicates != 1) {
                bxErrMsgTxt(
                    "replicates must be 1 when initialCenters is provided.");
                return;
            }
            if (!bxIsRealDouble(prhs[5]) ||
                bxGetNumberOfDimensions(prhs[5]) != 2 ||
                bxGetM(prhs[5]) != static_cast<baSize>(k) ||
                bxGetN(prhs[5]) != dimensions_ba) {
                bxErrMsgTxt(
                    "initialCenters must be a k-by-size(X,2) "
                    "real double matrix.");
                return;
            }
        }

        const double* data = bxGetDoublesRO(prhs[0]);
        if (data == nullptr) {
            bxErrMsgTxt("Unable to read X as a real double matrix.");
            return;
        }

        const baSize element_count_ba = bxGetNumberOfElements(prhs[0]);
        const std::size_t element_count =
            static_cast<std::size_t>(element_count_ba);
        for (std::size_t index = 0; index < element_count; ++index) {
            if (!std::isfinite(data[index])) {
                bxErrMsgTxt("X must contain only finite values.");
                return;
            }
        }

        KMeansResult best;
        if (has_initial_centers) {
            const double* initial_data = bxGetDoublesRO(prhs[5]);
            const std::size_t initial_count = k * dimensions;
            for (std::size_t index = 0; index < initial_count; ++index) {
                if (!std::isfinite(initial_data[index])) {
                    bxErrMsgTxt(
                        "initialCenters must contain only finite values.");
                    return;
                }
            }
            std::vector<double> initial_centers(
                initial_data, initial_data + initial_count);
            best = run_from_centers(
                data,
                n,
                dimensions,
                k,
                max_iterations,
                std::move(initial_centers));
        } else {
            for (
                std::size_t replicate = 0;
                replicate < replicates;
                ++replicate) {
                const std::uint64_t replicate_seed =
                    seed + 0x9e3779b97f4a7c15ULL * replicate;
                KMeansResult candidate = run_once(
                    data,
                    n,
                    dimensions,
                    k,
                    max_iterations,
                    replicate_seed);
                if (replicate == 0 || candidate.sse < best.sse) {
                    best = std::move(candidate);
                }
            }
        }

        plhs[0] = bxCreateDoubleMatrix(n_ba, 1, bxREAL);
        double* output_labels = bxGetDoublesRW(plhs[0]);
        for (std::size_t row = 0; row < n; ++row) {
            output_labels[row] = static_cast<double>(best.labels[row] + 1);
        }

        if (nlhs >= 2) {
            plhs[1] = bxCreateDoubleMatrix(
                static_cast<baSize>(k), dimensions_ba, bxREAL);
            double* output_centers = bxGetDoublesRW(plhs[1]);
            std::copy(
                best.centers.begin(),
                best.centers.end(),
                output_centers);
        }
        if (nlhs >= 3) {
            plhs[2] = bxCreateDoubleScalar(best.sse);
        }
        if (nlhs >= 4) {
            plhs[3] = bxCreateDoubleScalar(
                static_cast<double>(best.iterations));
        }
    } catch (const std::exception& error) {
        bxErrMsgTxt(error.what());
    } catch (...) {
        bxErrMsgTxt("Unknown C++ error in kmeans_bex.");
    }
}
