#ifndef BALTAMATICA_BEX_UTILS_H
#define BALTAMATICA_BEX_UTILS_H

#include "bex/bex.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int bu_read_finite_scalar(
    const bxArray* value,
    const char* name,
    double* result) {
    char message[160];
    double number;

    if (!bxIsRealDouble(value) || !bxIsScalar(value)) {
        snprintf(message, sizeof(message), "%s must be a real double scalar.", name);
        bxErrMsgTxt(message);
        return 0;
    }
    number = bxGetScalar(value);
    if (!isfinite(number)) {
        snprintf(message, sizeof(message), "%s must be finite.", name);
        bxErrMsgTxt(message);
        return 0;
    }
    *result = number;
    return 1;
}

static int bu_read_positive_size(
    const bxArray* value,
    const char* name,
    size_t* result) {
    char message[160];
    double number;

    if (!bu_read_finite_scalar(value, name, &number)) {
        return 0;
    }
    if (number < 1.0 || floor(number) != number ||
        number > (double)SIZE_MAX) {
        snprintf(message, sizeof(message), "%s must be a positive integer.", name);
        bxErrMsgTxt(message);
        return 0;
    }
    *result = (size_t)number;
    return 1;
}

static int bu_read_nonnegative_size(
    const bxArray* value,
    const char* name,
    size_t* result) {
    char message[160];
    double number;

    if (!bu_read_finite_scalar(value, name, &number)) {
        return 0;
    }
    if (number < 0.0 || floor(number) != number ||
        number > (double)SIZE_MAX) {
        snprintf(
            message,
            sizeof(message),
            "%s must be a nonnegative integer.",
            name);
        bxErrMsgTxt(message);
        return 0;
    }
    *result = (size_t)number;
    return 1;
}

static int bu_read_seed(
    const bxArray* value,
    const char* name,
    uint64_t* result) {
    char message[160];
    double number;

    if (!bu_read_finite_scalar(value, name, &number)) {
        return 0;
    }
    if (number < 0.0 || floor(number) != number ||
        number > 9007199254740991.0) {
        snprintf(
            message,
            sizeof(message),
            "%s must be an integer in [0, 2^53 - 1].",
            name);
        bxErrMsgTxt(message);
        return 0;
    }
    *result = (uint64_t)number;
    return 1;
}

static int bu_get_matrix(
    const bxArray* value,
    const char* name,
    const double** data,
    size_t* rows,
    size_t* columns) {
    char message[192];
    baSize rows_ba;
    baSize columns_ba;
    size_t count;
    size_t index;

    if (!bxIsRealDouble(value) || bxIsEmpty(value) ||
        bxGetNumberOfDimensions(value) != 2) {
        snprintf(
            message,
            sizeof(message),
            "%s must be a nonempty real double matrix.",
            name);
        bxErrMsgTxt(message);
        return 0;
    }

    rows_ba = bxGetM(value);
    columns_ba = bxGetN(value);
    if (rows_ba <= 0 || columns_ba <= 0) {
        snprintf(message, sizeof(message), "%s must be nonempty.", name);
        bxErrMsgTxt(message);
        return 0;
    }
    *rows = (size_t)rows_ba;
    *columns = (size_t)columns_ba;
    if (*columns > SIZE_MAX / *rows) {
        snprintf(message, sizeof(message), "%s is too large.", name);
        bxErrMsgTxt(message);
        return 0;
    }

    *data = bxGetDoublesRO(value);
    if (*data == NULL) {
        snprintf(message, sizeof(message), "Unable to read %s.", name);
        bxErrMsgTxt(message);
        return 0;
    }

    count = *rows * *columns;
    for (index = 0; index < count; ++index) {
        if (!isfinite((*data)[index])) {
            snprintf(
                message,
                sizeof(message),
                "%s must contain only finite values.",
                name);
            bxErrMsgTxt(message);
            return 0;
        }
    }
    return 1;
}

static int bu_get_vector(
    const bxArray* value,
    const char* name,
    const double** data,
    size_t* length) {
    size_t rows;
    size_t columns;

    if (!bu_get_matrix(value, name, data, &rows, &columns)) {
        return 0;
    }
    if (rows != 1 && columns != 1) {
        char message[160];
        snprintf(message, sizeof(message), "%s must be a vector.", name);
        bxErrMsgTxt(message);
        return 0;
    }
    *length = rows * columns;
    return 1;
}

static uint64_t bu_splitmix64_next(uint64_t* state) {
    uint64_t value;

    *state += UINT64_C(0x9e3779b97f4a7c15);
    value = *state;
    value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
    return value ^ (value >> 31);
}

static double bu_uniform(uint64_t* state) {
    return (double)(bu_splitmix64_next(state) >> 11) *
        (1.0 / 9007199254740992.0);
}

static size_t bu_random_index(uint64_t* state, size_t upper_bound) {
    return (size_t)(bu_splitmix64_next(state) % upper_bound);
}

static void bu_shuffle_size_t(size_t* values, size_t n, uint64_t* state) {
    size_t i;

    if (n < 2) {
        return;
    }
    for (i = n - 1; i > 0; --i) {
        size_t j = bu_random_index(state, i + 1);
        size_t temporary = values[i];
        values[i] = values[j];
        values[j] = temporary;
    }
}

static double bu_squared_distance_rows(
    const double* data,
    size_t rows,
    size_t columns,
    size_t first,
    size_t second) {
    size_t column;
    double distance = 0.0;

    for (column = 0; column < columns; ++column) {
        double difference =
            data[column * rows + first] - data[column * rows + second];
        distance += difference * difference;
    }
    return distance;
}

static double bu_squared_distance_row_center(
    const double* data,
    size_t rows,
    size_t columns,
    size_t row,
    const double* centers,
    size_t center_count,
    size_t center) {
    size_t column;
    double distance = 0.0;

    for (column = 0; column < columns; ++column) {
        double difference =
            data[column * rows + row] -
            centers[column * center_count + center];
        distance += difference * difference;
    }
    return distance;
}

static void bu_copy_row_to_center(
    const double* data,
    size_t rows,
    size_t columns,
    size_t row,
    double* centers,
    size_t center_count,
    size_t center) {
    size_t column;

    for (column = 0; column < columns; ++column) {
        centers[column * center_count + center] =
            data[column * rows + row];
    }
}

static double bu_soft_threshold(double value, double threshold) {
    if (value > threshold) {
        return value - threshold;
    }
    if (value < -threshold) {
        return value + threshold;
    }
    return 0.0;
}

#endif
