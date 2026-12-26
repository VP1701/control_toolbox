// test case fro kronecker product

#include <iostream>
#include <vector>

#include "matrix.h"

// Builds a matrix from values listed row by row
matrix make_matrix(int rows, int columns, const std::vector<double>& values) {
    matrix M(rows, columns);
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < columns; ++j) {
            M(i, j) = values.at(i * columns + j);
        }
    }
    return M;
}

bool test_is_same() {
    Matrix ops;
    const matrix A = make_matrix(1, 2, {1, 2});
    const matrix different_value = make_matrix(1, 2, {1, 3});
    const matrix different_size = make_matrix(2, 1, {1, 2});

    return ops.is_same(A, A)
        && !ops.is_same(A, different_value)
        && !ops.is_same(different_value, A)
        && !ops.is_same(A, different_size);
}

bool test_kronecker_scalars() {
    Matrix ops;
    const matrix A = make_matrix(1, 1, {2});
    const matrix B = make_matrix(1, 1, {3});
    const matrix expected = make_matrix(1, 1, {6});

    return ops.is_same(ops.kronecker(A, B), expected);
}

bool test_kronecker_row_and_column() {
    Matrix ops;
    const matrix A = make_matrix(1, 2, {1, 2});
    const matrix B = make_matrix(2, 1, {3, 4});
    const matrix expected = make_matrix(2, 2, {
        3, 6,
        4, 8,
    });

    return ops.is_same(ops.kronecker(A, B), expected);
}

bool test_kronecker_argument_order() {
    Matrix ops;
    const matrix A = make_matrix(1, 2, {1, 2});
    const matrix B = make_matrix(1, 2, {1, 0});
    const matrix expected_AB = make_matrix(1, 4, {1, 0, 2, 0});
    const matrix expected_BA = make_matrix(1, 4, {1, 2, 0, 0});

    return ops.is_same(ops.kronecker(A, B), expected_AB)
        && ops.is_same(ops.kronecker(B, A), expected_BA);
}

bool test_kronecker_identity() {
    Matrix ops;
    const matrix I = make_matrix(2, 2, {
        1, 0,
        0, 1,
    });
    const matrix B = make_matrix(2, 2, {
        1, 2,
        3, 4,
    });
    const matrix expected = make_matrix(4, 4, {
        1, 2, 0, 0,
        3, 4, 0, 0,
        0, 0, 1, 2,
        0, 0, 3, 4,
    });

    return ops.is_same(ops.kronecker(I, B), expected);
}

bool test_kronecker_general() {
    Matrix ops;
    const matrix A = make_matrix(2, 2, {
        1, 2,
        3, 4,
    });
    const matrix B = make_matrix(2, 3, {
        0, 5, 1,
        6, 7, 2,
    });
    const matrix expected = make_matrix(4, 6, {
         0,  5, 1,  0, 10, 2,
         6,  7, 2, 12, 14, 4,
         0, 15, 3,  0, 20, 4,
        18, 21, 6, 24, 28, 8,
    });

    return ops.is_same(ops.kronecker(A, B), expected);
}

struct Test {
    const char* name;
    bool (*run)();
};

int main() {
    const std::vector<Test> tests = {
        {"is_same", test_is_same},
        {"kronecker scalars", test_kronecker_scalars},
        {"kronecker row and column", test_kronecker_row_and_column},
        {"kronecker argument order", test_kronecker_argument_order},
        {"kronecker identity", test_kronecker_identity},
        {"kronecker general", test_kronecker_general},
    };

    bool all_passed = true;
    for (const Test& test : tests) {
        const bool passed = test.run();
        std::cout << (passed ? "PASS: " : "FAIL: ") << test.name << '\n';
        all_passed = all_passed && passed;
    }

    std::cout << (all_passed ? "All tests passed\n" : "Some tests failed\n");
    return all_passed ? 0 : 1;
}