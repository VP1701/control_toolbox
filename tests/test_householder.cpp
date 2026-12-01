// test_householder.cpp
//
// Verifies matrix::householder() against the reference values produced by
// householder_reference.m. Run householder_reference.m yourself and confirm
// the printed values match what's hardcoded below before trusting this test.

#include <iostream>
#include <cmath>
#include "matrix.h"

const double TOL = 1e-9;

bool close(double a, double b, double tol = TOL) {
    return std::abs(a - b) < tol;
}

void run_test(const char* name, matrix x,
              const std::vector<double>& expected_v,
              double expected_beta, double expected_alpha) {
    std::cout << "\n";
    std::cout << "==================================================\n";
    std::cout << "TEST: " << name << "\n";
    std::cout << "==================================================\n";

    HouseholderResult result = x.householder();

    bool v_ok = true;
    for (int i = 0; i < x.rows; ++i) {
        if (!close(result.v.data[i], expected_v[i])) {
            v_ok = false;
            std::cout << "  MISMATCH at v(" << i << "): got " << result.v.data[i]
                       << ", expected " << expected_v[i] << "\n";
        }
    }

    bool beta_ok = close(result.beta, expected_beta);
    bool alpha_ok = close(result.alpha, expected_alpha);

    std::cout << "  v:     " << (v_ok ? "PASS" : "FAIL") << "\n";
    std::cout << "  beta:  " << (beta_ok ? "PASS" : "FAIL")
               << " (got " << result.beta << ", expected " << expected_beta << ")\n";
    std::cout << "  alpha: " << (alpha_ok ? "PASS" : "FAIL")
               << " (got " << result.alpha << ", expected " << expected_alpha << ")\n";
}

int main() {
    {
        matrix x(2, 1);
        x(0, 0) = 3; x(1, 0) = 4;
        run_test("basic case [3;4]", x, {8.0, 4.0}, 0.025, -5.0);
    }

    {
        matrix x(2, 1);
        x(0, 0) = 1; x(1, 0) = 0;
        run_test("already aligned, positive [1;0]", x, {2.0, 0.0}, 0.5, -1.0);
    }

    {
        matrix x(2, 1);
        x(0, 0) = -2; x(1, 0) = 0;
        run_test("already aligned, negative [-2;0]", x, {-4.0, 0.0}, 0.125, 2.0);
    }

    {
        matrix x(2, 1);
        x(0, 0) = 0; x(1, 0) = 0;
        run_test("zero vector [0;0]", x, {0.0, 0.0}, 0.0, 0.0);
    }

    {
        matrix x(3, 1);
        x(0, 0) = 0; x(1, 0) = 0; x(2, 0) = 0;
        run_test("zero vector, length 3 [0;0;0]", x, {0.0, 0.0, 0.0}, 0.0, 0.0);
    }

    {
        matrix x(3, 1);
        x(0, 0) = 1; x(1, 0) = 2; x(2, 0) = 2;
        run_test("general 3-vector [1;2;2]", x, {4.0, 2.0, 2.0}, 1.0 / 12.0, -3.0);
    }

    {
        matrix x(2, 1);
        x(0, 0) = 0; x(1, 0) = 5;
        run_test("x1 exactly zero, non-zero vector [0;5]", x, {5.0, 5.0}, 0.04, -5.0);
    }

    return 0;
}