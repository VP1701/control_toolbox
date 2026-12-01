// test_active_set.cpp
//
// Checked tests for Active_Set. Every check prints FAIL on failure and the
// program returns 1 if any check failed, so it can be used in CI.
// Reference values: compare_active_set_tests.m (MATLAB quadprog plus a
// reference iteration that mirrors Active_Set::solve()).
//
// Iteration count convention: return_iters() == number of passes through
// the main loop of solve(), including the pass that detects optimality.

#include <cmath>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <stdexcept>

#include "active_set.h"
#include "matrix.h"

namespace {

constexpr double k_tol = 1e-6;

int g_checks = 0;
int g_failures = 0;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

// Builds a rows x cols matrix from values given in row-major order.
matrix make(int rows, int cols, std::initializer_list<double> values) {
    if (static_cast<int>(values.size()) != rows * cols) {
        throw std::invalid_argument("make(): value count does not match size");
    }
    Matrix mops;
    matrix M = mops.zeros(rows, cols);
    int k = 0;
    for (double v : values) {
        M(k / cols, k % cols) = v;
        ++k;
    }
    return M;
}

void check(bool condition, const char* what) {
    ++g_checks;
    if (!condition) {
        ++g_failures;
        std::cout << "  FAIL: " << what << "\n";
    }
}

const char* status_name(Status s) {
    switch (s) {
        case Status::Ok:                    return "Ok";
        case Status::Infeasible:            return "Infeasible";
        case Status::DimensionMismatch:     return "DimensionMismatch";
        case Status::IterationCountReached: return "IterationCountReached";
        default:                            return "other";
    }
}

void print_vector(const char* label, const matrix& x) {
    std::cout << "  " << label << " = [";
    for (int i = 0; i < x.rows; ++i) {
        if (i > 0) {
            std::cout << ", ";
        }
        std::cout << x(i, 0);
    }
    std::cout << "]\n";
}

struct Problem {
    matrix Q;
    matrix c;
    matrix A;
    matrix b;
};

double objective(const Problem& P, const matrix& x) {
    return 0.5 * (x.T() * (P.Q * x)).scalar() + (P.c.T() * x).scalar();
}

bool is_primal_feasible(const Problem& P, const matrix& x) {
    matrix Ax = P.A * x;
    for (int i = 0; i < P.A.rows; ++i) {
        if (Ax(i, 0) - P.b(i, 0) < -k_tol) {
            return false;
        }
    }
    return true;
}

bool matches_expected(const matrix& x, std::initializer_list<double> expected) {
    if (x.rows != static_cast<int>(expected.size()) || x.columns != 1) {
        return false;
    }
    int i = 0;
    for (double e : expected) {
        if (std::abs(x(i, 0) - e) > k_tol) {
            return false;
        }
        ++i;
    }
    return true;
}

// Solves and checks status, primal feasibility, solution and objective.
void solve_and_check(Active_Set& solver, const Problem& P,
                     std::initializer_list<double> x_expected,
                     double obj_expected) {
    const Status s = solver.solve();
    const matrix x = solver.return_solution();

    std::cout << "  status = " << status_name(s)
              << ", iters = " << solver.return_iters() << "\n";
    print_vector("x", x);
    std::cout << "  objective = " << objective(P, x) << "\n";

    check(s == Status::Ok, "solve() returns Ok");
    check(is_primal_feasible(P, x), "solution satisfies A x >= b");
    check(matches_expected(x, x_expected), "solution matches expected x");
    check(std::abs(objective(P, x) - obj_expected) < k_tol,
          "objective matches expected value");
}

void run(const char* name, void (*test)()) {
    std::cout << "\n=== " << name << " ===\n";
    const int failures_before = g_failures;
    try {
        test();
    } catch (const std::exception& e) {
        check(false, e.what());
    }
    std::cout << ((g_failures == failures_before) ? "  PASS\n" : "  FAILED\n");
}

// ---------------------------------------------------------------------------
// Problems shared by several tests (all in the form A x >= b)
// ---------------------------------------------------------------------------

// min x1^2 + x2^2 - 2x1 - 2x2,  x1 + x2 <= 10, x >= 0.  Optimum (1, 1).
Problem interior_problem() {
    return {make(2, 2, {2, 0, 0, 2}),
            make(2, 1, {-2, -2}),
            make(3, 2, {-1, -1, 1, 0, 0, 1}),
            make(3, 1, {-10, 0, 0})};
}

// min 0.5||x||^2 - x1 - x2,  x1 + x2 <= 1, x >= 0.  Optimum (0.5, 0.5).
Problem projection_problem() {
    return {make(2, 2, {1, 0, 0, 1}),
            make(2, 1, {-1, -1}),
            make(3, 2, {-1, -1, 1, 0, 0, 1}),
            make(3, 1, {-1, 0, 0})};
}

// min 0.5||x - t||^2 with t = (0.5, -3)
//   row 0:  x2 >= 0
//   row 1: -x1 + x2 >= -1      (x2 >= x1 - 1)
// Optimum (0.5, 0): only row 0 active. Starting from (3, 2.5) the path hits
// row 1 first, slides along it to the vertex (1, 0) where W = {0, 1}, and
// there lamda = (-3.5, 0.5): only the SECOND working constraint must be
// dropped. The earlier buggy multiplier check returned Ok at (1, 0).
Problem drop_problem() {
    return {make(2, 2, {1, 0, 0, 1}),
            make(2, 1, {-0.5, 3}),
            make(2, 2, {0, 1, -1, 1}),
            make(2, 1, {0, -1})};
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

void test_interior() {
    const Problem P = interior_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    solve_and_check(solver, P, {1.0, 1.0}, -2.0);
}

void test_projection() {
    const Problem P = projection_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    solve_and_check(solver, P, {0.5, 0.5}, -0.75);
}

// Nocedal & Wright, Numerical Optimization 2nd ed., Example 16.4,
// rows negated to the A x >= b form.
void test_nocedal_wright() {
    const Problem P = {make(2, 2, {2, 0, 0, 2}),
                       make(2, 1, {-2, -5}),
                       make(5, 2, {1, -2, -1, -2, -1, 2, 1, 0, 0, 1}),
                       make(5, 1, {-2, -6, -2, 0, 0})};
    Active_Set solver(P.Q, P.c, P.A, P.b);
    solve_and_check(solver, P, {1.4, 1.7}, -6.45);
}

// Non-diagonal Q, sum constraint active. Exact solution (17, 6, 22) / 15.
void test_coupled() {
    const Problem P = {make(3, 3, {4, 1, 0, 1, 2, 0, 0, 0, 2}),
                       make(3, 1, {-6, -3, -4}),
                       make(4, 3, {-1, -1, -1, 1, 0, 0, 0, 1, 0, 0, 0, 1}),
                       make(4, 1, {-3, 0, 0, 0})};
    Active_Set solver(P.Q, P.c, P.A, P.b);
    solve_and_check(solver, P, {17.0 / 15.0, 0.4, 22.0 / 15.0}, -128.0 / 15.0);
}

// Starting exactly at the optimum: first pass gives p = 0 with W empty.
void test_optimal_start() {
    const Problem P = interior_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.set_initial_guess(make(2, 1, {1, 1})) == Status::Ok,
          "set_initial_guess() returns Ok");
    solve_and_check(solver, P, {1.0, 1.0}, -2.0);
    check(solver.return_iters() == 1, "iters == 1 (converged on first pass)");
}

// Working-set sequence (0-based): {1}, {0,1}, drop -> {0}, step, optimal.
void test_drop_second() {
    const Problem P = drop_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.set_initial_guess(make(2, 1, {3, 2.5})) == Status::Ok,
          "set_initial_guess() returns Ok");
    solve_and_check(solver, P, {0.5, 0.0}, -0.125);
    check(solver.return_iters() == 5, "iters == 5");
}

// x0 = (3, 2) lies exactly on row 1, which is not in W, and p points into
// it: the ratio test gives alpha = 0 (degenerate step), row 1 is added
// without moving. Then same path as test_drop_second.
void test_degenerate_step() {
    const Problem P = drop_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.set_initial_guess(make(2, 1, {3, 2})) == Status::Ok,
          "set_initial_guess() returns Ok");
    solve_and_check(solver, P, {0.5, 0.0}, -0.125);
    check(solver.return_iters() == 5, "iters == 5");
}

// Origin is infeasible (x >= 1), so phase 1 in initialize_QP() must find a
// feasible point. All tests above have a feasible origin and never
// exercise phase 1.
// min 0.5||x - (3,3)||^2,  x1 >= 1, x2 >= 1, x1 + x2 <= 4.  Optimum (2, 2).
void test_phase1_needed() {
    const Problem P = {make(2, 2, {1, 0, 0, 1}),
                       make(2, 1, {-3, -3}),
                       make(3, 2, {1, 0, 0, 1, -1, -1}),
                       make(3, 1, {1, 1, -4})};
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.is_feasible() == Status::Ok,
          "point from initialize_QP() is feasible");
    solve_and_check(solver, P, {2.0, 2.0}, -8.0);
}

// x1 >= 1 and x1 <= 0: no feasible point. solve() must not report Ok.
// Expected to FAIL until the constructor/initialize_QP() status is
// propagated to solve() or exposed to the caller.
void test_infeasible() {
    const Problem P = {make(1, 1, {2}),
                       make(1, 1, {0}),
                       make(2, 1, {1, -1}),
                       make(2, 1, {1, 0})};
    Active_Set solver(P.Q, P.c, P.A, P.b);
    const Status s = solver.solve();
    std::cout << "  status = " << status_name(s) << "\n";
    check(s != Status::Ok, "solve() does not return Ok for an infeasible QP");
}

// reset() with a looser constraint: old x stays feasible.
// x1 + x2 <= 1.5  ->  optimum (0.75, 0.75).
void test_reset_loosen() {
    const Problem P = projection_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.solve() == Status::Ok, "first solve() returns Ok");

    Problem P2 = P;
    P2.b = make(3, 1, {-1.5, 0, 0});
    check(solver.reset(P2.b, P2.c) == Status::Ok, "reset() returns Ok");
    solve_and_check(solver, P2, {0.75, 0.75}, -0.9375);
}

// reset() with a tighter constraint: old x = (0.5, 0.5) becomes infeasible.
// x1 + x2 <= 0.5  ->  optimum (0.25, 0.25).
// Expected to FAIL with the current reset(): the solver starts from an
// infeasible x and stops at the shifted face x1 + x2 = 1.
void test_reset_tighten() {
    const Problem P = projection_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);
    check(solver.solve() == Status::Ok, "first solve() returns Ok");

    Problem P2 = P;
    P2.b = make(3, 1, {-0.5, 0, 0});
    check(solver.reset(P2.b, P2.c) == Status::Ok, "reset() returns Ok");
    solve_and_check(solver, P2, {0.25, 0.25}, -0.4375);
}

void test_dimension_mismatch() {
    const Problem P = interior_problem();
    Active_Set solver(P.Q, P.c, P.A, P.b);

    check(solver.set_initial_guess(make(3, 1, {0, 0, 0})) == Status::DimensionMismatch,
          "set_initial_guess() with wrong size returns DimensionMismatch");
    check(solver.reset(make(2, 1, {0, 0}), P.c) == Status::DimensionMismatch,
          "reset() with wrong b size returns DimensionMismatch");
    check(solver.reset(P.b, make(3, 1, {0, 0, 0})) == Status::DimensionMismatch,
          "reset() with wrong c size returns DimensionMismatch");
}

// A has 3 rows, b has 2: init() fails. The object must still be destroyed
// safely. With an uninitialized `solver` pointer this is undefined
// behaviour; build with -fsanitize=address,undefined to catch it reliably.
void test_constructor_mismatch() {
    const Problem P = interior_problem();
    {
        Active_Set bad(P.Q, P.c, P.A, make(2, 1, {0, 0}));
        static_cast<void>(bad);
    }
    std::cout << "  constructed and destroyed without crashing\n";
}

}  // namespace

int main() {
    run("Interior optimum, no active constraints", test_interior);
    run("Single active constraint (projection)", test_projection);
    run("Nocedal & Wright Example 16.4", test_nocedal_wright);
    run("3D QP with coupled variables", test_coupled);
    run("Start at optimum (iters == 1)", test_optimal_start);
    run("Drop only the second working constraint", test_drop_second);
    run("Degenerate step (alpha = 0)", test_degenerate_step);
    run("Phase 1 needed (origin infeasible)", test_phase1_needed);
    run("Infeasible QP", test_infeasible);
    run("reset(): looser constraint", test_reset_loosen);
    run("reset(): tighter constraint", test_reset_tighten);
    run("Dimension mismatch handling", test_dimension_mismatch);
    run("Constructor with mismatched A and b", test_constructor_mismatch);

    std::cout << "\n" << (g_checks - g_failures) << "/" << g_checks
              << " checks passed\n";
    return (g_failures == 0) ? 0 : 1;
}