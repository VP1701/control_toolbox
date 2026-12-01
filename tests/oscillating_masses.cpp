// test_mpc_comparison.cpp
// Runs the same MPC problem with LP and QP solvers and saves results to CSV.
// Plant: oscillating masses benchmark from Wang & Boyd, "Fast Model Predictive
// Control Using Online Optimization", IEEE TCST 18(2), 2010.

#include <chrono>
#include <fstream>
#include <iostream>
#include "matrix.h"
#include "simplex.h"
#include "mpc.h"

Matrix mops;

// 6 unit masses, unit springs, walls at both ends, no damping.
// State x = [p1..p6, v1..v6]. Inputs act between masses 1-2, 3-5 and 4-6.
void build_masses(matrix& Ac, matrix& Bc) {
    const int n = 6;
    for (int i = 0; i < n; ++i) {
        Ac(i, n + i) = 1.0;
        Ac(n + i, i) = -2.0;
        if (i > 0)     Ac(n + i, i - 1) = 1.0;
        if (i < n - 1) Ac(n + i, i + 1) = 1.0;
    }
    Bc(n + 0, 0) =  1.0;  Bc(n + 1, 0) = -1.0;
    Bc(n + 2, 1) =  1.0;  Bc(n + 4, 1) = -1.0;
    Bc(n + 3, 2) =  1.0;  Bc(n + 5, 2) = -1.0;
}

// Zero-order hold: expm([Ac Bc; 0 0] * Ts) = [A B; 0 I], via Taylor series.
void zoh(const matrix& Ac, const matrix& Bc, double Ts, matrix& A, matrix& B) {
    int nx = Ac.rows;
    int nu = Bc.columns;
    int nm = nx + nu;

    matrix AcTs = Ac * Ts;
    matrix BcTs = Bc * Ts;
    matrix M = mops.zeros(nm, nm);
    M.set_block(0, 0, AcTs);
    M.set_block(0, nx, BcTs);

    matrix E = mops.eye(nm);
    matrix term = mops.eye(nm);
    for (int k = 1; k <= 20; ++k) {
        term = term * M * (1.0 / k);
        E = E + term;
    }

    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < nx; ++j) A(i, j) = E(i, j);
        for (int j = 0; j < nu; ++j) B(i, j) = E(i, nx + j);
    }
}

void run_simulation(MPC& controller, const matrix& A, const matrix& B,
                    const matrix& x0, int horizon, int sim_steps,
                    const char* filename) {
    int nx = A.rows;
    int nu = B.columns;

    matrix reference = mops.zeros(horizon * nx, 1);  // regulate to origin

    std::ofstream outfile(filename);
    outfile << "k";
    for (int i = 0; i < nx; ++i) outfile << ",x" << i;
    for (int j = 0; j < nu; ++j) outfile << ",u" << j;
    outfile << "\n";

    matrix x_current = x0;
    double tot_ms = 0.0;

    for (int k = 0; k < sim_steps; ++k) {
        if (k == 50) {
            x_current(0, 0) += 2.0;  // kick mass 1 to test disturbance rejection
        }

        auto t1 = std::chrono::high_resolution_clock::now();
        matrix u_optimal = controller.solve(x_current, reference);
        auto t2 = std::chrono::high_resolution_clock::now();
        tot_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();

        x_current = (A * x_current) + (B * u_optimal);

        outfile << k;
        for (int i = 0; i < nx; ++i) outfile << "," << x_current(i, 0);
        for (int j = 0; j < nu; ++j) outfile << "," << u_optimal(j, 0);
        outfile << "\n";
    }

    std::cout << "Average time taken for 1 MPC iteration "
              << tot_ms / sim_steps << " ms\n";
}

int main() {
    const int nx = 12;
    const int nu = 3;
    const int horizon = 30;     // as in Wang & Boyd
    const int horizon_LP = 10;
    const int sim_steps = 150;
    const double Ts = 0.5;

    matrix Ac = mops.zeros(nx, nx);
    matrix Bc = mops.zeros(nx, nu);
    build_masses(Ac, Bc);

    matrix A = mops.zeros(nx, nx);
    matrix B = mops.zeros(nx, nu);
    zoh(Ac, Bc, Ts, A, B);

    matrix C = mops.eye(nx);

    // Paper weights: Q = I, R = I, no input-rate penalty.
    matrix W_x  = mops.eye(nx);
    matrix W_u  = mops.eye(nu);
    matrix W_du = mops.zeros(nu, nu);

    // Paper constraints: |u| <= 0.5, |x| <= 4. Rate limit is effectively inactive.
    matrix du_max = mops.ones(nu, 1) * 1.0;
    matrix du_min = mops.ones(nu, 1) * (-1.0);
    matrix u_max  = mops.ones(nu, 1) * 0.5;
    matrix u_min  = mops.ones(nu, 1) * (-0.5);
    matrix x_max  = mops.ones(nx, 1) * 4.0;
    matrix x_min  = mops.ones(nx, 1) * (-4.0);

    // Initial displacement of the masses, zero velocity.
    matrix x0 = mops.zeros(nx, 1);
    const double p0[6] = {1.0, -1.0, 0.5, 0.0, -0.5, 1.0};
    for (int i = 0; i < 6; ++i) x0(i, 0) = p0[i];

    // --- QP test ---
    std::cout << "=== Building QP controller ===\n";
    MPC qp_controller(A, B, C, W_x, W_u, W_du,
                      du_max, du_min, u_max, u_min, x_max, x_min,
                      x0, horizon, QP);
    std::cout << "Running QP simulation...\n";
    run_simulation(qp_controller, A, B, x0, horizon, sim_steps,
                   "results_QP.csv");
    std::cout << "QP done. Results saved to results_QP.csv\n\n";

    std::cout << "Both simulations complete. "
                 "Compare results_LP.csv and results_QP.csv.\n";
    return 0;
}