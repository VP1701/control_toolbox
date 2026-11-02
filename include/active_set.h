// active_set.h

#ifndef ACTIVE_SET_H
#define ACTIVE_SET_H

#include "matrix.h"
#include "simplex.h"
#include "status.hpp"


#include <iostream>
#include <chrono>
#include <vector>
#include <set>

class Active_Set {
    private:
        mutable Matrix mops;
        matrix Q;
        matrix Q_inv;
        matrix A;
        matrix c;
        matrix b;
        matrix Ax;


        int n_const;

        // KKT
        matrix p; // search direction
        matrix lambda; // lagrangian multipliers

        int n; // amount of variables
        matrix x;
        matrix L_Q;
        matrix L_M;
        matrix z;
        int iters = 0;

        // residual for checking if constraint belongs to active set
        double w_residual = 0.0;

        std::set<int> active_set; // active set indices

        matrix get_active_rows(const matrix& A, const std::set<int>& ws);

        Status init_status = Status::Fail;
        //helpers for simplex algorithm used inside
        std::vector<ConstraintType> constraint_types;
        Simplex* solver = nullptr;

        double tol = 1e-6;
        double convergence_tol = 1e-6;
        int max_iters = 500;

    public:
        Status solve_kkt(const matrix& g, const matrix& A);
        Status initialize_QP();
        Status solve();
        Status init();
        Status reset(const matrix& b_new, const matrix& c_new);
        Status set_initial_guess(const matrix& x_init);
        Status is_feasible() const;
        matrix return_solution() const { return x; }
        int return_iters() const { return iters; }
        Active_Set(const matrix& Q, const matrix& c, const matrix& A_ineq, const matrix& b_ineq);
        ~Active_Set();


    };

#endif // ACTIVE_SET_H