#include "peps.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
    peps::LatticePEPS net(2, 2, 2);
    double norm0 = net.norm_squared_small();
    double z0 = net.expectation_z_small(0, 0);

    std::cout << "[2x2 PEPS Invariant Check]\n";
    std::cout << "  <psi|psi> = " << std::fixed << std::setprecision(6) << norm0 << "\n";
    std::cout << "  <Z_0,0>   = " << z0 << "\n\n";

    std::ofstream csv("results/peps_2x2_scan.csv");
    csv << "d_max,steps,runtime_ms,norm_sq,z_00,last_trunc_err\n";

    for (int d_max : {1, 2, 4}) {
        peps::LatticePEPS sim(2, 2, d_max);
        double err = 0.0;
        const int steps = 20;
        auto t0 = std::chrono::high_resolution_clock::now();
        for (int step = 0; step < steps; ++step) {
            sim.apply_1q_z_rotation(0, 0, 0.1);
            sim.apply_1q_z_rotation(1, 0, 0.1);
            err = sim.apply_simple_update_h(0, 0, 1.0, 0.05);
            double err_row1 = sim.apply_simple_update_h(1, 0, 1.0, 0.05);
            if (err_row1 > err) err = err_row1;
        }
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double n_sq = sim.norm_squared_small();
        double z_val = sim.expectation_z_small(0, 0);

        csv << d_max << "," << steps << "," << ms << "," << n_sq << "," << z_val << "," << err << "\n";
        std::cout << "  d_max=" << d_max
                  << " | time=" << std::setprecision(2) << ms << " ms"
                  << " | norm=" << std::setprecision(6) << n_sq
                  << " | <Z>=" << z_val
                  << " | err=" << std::scientific << std::setprecision(2) << err << "\n";
    }
    csv.close();
    return 0;
}