#pragma once
#include <Eigen/Dense>
#include <complex>
#include <vector>

namespace peps {

using Complex = std::complex<double>;

struct BondDims {
    int u = 1;
    int r = 1;
    int d = 1;
    int l = 1;
};

struct BondWeights {
    std::vector<double> u{1.0};
    std::vector<double> r{1.0};
    std::vector<double> d{1.0};
    std::vector<double> l{1.0};
};

struct SiteTensor {
    int rows = 0;
    int cols = 0;
    BondDims dims;
    BondWeights weights;
    std::vector<Complex> data;

    SiteTensor() = default;
    SiteTensor(int u, int r, int d, int l);

    int size() const { return 2 * dims.u * dims.r * dims.d * dims.l; }
    int index(int p, int u, int r, int d, int l) const;
    Complex& at(int p, int u, int r, int d, int l);
    const Complex& at(int p, int u, int r, int d, int l) const;
};

class LatticePEPS {
public:
    LatticePEPS(int rows, int cols, int bond_dim_max);

    int rows() const { return rows_; }
    int cols() const { return cols_; }
    int d_max() const { return d_max_; }

    void reset_product_plus();
    void apply_1q_z_rotation(int r, int c, double theta);
    double apply_horizontal_rzz(int r, int c, double J, double dt, int steps_svd_cap);

    // Simple Update step on horizontal bond (r, c) -- (r, c+1) with SVD truncation up to d_max_
    double apply_simple_update_h(int r, int c, double J, double dt);

    double norm_squared_small() const;
    double expectation_z_small(int r, int c) const;

private:
    int rows_;
    int cols_;
    int d_max_;
    std::vector<std::vector<SiteTensor>> grid_;
};

} // namespace peps