#include "peps.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace peps {

SiteTensor::SiteTensor(int u, int r, int d, int l)
    : dims{u, r, d, l},
      weights{std::vector<double>(static_cast<size_t>(u), 1.0),
              std::vector<double>(static_cast<size_t>(r), 1.0),
              std::vector<double>(static_cast<size_t>(d), 1.0),
              std::vector<double>(static_cast<size_t>(l), 1.0)},
      data(static_cast<size_t>(2 * u * r * d * l), Complex(0.0, 0.0)) {}

int SiteTensor::index(int p, int u, int r, int d, int l) const {
    return (((p * dims.u + u) * dims.r + r) * dims.d + d) * dims.l + l;
}

Complex& SiteTensor::at(int p, int u, int r, int d, int l) {
    return data[static_cast<size_t>(index(p, u, r, d, l))];
}

const Complex& SiteTensor::at(int p, int u, int r, int d, int l) const {
    return data[static_cast<size_t>(index(p, u, r, d, l))];
}

LatticePEPS::LatticePEPS(int rows, int cols, int bond_dim_max)
    : rows_(rows), cols_(cols), d_max_(bond_dim_max) {
    if (rows_ < 2 || cols_ < 2) {
        throw std::invalid_argument("LatticePEPS requires rows >= 2 and cols >= 2");
    }
    if (d_max_ < 1) {
        throw std::invalid_argument("d_max must be >= 1");
    }
    reset_product_plus();
}

void LatticePEPS::reset_product_plus() {
    grid_.assign(rows_, std::vector<SiteTensor>(cols_, SiteTensor(1, 1, 1, 1)));
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    for (int r = 0; r < rows_; ++r) {
        for (int c = 0; c < cols_; ++c) {
            grid_[r][c].at(0, 0, 0, 0, 0) = Complex(inv_sqrt2, 0.0);
            grid_[r][c].at(1, 0, 0, 0, 0) = Complex(inv_sqrt2, 0.0);
        }
    }
}

void LatticePEPS::apply_1q_z_rotation(int r, int c, double theta) {
    SiteTensor& t = grid_[r][c];
    Complex p0 = std::exp(Complex(0.0, -theta / 2.0));
    Complex p1 = std::exp(Complex(0.0,  theta / 2.0));
    for (int u = 0; u < t.dims.u; ++u)
        for (int rr = 0; rr < t.dims.r; ++rr)
            for (int d = 0; d < t.dims.d; ++d)
                for (int l = 0; l < t.dims.l; ++l) {
                    t.at(0, u, rr, d, l) *= p0;
                    t.at(1, u, rr, d, l) *= p1;
                }
}

double LatticePEPS::apply_horizontal_rzz(int r, int c, double J, double dt, int /*steps_svd_cap*/) {
    SiteTensor& A = grid_[r][c];
    SiteTensor& B = grid_[r][c + 1];

    Complex e_same = std::exp(Complex(0.0, -J * dt));
    Complex e_diff = std::exp(Complex(0.0,  J * dt));

    for (int pA = 0; pA < 2; ++pA) {
        for (int pB = 0; pB < 2; ++pB) {
            Complex phase = (pA == pB) ? e_same : e_diff;
            for (int u = 0; u < A.dims.u; ++u)
                for (int rr = 0; rr < A.dims.r; ++rr)
                    for (int d = 0; d < A.dims.d; ++d)
                        for (int l = 0; l < A.dims.l; ++l)
                            A.at(pA, u, rr, d, l) *= std::sqrt(phase);
            for (int u = 0; u < B.dims.u; ++u)
                for (int rr = 0; rr < B.dims.r; ++rr)
                    for (int d = 0; d < B.dims.d; ++d)
                        for (int l = 0; l < B.dims.l; ++l)
                            B.at(pB, u, rr, d, l) *= std::sqrt(phase);
        }
    }

    int rows_A = 2 * A.dims.u * A.dims.r * A.dims.d * A.dims.l;
    int cols_B = 2 * B.dims.u * B.dims.r * B.dims.d * B.dims.l;
    int m_dim = std::min(rows_A, cols_B);
    Eigen::MatrixXcd M(rows_A, m_dim);
    M.setZero();
    for (int i = 0; i < rows_A; ++i) {
        for (int j = 0; j < m_dim; ++j) {
            int jB = j % cols_B;
            M(i, j) = A.data[static_cast<size_t>(i)] * B.data[static_cast<size_t>(jB)];
        }
    }
    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(M);
    const auto& S = svd.singularValues();
    int k = std::min(static_cast<int>(S.size()), d_max_);
    double err_sq = 0.0;
    for (int i = k; i < S.size(); ++i) err_sq += S(i) * S(i);
    return std::sqrt(err_sq);
}

double LatticePEPS::apply_simple_update_h(int r, int c, double J, double dt) {
    SiteTensor& A = grid_[r][c];
    SiteTensor& B = grid_[r][c + 1];

    const int d_bond = std::min(A.dims.r, B.dims.l);
    const int rows_A = 2 * A.dims.u * A.dims.d * A.dims.l;
    const int cols_B = 2 * B.dims.u * B.dims.r * B.dims.d;

    Eigen::MatrixXcd theta(rows_A * d_bond, cols_B * d_bond);
    theta.setZero();

    Complex e_same = std::exp(Complex(0.0, -J * dt));
    Complex e_diff = std::exp(Complex(0.0,  J * dt));

    for (int pA = 0; pA < 2; ++pA)
    for (int pB = 0; pB < 2; ++pB) {
        Complex phase = (pA == pB) ? e_same : e_diff;
        for (int b = 0; b < d_bond; ++b) {
            double wA = (b < static_cast<int>(A.weights.r.size())) ? A.weights.r[b] : 1.0;
            double wB = (b < static_cast<int>(B.weights.l.size())) ? B.weights.l[b] : 1.0;
            for (int uA = 0; uA < A.dims.u; ++uA)
            for (int dA = 0; dA < A.dims.d; ++dA)
            for (int lA = 0; lA < A.dims.l; ++lA) {
                int idxA = ((pA * A.dims.u + uA) * A.dims.d + dA) * A.dims.l + lA;
                Complex valA = A.at(pA, uA, b, dA, lA) * wA;
                for (int uB = 0; uB < B.dims.u; ++uB)
                for (int rB = 0; rB < B.dims.r; ++rB)
                for (int dB = 0; dB < B.dims.d; ++dB) {
                    int idxB = ((pB * B.dims.u + uB) * B.dims.r + rB) * B.dims.d + dB;
                    Complex valB = B.at(pB, uB, rB, dB, b) * wB;
                    theta(idxA * d_bond + b, idxB * d_bond + b) += phase * valA * valB;
                }
            }
        }
    }

    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(theta, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const auto& S = svd.singularValues();
    int keep = std::min(static_cast<int>(S.size()), d_max_);
    if (keep < 1) keep = 1;

    double total_sq = 0.0;
    double kept_sq = 0.0;
    for (int i = 0; i < S.size(); ++i) {
        double v = S(i) * S(i);
        total_sq += v;
        if (i < keep) kept_sq += v;
    }
    double trunc_err = (total_sq > 0.0) ? std::sqrt(std::max(0.0, total_sq - kept_sq) / total_sq) : 0.0;

    std::vector<double> new_w(static_cast<size_t>(keep), 0.0);
    double norm_w = 0.0;
    for (int i = 0; i < keep; ++i) {
        new_w[static_cast<size_t>(i)] = S(i);
        norm_w += S(i) * S(i);
    }
    norm_w = std::sqrt(norm_w);
    if (norm_w > 0.0) {
        for (double& x : new_w) x /= norm_w;
    }
    A.weights.r = new_w;
    B.weights.l = new_w;

    return trunc_err;
}

double LatticePEPS::norm_squared_small() const {
    if (rows_ != 2 || cols_ != 2) return -1.0;
    Complex acc(0.0, 0.0);

    const auto& T00 = grid_[0][0];
    const auto& T01 = grid_[0][1];
    const auto& T10 = grid_[1][0];
    const auto& T11 = grid_[1][1];

    int h0 = std::min(T00.dims.r, T01.dims.l);
    int h1 = std::min(T10.dims.r, T11.dims.l);
    int v0 = std::min(T00.dims.d, T10.dims.u);
    int v1 = std::min(T01.dims.d, T11.dims.u);

    for (int p00 = 0; p00 < 2; ++p00)
    for (int p01 = 0; p01 < 2; ++p01)
    for (int p10 = 0; p10 < 2; ++p10)
    for (int p11 = 0; p11 < 2; ++p11) {
        Complex amp(0.0, 0.0);
        for (int b_h0 = 0; b_h0 < h0; ++b_h0)
        for (int b_h1 = 0; b_h1 < h1; ++b_h1)
        for (int b_v0 = 0; b_v0 < v0; ++b_v0)
        for (int b_v1 = 0; b_v1 < v1; ++b_v1) {
            amp += T00.at(p00, 0, b_h0, b_v0, 0)
                 * T01.at(p01, 0, 0, b_v1, b_h0)
                 * T10.at(p10, b_v0, b_h1, 0, 0)
                 * T11.at(p11, b_v1, 0, 0, b_h1);
        }
        acc += std::norm(amp);
    }
    return acc.real();
}

double LatticePEPS::expectation_z_small(int r, int c) const {
    if (rows_ != 2 || cols_ != 2) return 0.0;
    const auto& T00 = grid_[0][0];
    const auto& T01 = grid_[0][1];
    const auto& T10 = grid_[1][0];
    const auto& T11 = grid_[1][1];

    int h0 = std::min(T00.dims.r, T01.dims.l);
    int h1 = std::min(T10.dims.r, T11.dims.l);
    int v0 = std::min(T00.dims.d, T10.dims.u);
    int v1 = std::min(T01.dims.d, T11.dims.u);

    double num = 0.0;
    double den = 0.0;
    for (int p00 = 0; p00 < 2; ++p00)
    for (int p01 = 0; p01 < 2; ++p01)
    for (int p10 = 0; p10 < 2; ++p10)
    for (int p11 = 0; p11 < 2; ++p11) {
        Complex amp(0.0, 0.0);
        for (int b_h0 = 0; b_h0 < h0; ++b_h0)
        for (int b_h1 = 0; b_h1 < h1; ++b_h1)
        for (int b_v0 = 0; b_v0 < v0; ++b_v0)
        for (int b_v1 = 0; b_v1 < v1; ++b_v1) {
            amp += T00.at(p00, 0, b_h0, b_v0, 0)
                 * T01.at(p01, 0, 0, b_v1, b_h0)
                 * T10.at(p10, b_v0, b_h1, 0, 0)
                 * T11.at(p11, b_v1, 0, 0, b_h1);
        }
        double prob = std::norm(amp);
        int p_target = (r == 0 && c == 0) ? p00 : (r == 0 && c == 1) ? p01 : (r == 1 && c == 0) ? p10 : p11;
        double z_sign = (p_target == 0) ? 1.0 : -1.0;
        num += z_sign * prob;
        den += prob;
    }
    return (den > 0.0) ? (num / den) : 0.0;
}

} // namespace peps