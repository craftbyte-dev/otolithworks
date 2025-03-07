#include "otolithworks/matrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

#include "otolithworks/error.hpp"

namespace ow {

Matrix Matrix::identity(std::size_t n) {
    Matrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m(i, i) = 1;
    }
    return m;
}

Matrix Matrix::transposed() const {
    Matrix t(cols_, rows_);
    for (std::size_t r = 0; r < rows_; ++r) {
        for (std::size_t c = 0; c < cols_; ++c) {
            t(c, r) = (*this)(r, c);
        }
    }
    return t;
}

std::vector<double> Matrix::diagonal() const {
    std::vector<double> d;
    for (std::size_t i = 0; i < rows_ && i < cols_; ++i) {
        d.push_back((*this)(i, i));
    }
    return d;
}

Matrix operator*(const Matrix& a, const Matrix& b) {
    if (a.cols() != b.rows()) {
        throw std::invalid_argument("matrix shapes do not agree for a product");
    }
    Matrix m(a.rows(), b.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t k = 0; k < a.cols(); ++k) {
            double v = a(i, k);
            for (std::size_t j = 0; j < b.cols(); ++j) {
                m(i, j) += v * b(k, j);
            }
        }
    }
    return m;
}

std::vector<double> operator*(const Matrix& a, std::span<const double> x) {
    if (a.cols() != x.size()) {
        throw std::invalid_argument("matrix and vector lengths do not agree");
    }
    std::vector<double> y(a.rows(), 0);
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            y[i] += a(i, j) * x[j];
        }
    }
    return y;
}

namespace {

/// The lower triangular L with A = L L^T.
Matrix cholesky(const Matrix& a) {
    if (a.rows() != a.cols()) {
        throw std::invalid_argument("a Cholesky factor needs a square matrix");
    }
    std::size_t n = a.rows();
    Matrix l(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        double d = a(j, j);
        for (std::size_t k = 0; k < j; ++k) {
            d -= l(j, k) * l(j, k);
        }
        if (!(d > 1e-12 * std::max(1.0, std::fabs(a(j, j))))) {
            throw EstimateError("the matrix is not positive definite: column " +
                                std::to_string(j + 1) + " depends on the others");
        }
        l(j, j) = std::sqrt(d);
        for (std::size_t i = j + 1; i < n; ++i) {
            double s = a(i, j);
            for (std::size_t k = 0; k < j; ++k) {
                s -= l(i, k) * l(j, k);
            }
            l(i, j) = s / l(j, j);
        }
    }
    return l;
}

std::vector<double> cholesky_solve(const Matrix& l, std::span<const double> b) {
    std::size_t n = l.rows();
    std::vector<double> y(n);
    for (std::size_t i = 0; i < n; ++i) {
        double s = b[i];
        for (std::size_t k = 0; k < i; ++k) {
            s -= l(i, k) * y[k];
        }
        y[i] = s / l(i, i);
    }
    std::vector<double> x(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = y[i];
        for (std::size_t k = i + 1; k < n; ++k) {
            s -= l(k, i) * x[k];
        }
        x[i] = s / l(i, i);
    }
    return x;
}

}  // namespace

std::vector<double> solve_spd(const Matrix& a, std::span<const double> b) {
    if (b.size() != a.rows()) {
        throw std::invalid_argument("the right hand side does not match the matrix");
    }
    return cholesky_solve(cholesky(a), b);
}

Matrix inverse_spd(const Matrix& a) {
    Matrix l = cholesky(a);
    std::size_t n = a.rows();
    Matrix inv(n, n);
    std::vector<double> e(n, 0);
    for (std::size_t j = 0; j < n; ++j) {
        e.assign(n, 0);
        e[j] = 1;
        auto col = cholesky_solve(l, e);
        for (std::size_t i = 0; i < n; ++i) {
            inv(i, j) = col[i];
        }
    }
    return inv;
}

Matrix inverse(const Matrix& a) {
    if (a.rows() != a.cols()) {
        throw std::invalid_argument("only a square matrix has an inverse");
    }
    std::size_t n = a.rows();
    Matrix m = a;
    Matrix inv = Matrix::identity(n);
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < n; ++r) {
            if (std::fabs(m(r, c)) > std::fabs(m(pivot, c))) {
                pivot = r;
            }
        }
        if (std::fabs(m(pivot, c)) < 1e-300) {
            throw EstimateError("the matrix is singular");
        }
        if (pivot != c) {
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(m(c, j), m(pivot, j));
                std::swap(inv(c, j), inv(pivot, j));
            }
        }
        double p = m(c, c);
        for (std::size_t j = 0; j < n; ++j) {
            m(c, j) /= p;
            inv(c, j) /= p;
        }
        for (std::size_t r = 0; r < n; ++r) {
            if (r == c) {
                continue;
            }
            double f = m(r, c);
            for (std::size_t j = 0; j < n; ++j) {
                m(r, j) -= f * m(c, j);
                inv(r, j) -= f * inv(c, j);
            }
        }
    }
    return inv;
}

std::vector<double> least_squares(const Matrix& x, std::span<const double> y) {
    std::size_t m = x.rows();
    std::size_t n = x.cols();
    if (y.size() != m) {
        throw std::invalid_argument("the response does not match the design");
    }
    if (m < n) {
        throw EstimateError("fewer observations than coefficients");
    }
    Matrix r = x;
    std::vector<double> qty(y.begin(), y.end());
    double scale = 0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            scale = std::max(scale, std::fabs(x(i, j)));
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        double norm = 0;
        for (std::size_t i = k; i < m; ++i) {
            norm += r(i, k) * r(i, k);
        }
        norm = std::sqrt(norm);
        if (norm <= 1e-10 * std::max(scale, 1e-300)) {
            throw EstimateError("column " + std::to_string(k + 1) +
                                " of the design depends on the others");
        }
        double alpha = r(k, k) > 0 ? -norm : norm;
        std::vector<double> v(m, 0);
        v[k] = r(k, k) - alpha;
        for (std::size_t i = k + 1; i < m; ++i) {
            v[i] = r(i, k);
        }
        double vv = 0;
        for (std::size_t i = k; i < m; ++i) {
            vv += v[i] * v[i];
        }
        for (std::size_t j = k; j < n; ++j) {
            double s = 0;
            for (std::size_t i = k; i < m; ++i) {
                s += v[i] * r(i, j);
            }
            double f = 2 * s / vv;
            for (std::size_t i = k; i < m; ++i) {
                r(i, j) -= f * v[i];
            }
        }
        double s = 0;
        for (std::size_t i = k; i < m; ++i) {
            s += v[i] * qty[i];
        }
        double f = 2 * s / vv;
        for (std::size_t i = k; i < m; ++i) {
            qty[i] -= f * v[i];
        }
    }
    std::vector<double> b(n);
    for (std::size_t i = n; i-- > 0;) {
        double s = qty[i];
        for (std::size_t j = i + 1; j < n; ++j) {
            s -= r(i, j) * b[j];
        }
        b[i] = s / r(i, i);
    }
    return b;
}

}  // namespace ow
