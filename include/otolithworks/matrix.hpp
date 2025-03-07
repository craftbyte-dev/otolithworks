#pragma once

#include <cstddef>
#include <span>
#include <vector>

namespace ow {

/// A small dense matrix stored by rows, enough for the normal equations of a GLM with a few
/// dozen factor levels and the covariance of a curve fit's parameters.
class Matrix {
  public:
    Matrix() = default;
    Matrix(std::size_t rows, std::size_t cols, double fill = 0)
        : rows_(rows), cols_(cols), data_(rows * cols, fill) {}

    static Matrix identity(std::size_t n);

    std::size_t rows() const { return rows_; }
    std::size_t cols() const { return cols_; }

    double& operator()(std::size_t r, std::size_t c) { return data_[r * cols_ + c]; }
    double operator()(std::size_t r, std::size_t c) const { return data_[r * cols_ + c]; }

    Matrix transposed() const;

    /// The values on the diagonal.
    std::vector<double> diagonal() const;

  private:
    std::size_t rows_ = 0;
    std::size_t cols_ = 0;
    std::vector<double> data_;
};

Matrix operator*(const Matrix& a, const Matrix& b);
std::vector<double> operator*(const Matrix& a, std::span<const double> x);

/// Solves A x = b for a symmetric positive definite A by Cholesky factoring. Throws
/// ow::EstimateError when A is not positive definite, which for normal equations means the
/// design has a column that the others already explain.
std::vector<double> solve_spd(const Matrix& a, std::span<const double> b);

/// The inverse of a symmetric positive definite matrix.
Matrix inverse_spd(const Matrix& a);

/// The inverse of a square matrix by Gauss-Jordan elimination with partial pivoting. Throws
/// ow::EstimateError for a singular matrix.
Matrix inverse(const Matrix& a);

/// The coefficients minimising |X b - y|^2, by Householder QR, which keeps its accuracy where
/// the normal equations would square the condition number. Throws ow::EstimateError when X
/// has fewer rows than columns or a column that depends on the others.
std::vector<double> least_squares(const Matrix& x, std::span<const double> y);

}  // namespace ow
