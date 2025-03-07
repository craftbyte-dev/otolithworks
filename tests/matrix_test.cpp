#include "otolithworks/matrix.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Matrix;

namespace {

Matrix from(std::size_t rows, std::size_t cols, std::vector<double> values) {
    Matrix m(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            m(i, j) = values[i * cols + j];
        }
    }
    return m;
}

}  // namespace

TEST_CASE("products, transposes and the identity", "[matrix]") {
    auto a = from(2, 3, {1, 2, 3, 4, 5, 6});
    auto t = a.transposed();
    CHECK(t.rows() == 3);
    CHECK(t(2, 1) == 6);
    auto p = a * t;
    CHECK(p(0, 0) == 14);
    CHECK(p(0, 1) == 32);
    CHECK(p(1, 1) == 77);
    auto i = Matrix::identity(3);
    CHECK((a * i)(1, 2) == 6);
    std::vector<double> x{1, 0, -1};
    auto y = a * x;
    CHECK(y[0] == -2);
    CHECK(y[1] == -2);
    CHECK(p.diagonal() == std::vector<double>{14, 77});
    CHECK_THROWS(a * a);
}

TEST_CASE("Cholesky solves a positive definite system", "[matrix]") {
    auto a = from(3, 3, {4, 12, -16, 12, 37, -43, -16, -43, 98});
    std::vector<double> b{1, 2, 3};
    auto x = ow::solve_spd(a, b);
    auto back = a * x;
    for (std::size_t i = 0; i < 3; ++i) {
        CHECK(back[i] == Approx(b[i]));
    }
    auto inv = ow::inverse_spd(a);
    auto e = a * inv;
    CHECK(e(0, 0) == Approx(1));
    CHECK(e(1, 2) == Approx(0).margin(1e-10));
    CHECK(inv(0, 0) == Approx(49.36111111));
}

TEST_CASE("a matrix that is not positive definite is refused", "[matrix]") {
    auto a = from(2, 2, {1, 2, 2, 4});
    std::vector<double> b{1, 1};
    CHECK_THROWS_AS(ow::solve_spd(a, b), ow::EstimateError);
    CHECK_THROWS_AS(ow::inverse(a), ow::EstimateError);
}

TEST_CASE("Gauss-Jordan inverts a general matrix", "[matrix]") {
    auto a = from(3, 3, {0, 2, 1, 1, 1, 0, 3, 0, 2});
    auto inv = ow::inverse(a);
    auto e = a * inv;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            CHECK(e(i, j) == Approx(i == j ? 1.0 : 0.0).margin(1e-12));
        }
    }
}

TEST_CASE("QR least squares matches the line through points", "[matrix]") {
    std::vector<double> xs{1, 2, 3, 4, 5, 6};
    std::vector<double> ys{2, 4, 5, 4, 5, 7};
    Matrix x(6, 2);
    for (std::size_t i = 0; i < 6; ++i) {
        x(i, 0) = 1;
        x(i, 1) = xs[i];
    }
    auto b = ow::least_squares(x, ys);
    CHECK(b[0] == Approx(1.8));
    CHECK(b[1] == Approx(0.7714285714));
}

TEST_CASE("QR refuses a design with a dependent column", "[matrix]") {
    Matrix x(4, 3);
    for (std::size_t i = 0; i < 4; ++i) {
        x(i, 0) = 1;
        x(i, 1) = static_cast<double>(i);
        x(i, 2) = 2.0 * static_cast<double>(i) + 1;
    }
    std::vector<double> y{1, 2, 3, 4};
    CHECK_THROWS_AS(ow::least_squares(x, y), ow::EstimateError);
    Matrix wide(2, 3, 1);
    std::vector<double> two{1, 2};
    CHECK_THROWS_AS(ow::least_squares(wide, two), ow::EstimateError);
}
