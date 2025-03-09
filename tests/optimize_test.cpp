#include "otolithworks/optimize.hpp"

#include <cmath>
#include <limits>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
namespace opt = ow::optimize;

TEST_CASE("the simplex finds the bottom of a bowl", "[optimize]") {
    auto bowl = [](std::span<const double> x) {
        return (x[0] - 3) * (x[0] - 3) + 10 * (x[1] + 1) * (x[1] + 1) + 2;
    };
    auto m = opt::nelder_mead(bowl, {0, 0}, {1, 1});
    CHECK(m.converged);
    CHECK(m.x[0] == Approx(3).margin(1e-4));
    CHECK(m.x[1] == Approx(-1).margin(1e-4));
    CHECK(m.value == Approx(2));
    CHECK(m.evaluations > 10);
}

TEST_CASE("the simplex follows Rosenbrock's curved valley", "[optimize]") {
    auto banana = [](std::span<const double> x) {
        double a = 1 - x[0];
        double b = x[1] - x[0] * x[0];
        return a * a + 100 * b * b;
    };
    auto m = opt::nelder_mead(banana, {-1.2, 1}, {0.5, 0.5});
    CHECK(m.x[0] == Approx(1).margin(1e-3));
    CHECK(m.x[1] == Approx(1).margin(2e-3));
}

TEST_CASE("values that are not finite fence off a region", "[optimize]") {
    auto fenced = [](std::span<const double> x) {
        if (x[0] <= 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return x[0] - std::log(x[0]);
    };
    auto m = opt::nelder_mead(fenced, {3}, {-5});
    CHECK(m.x[0] == Approx(1).margin(1e-4));
}

TEST_CASE("the evaluation budget stops a search", "[optimize]") {
    auto slope = [](std::span<const double> x) { return x[0]; };
    opt::Options o;
    o.max_evaluations = 50;
    auto m = opt::nelder_mead(slope, {0}, {1}, o);
    CHECK_FALSE(m.converged);
    CHECK(m.evaluations <= 60);
    CHECK_THROWS(opt::nelder_mead(slope, {0, 1}, {1}));
}

TEST_CASE("Brent's method finds roots inside a bracket", "[optimize]") {
    auto cubic = [](double x) { return x * x * x - 2 * x - 5; };
    CHECK(opt::brent_root(cubic, 2, 3) == Approx(2.0945514815));
    CHECK(opt::brent_root([](double x) { return std::cos(x) - x; }, 0, 1) == Approx(0.7390851332));
    CHECK(opt::brent_root([](double x) { return x - 1; }, 1, 4) == 1);
    CHECK_THROWS_AS(opt::brent_root(cubic, 3, 4), ow::EstimateError);
}

TEST_CASE("a scan brackets the first change of sign", "[optimize]") {
    auto f = [](double x) { return std::sin(x); };
    auto b = opt::bracket(f, 1, 10, 90);
    REQUIRE(b.has_value());
    CHECK(b->first <= 3.14159265);
    CHECK(b->second >= 3.14159265);
    CHECK_FALSE(opt::bracket([](double) { return 1.0; }, 0, 1).has_value());
}

TEST_CASE("Brent's minimiser on one variable", "[optimize]") {
    auto [x, fx] = opt::brent_min([](double t) { return (t - 0.3) * (t - 0.3) + 1; }, 0, 2);
    CHECK(x == Approx(0.3).margin(1e-7));
    CHECK(fx == Approx(1));
    auto [y, fy] = opt::brent_min([](double t) { return -t * std::exp(-t); }, 0, 5);
    CHECK(y == Approx(1).margin(1e-6));
    CHECK(fy == Approx(-std::exp(-1.0)));
}

TEST_CASE("the numerical Hessian of a quadratic", "[optimize]") {
    auto q = [](std::span<const double> x) {
        return 3 * x[0] * x[0] + 2 * x[0] * x[1] + 5 * x[1] * x[1];
    };
    std::vector<double> at{0.4, -1.2};
    auto h = opt::hessian(q, at);
    CHECK(h(0, 0) == Approx(6).epsilon(1e-5));
    CHECK(h(0, 1) == Approx(2).epsilon(1e-5));
    CHECK(h(1, 0) == Approx(2).epsilon(1e-5));
    CHECK(h(1, 1) == Approx(10).epsilon(1e-5));
}
