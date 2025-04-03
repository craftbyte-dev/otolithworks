#include "otolithworks/baranov.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
namespace b = ow::baranov;

TEST_CASE("Baranov's catch equation", "[baranov]") {
    CHECK(b::catch_from(1000, 0.4, 0.2) == Approx(1000 * 0.4 / 0.6 * (1 - std::exp(-0.6))));
    CHECK(b::catch_from(1000, 0, 0.2) == 0);
    CHECK(b::catch_from(1000, 0, 0) == 0);
    CHECK(b::catch_from(1000, 50, 0.2) == Approx(1000 * 50 / 50.2).epsilon(1e-9));
    CHECK(b::survivors(1000, 0.4, 0.2) == Approx(1000 * std::exp(-0.6)));
    CHECK_THROWS(b::catch_from(1000, -0.1, 0.2));
}

TEST_CASE("the F for a catch inverts the catch equation", "[baranov]") {
    for (double f : {0.05, 0.3, 1.1, 2.5}) {
        double c = b::catch_from(5000, f, 0.25);
        CHECK(b::f_for_catch(c, 5000, 0.25) == Approx(f).epsilon(1e-9));
    }
    CHECK(b::f_for_catch(0, 5000, 0.25) == 0);
    CHECK_THROWS_AS(b::f_for_catch(5000, 5000, 0.25), ow::EstimateError);
    CHECK_THROWS_AS(b::f_for_catch(-1, 5000, 0.25), ow::InputError);
}

TEST_CASE("working backwards recovers the year's start", "[baranov]") {
    double n = 8000;
    double f = 0.7;
    double m = 0.2;
    double c = b::catch_from(n, f, m);
    double next = b::survivors(n, f, m);
    CHECK(b::f_backward(c, next, m) == Approx(f).epsilon(1e-9));
    CHECK(b::n_backward(c, next, m) == Approx(n).epsilon(1e-9));
    CHECK(b::f_backward(0, next, m) == 0);
    CHECK(b::n_backward(0, next, m) == Approx(next * std::exp(m)));
    CHECK_THROWS_AS(b::f_backward(100, 0, m), ow::EstimateError);
}

TEST_CASE("Pope's approximation is close at moderate F", "[baranov]") {
    double n = 8000;
    double m = 0.2;
    for (double f : {0.1, 0.4, 0.8}) {
        double c = b::catch_from(n, f, m);
        double next = b::survivors(n, f, m);
        CHECK(b::n_pope(c, next, m) == Approx(n).epsilon(0.02));
    }
    auto error = [&](double f) {
        double c = b::catch_from(n, f, m);
        return std::fabs(b::n_pope(c, b::survivors(n, f, m), m) - n) / n;
    };
    CHECK(error(2.5) > error(0.8));
    CHECK(error(0.8) > error(0.1));
    CHECK(error(2.5) > 0.03);
}

TEST_CASE("plus group numbers from its catch and F", "[baranov]") {
    double n = 1200;
    double c = b::catch_from(n, 0.5, 0.2);
    CHECK(b::plus_group_n(c, 0.5, 0.2) == Approx(n));
    CHECK_THROWS_AS(b::plus_group_n(c, 0, 0.2), ow::EstimateError);
}

TEST_CASE("mean F over a range of ages", "[baranov]") {
    std::vector<double> f{0.05, 0.2, 0.4, 0.5, 0.6};
    CHECK(b::mean_f(f, 1, 2, 4) == Approx((0.2 + 0.4 + 0.5) / 3));
    CHECK(b::mean_f(f, 1, 5, 5) == Approx(0.6));
    CHECK_THROWS_AS(b::mean_f(f, 1, 0, 3), ow::InputError);
    CHECK_THROWS_AS(b::mean_f(f, 1, 3, 6), ow::InputError);
    CHECK_THROWS_AS(b::mean_f(f, 1, 4, 3), ow::InputError);
}
