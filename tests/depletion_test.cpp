#include "otolithworks/depletion.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;

TEST_CASE("Leslie's method on an exact depletion", "[depletion]") {
    // 1000 fish, q of 0.02 per unit effort, ten units of effort each period, catch q E N.
    double n = 1000;
    std::vector<double> c;
    std::vector<double> e;
    for (int i = 0; i < 6; ++i) {
        double catch_now = 0.02 * 10 * n;
        c.push_back(catch_now);
        e.push_back(10);
        n -= catch_now;
    }
    auto d = ow::leslie(c, e);
    CHECK(d.n0.n == Approx(1000));
    CHECK(d.q == Approx(0.02));
    CHECK(d.n0.se == Approx(0).margin(1e-6));
}

TEST_CASE("DeLury's method on exponential depletion", "[depletion]") {
    double n = 1000;
    std::vector<double> c;
    std::vector<double> e{5, 8, 10, 6, 12, 9};
    for (double effort : e) {
        double caught = n * (1 - std::exp(-0.01 * effort));
        c.push_back(caught);
        n -= caught;
    }
    auto d = ow::delury(c, e);
    CHECK(d.q == Approx(0.01).epsilon(0.02));
    CHECK(d.n0.n == Approx(1000).epsilon(0.03));
    CHECK(d.n0.low <= d.n0.n);
}

TEST_CASE("noisy depletions carry intervals", "[depletion]") {
    std::vector<double> c{210, 160, 150, 100, 92, 60};
    std::vector<double> e{10, 10, 10, 10, 10, 10};
    auto l = ow::leslie(c, e);
    CHECK(l.n0.se > 0);
    CHECK(l.n0.low < l.n0.n);
    CHECK(l.n0.high > l.n0.n);
    CHECK(l.n0.low >= 772);
    auto d = ow::delury(c, e);
    CHECK(d.n0.n > 772);
}

TEST_CASE("depletions refuse rising catch rates and bad effort", "[depletion]") {
    std::vector<double> c{50, 60, 70};
    std::vector<double> e{10, 10, 10};
    CHECK_THROWS_AS(ow::leslie(c, e), ow::EstimateError);
    CHECK_THROWS_AS(ow::delury(c, e), ow::EstimateError);
    std::vector<double> zero_effort{10, 0, 10};
    CHECK_THROWS_AS(ow::leslie(c, zero_effort), ow::InputError);
    std::vector<double> empty_period{50, 0, 20};
    CHECK_THROWS_AS(ow::delury(empty_period, e), ow::InputError);
    std::vector<double> two{50, 20};
    std::vector<double> two_e{1, 1};
    CHECK_THROWS_AS(ow::leslie(two, two_e), ow::EstimateError);
}

TEST_CASE("two pass removal matches the closed form", "[depletion]") {
    std::vector<double> c{120, 40};
    auto r = ow::removal(c);
    CHECK(r.n.n == Approx(120.0 * 120 / 80));
    CHECK(r.p == Approx(1 - 40.0 / 120));
    CHECK(r.total == 160);
}

TEST_CASE("three pass removal by Zippin's method", "[depletion]") {
    // 500 fish caught with p = 0.4 on each pass: 200, 120, 72.
    std::vector<double> c{200, 120, 72};
    auto r = ow::removal(c);
    CHECK(r.p == Approx(0.4).epsilon(1e-6));
    CHECK(r.n.n == Approx(500).epsilon(1e-6));
    CHECK(r.n.se > 0);
    CHECK(r.n.low >= 392);
    std::vector<double> all_first{80, 0, 0};
    auto sure = ow::removal(all_first);
    CHECK(sure.n.n == Approx(80));
    std::vector<double> flat{50, 50, 50};
    CHECK_THROWS_AS(ow::removal(flat), ow::EstimateError);
    std::vector<double> one{10};
    CHECK_THROWS_AS(ow::removal(one), ow::EstimateError);
}
