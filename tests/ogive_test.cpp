#include "otolithworks/ogive.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Ogive;

TEST_CASE("an ogive from its 50 and 95 percent points", "[ogive]") {
    auto o = Ogive::from_points(30, 36);
    CHECK(o.at(30) == Approx(0.5));
    CHECK(o.at(36) == Approx(0.95));
    CHECK(o.at(24) == Approx(0.05));
    CHECK(o.x50() == Approx(30));
    CHECK(o.x95() == Approx(36));
    CHECK(o.x_at(0.25) < 30);
    CHECK_THROWS_AS(Ogive::from_points(30, 30), ow::InputError);
    CHECK_THROWS(o.x_at(1));
}

TEST_CASE("a fit to grouped fish recovers the ogive they came from", "[ogive]") {
    auto truth = Ogive::from_points(32, 38);
    std::vector<double> x;
    std::vector<double> mature;
    std::vector<double> fish;
    for (double l = 20; l <= 46; l += 2) {
        x.push_back(l);
        fish.push_back(1000);
        mature.push_back(1000 * truth.at(l));
    }
    auto o = ow::fit_ogive(x, mature, fish);
    CHECK(o.x50() == Approx(32).epsilon(1e-6));
    CHECK(o.x95() == Approx(38).epsilon(1e-6));
    CHECK(o.groups == x.size());
    CHECK(o.deviance == Approx(0).margin(1e-6));
    CHECK(o.se_x50() > 0);
    CHECK(o.se_x50() < 0.2);
    auto [lo, hi] = o.x50_interval(0.95);
    CHECK(lo < 32);
    CHECK(hi > 32);
}

TEST_CASE("individual fish are grouped by their length", "[ogive]") {
    std::vector<double> l{20, 22, 22, 24, 24, 26, 26, 26, 28, 28, 30, 30, 32, 34};
    std::vector<int> m{0, 0, 0, 0, 1, 0, 1, 0, 1, 1, 0, 1, 1, 1};
    auto o = ow::fit_ogive(l, m);
    CHECK(o.groups == 8);
    CHECK(o.b > 0);
    CHECK(o.x50() > 22);
    CHECK(o.x50() < 30);
    CHECK(o.deviance > 0);
}

TEST_CASE("a hand worked logistic regression", "[ogive]") {
    // y/n = 1/10, 3/10, 7/10, 9/10 at x = 1, 2, 3, 4 is symmetric about 2.5.
    std::vector<double> x{1, 2, 3, 4};
    std::vector<double> y{1, 3, 7, 9};
    std::vector<double> n{10, 10, 10, 10};
    auto o = ow::fit_ogive(x, y, n);
    CHECK(o.x50() == Approx(2.5));
    CHECK(o.b == Approx(1.5139145065));
    CHECK(o.a == Approx(-3.7847862663));
}

TEST_CASE("separated data have no finite ogive", "[ogive]") {
    std::vector<double> l{20, 22, 24, 26, 28, 30};
    std::vector<int> m{0, 0, 0, 1, 1, 1};
    CHECK_THROWS_AS(ow::fit_ogive(l, m), ow::EstimateError);
}

TEST_CASE("ogive input is checked", "[ogive]") {
    std::vector<double> l{20, 22};
    std::vector<int> bad{0, 2};
    CHECK_THROWS_AS(ow::fit_ogive(l, bad), ow::InputError);
    std::vector<double> y{3, 1};
    std::vector<double> n{2, 5};
    CHECK_THROWS_AS(ow::fit_ogive(l, y, n), ow::InputError);
    std::vector<double> one{20};
    std::vector<double> oy{1};
    CHECK_THROWS_AS(ow::fit_ogive(one, oy, oy), ow::EstimateError);
    std::vector<double> zeros{0, 0};
    CHECK_THROWS_AS(ow::fit_ogive(l, zeros, zeros), ow::EstimateError);
}
