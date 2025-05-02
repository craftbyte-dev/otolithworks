#include "otolithworks/retrospective.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeMatrix;

namespace {

struct Truth {
    AgeMatrix n{2010, 1, 12, 5, true};
    AgeMatrix f{2010, 1, 12, 5, true};
    AgeMatrix c{2010, 1, 12, 5, true};
    AgeMatrix m{2010, 1, 12, 5, true, 0.25};
};

Truth simulate() {
    Truth t;
    const double sel[] = {0.2, 0.6, 1.0, 1.0, 1.0};
    for (int y = 2010; y <= 2021; ++y) {
        double effort = 0.3 + 0.04 * ((y * 5) % 7);
        for (int a = 1; a <= 5; ++a) {
            t.f.at(y, a) = effort * sel[a - 1];
        }
        t.f.at(y, 4) = (t.f.at(y, 1) + t.f.at(y, 2) + t.f.at(y, 3)) / 3;
        t.f.at(y, 5) = t.f.at(y, 4);
        t.n.at(y, 1) = 2000 + 500 * ((y * 3) % 4);
    }
    for (int a = 2; a <= 5; ++a) {
        t.n.at(2010, a) = 1500.0 / a;
    }
    for (int y = 2010; y <= 2021; ++y) {
        for (int a = 1; a <= 5; ++a) {
            t.c.at(y, a) = ow::baranov::catch_from(t.n.at(y, a), t.f.at(y, a), 0.25);
        }
        if (y == 2021) {
            break;
        }
        for (int a = 2; a <= 4; ++a) {
            t.n.at(y + 1, a) = ow::baranov::survivors(t.n.at(y, a - 1), t.f.at(y, a - 1), 0.25);
        }
        t.n.at(y + 1, 5) = ow::baranov::survivors(t.n.at(y, 4), t.f.at(y, 4), 0.25) +
                           ow::baranov::survivors(t.n.at(y, 5), t.f.at(y, 5), 0.25);
    }
    return t;
}

ow::AbundanceIndex survey(const Truth& t, double bias_per_year) {
    ow::AbundanceIndex s{"survey", AgeMatrix(2010, 1, 12, 3, false), 0.5};
    for (int y = 2010; y <= 2021; ++y) {
        for (int a = 1; a <= 3; ++a) {
            double z = t.f.at(y, a) + 0.25;
            double drift = std::exp(bias_per_year * (y - 2010));
            s.values.at(y, a) = 0.003 * t.n.at(y, a) * std::exp(-0.5 * z) * drift;
        }
    }
    return s;
}

ow::Biomass weights(const Truth& t) {
    ow::Biomass b;
    b.stock_weights = ow::constant_like(t.c, 0.4);
    b.maturity = ow::constant_like(t.c, 1);
    b.fbar_from = 2;
    b.fbar_to = 3;
    return b;
}

}  // namespace

TEST_CASE("Mohn's rho of hand made series", "[retrospective]") {
    std::vector<std::vector<double>> s{{100, 110, 120, 130}, {100, 110, 132}, {100, 99}};
    CHECK(ow::mohns_rho(s) == Approx((0.1 + (-0.1)) / 2));
    CHECK(ow::mohns_rho({{1, 2}}) == 0);
    CHECK_THROWS_AS(ow::mohns_rho({{0, 2}, {5}}), ow::EstimateError);
    CHECK_THROWS(ow::mohns_rho({{1, 2}, {1, 2, 3}}));
}

TEST_CASE("cutting matrices back to a year", "[retrospective]") {
    AgeMatrix m(2010, 1, 5, 2, false, 1);
    CHECK(ow::through(m, 2012).last_year() == 2012);
    CHECK(ow::through(m, 2020).last_year() == 2014);
    CHECK_THROWS_AS(ow::through(m, 2008), ow::InputError);
}

TEST_CASE("consistent data show no retrospective pattern", "[retrospective]") {
    auto t = simulate();
    ow::TuningOptions o;
    auto r = ow::retrospective(t.c, t.m, {survey(t, 0)}, o, weights(t), 4);
    REQUIRE(r.peels.size() == 5);
    CHECK(r.peels[0].last_year == 2021);
    CHECK(r.peels[4].last_year == 2017);
    CHECK(r.peels[4].ssb.size() == 8);
    CHECK(r.rho_ssb == Approx(0).margin(1e-3));
    CHECK(r.rho_fbar == Approx(0).margin(1e-3));
    CHECK(r.rho_recruits == Approx(0).margin(1e-3));
}

TEST_CASE("a survey drifting upward overestimates the stock in each peel", "[retrospective]") {
    auto t = simulate();
    ow::TuningOptions o;
    auto r = ow::retrospective(t.c, t.m, {survey(t, 0.06)}, o, weights(t), 4);
    CHECK(r.rho_ssb > 0.02);
    CHECK(r.rho_fbar < -0.02);
}

TEST_CASE("too many peels are refused", "[retrospective]") {
    auto t = simulate();
    ow::TuningOptions o;
    CHECK_THROWS_AS(ow::retrospective(t.c, t.m, {survey(t, 0)}, o, weights(t), 10), ow::InputError);
    CHECK_THROWS_AS(ow::retrospective(t.c, t.m, {survey(t, 0)}, o, weights(t), -1), ow::InputError);
}
