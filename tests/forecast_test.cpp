#include "otolithworks/forecast.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;

namespace {

ow::ForecastSetup setup() {
    ow::Biology b;
    b.growth = ow::Growth{ow::GrowthModel::von_bertalanffy, 45, 0.3, -0.3};
    b.length_weight.a = 0.006;
    b.length_weight.b = 3.1;
    b.maturity = ow::Ogive::from_points(22, 27);
    b.selectivity = ow::Ogive::from_points(25, 30);
    b.m = 0.2;
    b.last_age = 8;
    ow::ForecastSetup p;
    p.schedule = ow::schedule(b);
    p.selectivity = p.schedule.selectivity;
    p.fbar_from = 2;
    p.fbar_to = 4;
    p.recruits = 10000;
    p.f_status_quo = 0.4;
    double fbar = 0;
    for (int a = 2; a <= 4; ++a) {
        fbar += p.selectivity[static_cast<std::size_t>(a - 1)] / 3;
    }
    // Start from the equilibrium of an F-bar of 0.4 with recruitment of 10000.
    double x = 10000;
    for (std::size_t i = 0; i < p.schedule.size(); ++i) {
        double z = 0.4 * p.selectivity[i] / fbar + 0.2;
        bool plus = i + 1 == p.schedule.size();
        p.start.push_back(plus ? x / (1 - std::exp(-z)) : x);
        x *= std::exp(-z);
    }
    return p;
}

}  // namespace

TEST_CASE("a stock in equilibrium forecasts no change at status quo", "[forecast]") {
    auto p = setup();
    auto f = ow::short_term_forecast(p, {0, 1, 2});
    REQUIRE(f.options.size() == 3);
    CHECK(f.options[0].catch_weight == 0);
    CHECK(f.options[0].ssb_change > 0);
    CHECK(f.options[1].catch_weight == Approx(f.intermediate_catch).epsilon(1e-9));
    CHECK(f.options[1].ssb_advice_year == Approx(f.ssb_intermediate).epsilon(1e-9));
    CHECK(f.options[2].catch_weight > f.options[1].catch_weight);
    CHECK(f.options[2].ssb_after < f.options[1].ssb_after);
    CHECK(f.options[1].basis == "F status quo x 1");
}

TEST_CASE("named Fs join the options", "[forecast]") {
    auto p = setup();
    auto f = ow::short_term_forecast(p, {1}, {{"Fmsy", 0.3}, {"Fpa", 0.45}});
    REQUIRE(f.options.size() == 3);
    CHECK(f.options[1].basis == "Fmsy");
    CHECK(f.options[1].f == 0.3);
    CHECK(f.options[1].catch_weight < f.options[0].catch_weight);
    CHECK(f.options[2].catch_weight > f.options[0].catch_weight);
}

TEST_CASE("forecasts refuse a setup that does not fit the stock", "[forecast]") {
    auto p = setup();
    p.start.pop_back();
    CHECK_THROWS_AS(ow::short_term_forecast(p, {1}), ow::InputError);
    auto q = setup();
    q.fbar_to = 12;
    CHECK_THROWS_AS(ow::short_term_forecast(q, {1}), ow::InputError);
    auto r = setup();
    CHECK_THROWS_AS(ow::short_term_forecast(r, {-1}), ow::InputError);
    r.recruits = -5;
    CHECK_THROWS_AS(ow::short_term_forecast(r, {1}), ow::InputError);
}
