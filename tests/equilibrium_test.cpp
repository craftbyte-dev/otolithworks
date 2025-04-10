#include "otolithworks/equilibrium.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Recruitment;
using ow::StockRecruit;

namespace {

ow::AgeSchedule whiting() {
    ow::Biology b;
    b.growth = ow::Growth{ow::GrowthModel::von_bertalanffy, 45, 0.3, -0.3};
    b.length_weight.a = 0.006;
    b.length_weight.b = 3.1;
    b.maturity = ow::Ogive::from_points(22, 27);
    b.selectivity = ow::Ogive::from_points(25, 30);
    b.m = 0.2;
    b.last_age = 12;
    return ow::schedule(b);
}

}  // namespace

TEST_CASE("an unfished equilibrium sits on the curve", "[equilibrium]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    auto sr = StockRecruit::beverton_holt_from(0.75, 5000, phi0);
    auto e = ow::equilibrium(s, sr, 0);
    CHECK(e.recruits == Approx(5000));
    CHECK(e.ssb == Approx(5000 * phi0));
    CHECK(e.yield == 0);
    CHECK(sr.recruits(e.ssb) == Approx(e.recruits));
}

TEST_CASE("fishing lowers the equilibrium stock", "[equilibrium]") {
    auto s = whiting();
    auto sr = StockRecruit::beverton_holt_from(0.75, 5000, ow::per_recruit(s, 0).ssb);
    auto curve = ow::equilibrium_curve(s, sr, std::vector<double>{0, 0.2, 0.5, 1.0});
    REQUIRE(curve.size() == 4);
    CHECK(curve[1].ssb < curve[0].ssb);
    CHECK(curve[2].ssb < curve[1].ssb);
    CHECK(curve[1].yield > 0);
    CHECK(curve[3].recruits < curve[0].recruits);
}

TEST_CASE("MSY for a Beverton-Holt stock", "[equilibrium]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    auto sr = StockRecruit::beverton_holt_from(0.75, 5000, phi0);
    auto m = ow::msy(s, sr);
    CHECK(m.b0 == Approx(5000 * phi0));
    CHECK(m.f_msy > 0.05);
    CHECK(m.msy > 0);
    CHECK(ow::equilibrium(s, sr, m.f_msy * 0.9).yield < m.msy);
    CHECK(ow::equilibrium(s, sr, m.f_msy * 1.1).yield < m.msy);
    CHECK(m.b_msy_over_b0() > 0.1);
    CHECK(m.b_msy_over_b0() < 0.5);
    REQUIRE(m.f_crash.has_value());
    CHECK(*m.f_crash > m.f_msy);
    CHECK(ow::equilibrium(s, sr, *m.f_crash * 1.01).recruits == 0);
}

TEST_CASE("higher steepness supports more fishing", "[equilibrium]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    auto low = ow::msy(s, StockRecruit::beverton_holt_from(0.5, 5000, phi0));
    auto high = ow::msy(s, StockRecruit::beverton_holt_from(0.9, 5000, phi0));
    CHECK(high.f_msy > low.f_msy);
    CHECK(high.b_msy_over_b0() < low.b_msy_over_b0());
}

TEST_CASE("a hockey stick stock and one that cannot survive", "[equilibrium]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    StockRecruit hs{Recruitment::hockey_stick, 3 / phi0, 2000 * phi0};
    auto m = ow::msy(s, hs);
    CHECK(m.msy > 0);
    REQUIRE(m.f_crash.has_value());
    CHECK(ow::per_recruit(s, *m.f_crash).ssb * hs.a == Approx(1).epsilon(1e-6));
    StockRecruit dead{Recruitment::beverton_holt, 0.5 / phi0, 0.001};
    CHECK_THROWS_AS(ow::msy(s, dead), ow::EstimateError);
}
