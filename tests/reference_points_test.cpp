#include "otolithworks/reference_points.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;

namespace {

ow::AgeSchedule whiting() {
    ow::Biology b;
    b.growth = ow::Growth{ow::GrowthModel::von_bertalanffy, 45, 0.3, -0.3};
    b.length_weight.a = 0.006;
    b.length_weight.b = 3.1;
    b.maturity = ow::Ogive::from_points(22, 27);
    b.selectivity = ow::Ogive::from_points(25, 30);
    b.m = 0.2;
    b.last_age = 10;
    return ow::schedule(b);
}

}  // namespace

TEST_CASE("Blim from a hockey stick or from Bloss", "[reference-points]") {
    std::vector<double> s{20, 35, 50, 70, 90, 120, 150, 180};
    std::vector<double> r;
    for (double x : s) {
        r.push_back(6 * std::min(x, 80.0));
    }
    CHECK(ow::blim(s, r, ow::BlimBasis::hockey_stick) == Approx(80).epsilon(0.05));
    CHECK(ow::blim(s, r, ow::BlimBasis::bloss) == 20);
    std::vector<double> none;
    CHECK_THROWS_AS(ow::blim(none, none, ow::BlimBasis::bloss), ow::EstimateError);
}

TEST_CASE("the precautionary points follow from Blim", "[reference-points]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    auto sr = ow::StockRecruit::beverton_holt_from(0.75, 10000, phi0);
    double b0 = ow::equilibrium(s, sr, 0).ssb;
    auto rp = ow::reference_points(s, sr, 0.2 * b0, "a fifth of B0");
    CHECK(rp.bpa == Approx(0.2 * b0 * std::exp(1.645 * 0.2)));
    CHECK(rp.msy_btrigger == rp.bpa);
    CHECK(ow::equilibrium(s, sr, rp.flim).ssb == Approx(0.2 * b0).epsilon(1e-6));
    CHECK(rp.fpa == Approx(rp.flim / std::exp(0.329)));
    CHECK(rp.fmsy <= rp.fpa);
    CHECK(rp.blim_basis == "a fifth of B0");
}

TEST_CASE("Fmsy is capped at Fpa", "[reference-points]") {
    auto s = whiting();
    double phi0 = ow::per_recruit(s, 0).ssb;
    auto sr = ow::StockRecruit::beverton_holt_from(0.75, 10000, phi0);
    double b0 = ow::equilibrium(s, sr, 0).ssb;
    // A high Blim brings Fpa below Fmsy.
    auto rp = ow::reference_points(s, sr, 0.35 * b0, "test", 0.3, 0.3);
    CHECK(rp.fmsy_capped);
    CHECK(rp.fmsy == rp.fpa);
    CHECK_THROWS_AS(ow::reference_points(s, sr, 2 * b0, "test"), ow::EstimateError);
    CHECK_THROWS_AS(ow::reference_points(s, sr, 0, "test"), ow::InputError);
    CHECK_THROWS_AS(ow::reference_points(s, sr, 0.2 * b0, "test", -0.1), ow::InputError);
}

TEST_CASE("status against the reference points", "[reference-points]") {
    ow::ReferencePoints rp;
    rp.blim = 100;
    rp.bpa = 140;
    rp.msy_btrigger = 140;
    rp.fpa = 0.5;
    rp.fmsy = 0.3;
    auto good = ow::status(rp, 300, 0.2);
    CHECK(good.kobe == "healthy");
    CHECK(good.ssb_over_bpa == Approx(300.0 / 140));
    CHECK(ow::status(rp, 300, 0.4).kobe == "overfishing");
    CHECK(ow::status(rp, 120, 0.2).kobe == "overfished");
    auto bad = ow::status(rp, 90, 0.6);
    CHECK(bad.kobe == "overfished and overfishing");
    CHECK(bad.below_blim);
    CHECK(bad.above_fpa);
    CHECK(bad.f_over_fmsy == Approx(2));
}
