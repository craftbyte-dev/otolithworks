#include "otolithworks/per_recruit.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeSchedule;

namespace {

/// A demersal stock like a whiting: growth to 45 cm, maturity at about 22 cm, first caught
/// at about 25 cm, M of 0.2, ages 1 to 12 with a plus group.
ow::Biology whiting() {
    ow::Biology b;
    b.growth = ow::Growth{ow::GrowthModel::von_bertalanffy, 45, 0.3, -0.3};
    b.length_weight.a = 0.006;
    b.length_weight.b = 3.1;
    b.maturity = ow::Ogive::from_points(22, 27);
    b.selectivity = ow::Ogive::from_points(25, 30);
    b.m = 0.2;
    b.first_age = 1;
    b.last_age = 12;
    return b;
}

AgeSchedule flat(std::size_t n, double m) {
    AgeSchedule s;
    s.catch_weight.assign(n, 1);
    s.stock_weight.assign(n, 1);
    s.maturity.assign(n, 1);
    s.selectivity.assign(n, 1);
    s.m.assign(n, m);
    return s;
}

}  // namespace

TEST_CASE("a schedule is built from growth, weight and ogives", "[per-recruit]") {
    auto s = ow::schedule(whiting());
    CHECK(s.size() == 12);
    CHECK(s.last_age() == 12);
    auto g = whiting().growth;
    CHECK(s.catch_weight[2] == Approx(0.006 * std::pow(g.length(3.5), 3.1)));
    CHECK(s.stock_weight[2] == Approx(0.006 * std::pow(g.length(3), 3.1)));
    CHECK(*std::max_element(s.selectivity.begin(), s.selectivity.end()) == Approx(1));
    CHECK(s.maturity[0] < 0.5);
    CHECK(s.maturity[11] > 0.99);
}

TEST_CASE("schedules with the wrong shape are refused", "[per-recruit]") {
    auto s = flat(5, 0.2);
    s.maturity.pop_back();
    CHECK_THROWS_AS(s.validate(), ow::InputError);
    auto t = flat(5, 0.2);
    t.maturity[2] = 1.5;
    CHECK_THROWS_AS(t.validate(), ow::InputError);
    auto u = flat(5, 0.2);
    u.selectivity[1] = -0.1;
    CHECK_THROWS_AS(u.validate(), ow::InputError);
    auto v = flat(5, 0.2);
    v.f_before_spawning = 2;
    CHECK_THROWS_AS(v.validate(), ow::InputError);
    CHECK_THROWS_AS(flat(0, 0.2).validate(), ow::InputError);
}

TEST_CASE("per recruit values for a single age plus group", "[per-recruit]") {
    // One age that is all plus group: N = 1 / (1 - exp(-Z)), C = F / Z.
    auto s = flat(1, 0.2);
    auto r = ow::per_recruit(s, 0.3);
    CHECK(r.catch_numbers == Approx(0.3 / 0.5));
    CHECK(r.biomass == Approx(1 / (1 - std::exp(-0.5))));
    CHECK(r.spr == Approx((1 - std::exp(-0.2)) / (1 - std::exp(-0.5))));
    CHECK(ow::per_recruit(s, 0).spr == Approx(1));
    CHECK_THROWS_AS(ow::per_recruit(s, -1), ow::InputError);
}

TEST_CASE("without a plus group the fish die out at the last age", "[per-recruit]") {
    auto s = flat(3, 0.2);
    s.plus_group = false;
    auto r = ow::per_recruit(s, 0.4);
    double n = 1 + std::exp(-0.6) + std::exp(-1.2);
    CHECK(r.biomass == Approx(n));
    CHECK(r.catch_numbers == Approx(0.4 / 0.6 * (1 - std::exp(-0.6)) * n));
}

TEST_CASE("spawning later in the year exposes the spawners to more mortality", "[per-recruit]") {
    auto s = flat(4, 0.2);
    auto early = ow::per_recruit(s, 0.5);
    s.f_before_spawning = 0.5;
    s.m_before_spawning = 0.5;
    auto late = ow::per_recruit(s, 0.5);
    CHECK(late.ssb < early.ssb);
    CHECK(late.yield == Approx(early.yield));
}

TEST_CASE("Fmax, F0.1 and F40 for a whiting", "[per-recruit]") {
    auto s = ow::schedule(whiting());
    auto fmax = ow::f_max(s);
    REQUIRE(fmax.has_value());
    double f01 = ow::f_01(s);
    CHECK(f01 < *fmax);
    CHECK(ow::per_recruit(s, *fmax).yield >= ow::per_recruit(s, f01).yield);
    CHECK(ow::per_recruit(s, *fmax).yield > ow::per_recruit(s, *fmax * 1.2).yield);
    double f40 = ow::f_spr(s, 0.4);
    CHECK(ow::per_recruit(s, f40).spr == Approx(0.4).epsilon(1e-6));
    CHECK(ow::f_spr(s, 0.3) > f40);
    auto curve = ow::per_recruit_curve(s, std::vector<double>{0, 0.2, 0.4});
    CHECK(curve.size() == 3);
    CHECK(curve[0].yield == 0);
    CHECK(curve[2].spr < curve[1].spr);
}

TEST_CASE("a stock caught only when old may have no Fmax", "[per-recruit]") {
    auto b = whiting();
    b.selectivity = ow::Ogive::from_points(41, 43);
    auto s = ow::schedule(b);
    CHECK_FALSE(ow::f_max(s, 3).has_value());
    CHECK_THROWS_AS(ow::f_spr(s, 0.05, 0.5), ow::EstimateError);
    CHECK_THROWS_AS(ow::f_spr(s, 1.2), ow::InputError);
}

TEST_CASE("an isopleth of yield over F and length at first capture", "[per-recruit]") {
    auto b = whiting();
    std::vector<double> lengths{18, 24, 30, 36};
    std::vector<double> fs{0.2, 0.5, 1.0, 2.0};
    auto iso = ow::isopleth(b, lengths, fs);
    REQUIRE(iso.yields.size() == 4);
    REQUIRE(iso.yields[0].size() == 4);
    // Small fish caught hard waste yield; letting them grow raises it.
    CHECK(iso.yields[0][3] < iso.yields[2][3]);
    auto [l, f] = iso.best();
    CHECK(l >= 24);
    CHECK(f > 0.2);
    b.selectivity = ow::Ogive::from_points(25, 30);
    auto s = ow::schedule(b);
    CHECK(iso.yields[1][1] == Approx(ow::per_recruit(ow::schedule([&] {
                                                         auto c = b;
                                                         c.selectivity =
                                                             ow::Ogive::from_points(24, 29);
                                                         return c;
                                                     }()),
                                                     0.5)
                                         .yield));
    CHECK(s.size() == 12);
    CHECK_THROWS_AS(ow::isopleth(b, {}, fs), ow::InputError);
}
