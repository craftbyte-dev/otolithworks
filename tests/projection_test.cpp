#include "otolithworks/projection.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::HarvestRule;
using ow::RuleKind;

namespace {

ow::ProjectionSetup whiting() {
    ow::Biology b;
    b.growth = ow::Growth{ow::GrowthModel::von_bertalanffy, 45, 0.3, -0.3};
    b.length_weight.a = 0.006;
    b.length_weight.b = 3.1;
    b.maturity = ow::Ogive::from_points(22, 27);
    b.selectivity = ow::Ogive::from_points(25, 30);
    b.m = 0.2;
    b.last_age = 10;
    ow::ProjectionSetup p;
    p.schedule = ow::schedule(b);
    double phi0 = ow::per_recruit(p.schedule, 0).ssb;
    p.recruitment = ow::StockRecruit::beverton_holt_from(0.75, 10000, phi0);
    p.first_year = 2025;
    p.years = 60;
    return p;
}

/// Numbers at age in equilibrium under F, so a projection at that F should stay put.
std::vector<double> equilibrium_numbers(const ow::ProjectionSetup& p, double f) {
    double r = ow::equilibrium(p.schedule, p.recruitment, f).recruits;
    const auto& s = p.schedule;
    std::vector<double> n;
    double x = r;
    for (std::size_t i = 0; i < s.size(); ++i) {
        double z = f * s.selectivity[i] + s.m[i];
        bool plus = s.plus_group && i + 1 == s.size();
        n.push_back(plus ? x / (1 - std::exp(-z)) : x);
        x *= std::exp(-z);
    }
    return n;
}

}  // namespace

TEST_CASE("rule names", "[projection]") {
    CHECK(ow::parse_rule("ICES") == RuleKind::ices);
    CHECK(ow::parse_rule("40-10") == RuleKind::forty_ten);
    CHECK(ow::parse_rule("constant catch") == RuleKind::constant_catch);
    CHECK(ow::parse_rule("constant_f") == RuleKind::constant_f);
    CHECK_THROWS_AS(ow::parse_rule("hope"), ow::InputError);
    CHECK(ow::to_string(RuleKind::ices) == "ICES advice rule");
}

TEST_CASE("the rules' F at a spawning stock", "[projection]") {
    HarvestRule ices{RuleKind::ices, 0.3, 0, 1000};
    CHECK(ices.f_for(2000) == 0.3);
    CHECK(ices.f_for(500) == Approx(0.15));
    HarvestRule ft{RuleKind::forty_ten, 0.3, 0, 0, 10000};
    CHECK(ft.f_for(5000) == 0.3);
    CHECK(ft.f_for(1000) == 0);
    CHECK(ft.f_for(2500) == Approx(0.15));
    HarvestRule broken{RuleKind::ices, 0.3};
    CHECK_THROWS_AS(broken.f_for(100), ow::InputError);
}

TEST_CASE("a stock in equilibrium stays there under its F", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.3);
    auto e = ow::equilibrium(p.schedule, p.recruitment, 0.3);
    auto years = ow::project(p, HarvestRule{RuleKind::constant_f, 0.3});
    REQUIRE(years.size() == 60);
    CHECK(years.front().year == 2025);
    CHECK(years.front().ssb == Approx(e.ssb).epsilon(1e-9));
    CHECK(years.back().ssb == Approx(e.ssb).epsilon(1e-9));
    CHECK(years.back().yield == Approx(e.yield).epsilon(1e-9));
    CHECK(years[10].f == 0.3);
}

TEST_CASE("a depleted stock recovers when fishing eases", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.8);
    auto years = ow::project(p, HarvestRule{RuleKind::constant_f, 0.2});
    auto target = ow::equilibrium(p.schedule, p.recruitment, 0.2);
    CHECK(years.front().ssb < 0.5 * target.ssb);
    CHECK(years.back().ssb == Approx(target.ssb).epsilon(1e-3));
}

TEST_CASE("the ICES rule cuts F below Btrigger", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.8);
    auto msy = ow::msy(p.schedule, p.recruitment);
    HarvestRule rule{RuleKind::ices, msy.f_msy, 0, 0.5 * msy.b_msy};
    auto years = ow::project(p, rule);
    CHECK(years.front().f < msy.f_msy);
    CHECK(years.back().f == Approx(msy.f_msy));
}

TEST_CASE("a constant catch is met while the stock can give it", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.3);
    double e = ow::equilibrium(p.schedule, p.recruitment, 0.3).yield;
    HarvestRule modest{RuleKind::constant_catch, 0, 0.8 * e};
    auto years = ow::project(p, modest);
    CHECK(years.front().yield == Approx(0.8 * e).epsilon(1e-9));
    CHECK(years.back().yield == Approx(0.8 * e).epsilon(1e-6));
    HarvestRule greedy{RuleKind::constant_catch, 0, 5 * e};
    greedy.f_cap = 2;
    auto crash = ow::project(p, greedy);
    CHECK(crash.back().f == 2);
    CHECK(crash.back().yield < 5 * e);
}

TEST_CASE("a limit on catch change slows the response", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.3);
    double e = ow::equilibrium(p.schedule, p.recruitment, 0.3).yield;
    p.last_catch = e;
    HarvestRule jump{RuleKind::constant_f, 0.8};
    jump.max_change = 0.2;
    auto years = ow::project(p, jump);
    CHECK(years.front().yield == Approx(1.2 * e).epsilon(1e-6));
    CHECK(years.front().f < 0.8);
    CHECK(years[1].yield <= 1.2 * years[0].yield * (1 + 1e-9));
}

TEST_CASE("recruitment varies with a seeded generator", "[projection]") {
    auto p = whiting();
    p.start = equilibrium_numbers(p, 0.3);
    p.recruitment_sigma = 0.6;
    ow::Random a(5);
    ow::Random b(5);
    auto one = ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}, &a);
    auto two = ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}, &b);
    CHECK(one[20].recruits == two[20].recruits);
    CHECK(one[20].recruits != one[21].recruits);
    CHECK_THROWS_AS(ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}), ow::InputError);
    p.start.pop_back();
    CHECK_THROWS_AS(ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}, &a), ow::InputError);
}

TEST_CASE("many projections give percentiles and a risk", "[projection]") {
    auto p = whiting();
    p.years = 20;
    p.start = equilibrium_numbers(p, 0.3);
    auto msy = ow::msy(p.schedule, p.recruitment);
    double blim = 0.3 * msy.b_msy;
    auto fixed = ow::project_many(p, HarvestRule{RuleKind::constant_f, 0.3}, 5, blim, 1);
    CHECK(fixed.replicates == 5);
    CHECK(fixed.years.size() == 20);
    CHECK(fixed.ssb[10][0] == Approx(fixed.ssb[10][4]));
    p.recruitment_sigma = 0.7;
    auto light = ow::project_many(p, HarvestRule{RuleKind::constant_f, 0.2}, 300, blim, 3);
    auto heavy = ow::project_many(p, HarvestRule{RuleKind::constant_f, 0.9}, 300, blim, 3);
    CHECK(light.ssb[15][0] < light.ssb[15][2]);
    CHECK(light.ssb[15][2] < light.ssb[15][4]);
    CHECK(heavy.max_risk > light.max_risk);
    CHECK(heavy.max_risk > 0.3);
    CHECK(light.risk.size() == 20);
    auto again = ow::project_many(p, HarvestRule{RuleKind::constant_f, 0.2}, 300, blim, 3);
    CHECK(again.ssb[15][2] == light.ssb[15][2]);
    CHECK_THROWS_AS(ow::project_many(p, HarvestRule{RuleKind::constant_f, 0.2}, 0, blim, 3),
                    ow::InputError);
}

TEST_CASE("autocorrelated recruitment comes in runs", "[projection]") {
    auto p = whiting();
    p.years = 400;
    p.start = equilibrium_numbers(p, 0.3);
    p.recruitment_sigma = 0.5;
    auto lag_one = [&](double rho) {
        p.recruitment_rho = rho;
        ow::Random r(8);
        auto run = ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}, &r);
        std::vector<double> logs;
        for (std::size_t i = 1; i < run.size(); ++i) {
            logs.push_back(std::log(run[i].recruits));
        }
        double mean = 0;
        for (double v : logs) {
            mean += v / static_cast<double>(logs.size());
        }
        double num = 0;
        double den = 0;
        for (std::size_t i = 0; i < logs.size(); ++i) {
            den += (logs[i] - mean) * (logs[i] - mean);
            if (i > 0) {
                num += (logs[i] - mean) * (logs[i - 1] - mean);
            }
        }
        return num / den;
    };
    CHECK(lag_one(0.8) > lag_one(0) + 0.4);
    p.recruitment_rho = 1;
    ow::Random r(1);
    CHECK_THROWS_AS(ow::project(p, HarvestRule{RuleKind::constant_f, 0.3}, &r), ow::InputError);
}
