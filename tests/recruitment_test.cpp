#include "otolithworks/recruitment.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Recruitment;
using ow::StockRecruit;

namespace {

void pairs(const StockRecruit& sr, double wobble, std::vector<double>& s, std::vector<double>& r) {
    const double e[] = {0.3, -0.2, 0.1, -0.4, 0.2, -0.1, 0.4, -0.3, 0.0, 0.1, -0.1, 0.0};
    int i = 0;
    for (double x :
         {20.0, 35.0, 50.0, 70.0, 90.0, 120.0, 150.0, 180.0, 220.0, 260.0, 300.0, 340.0}) {
        s.push_back(x);
        r.push_back(sr.recruits(x) * std::exp(wobble * e[i++]));
    }
}

}  // namespace

TEST_CASE("model names and curves", "[recruitment]") {
    CHECK(ow::parse_recruitment("Beverton Holt") == Recruitment::beverton_holt);
    CHECK(ow::parse_recruitment("BH") == Recruitment::beverton_holt);
    CHECK(ow::parse_recruitment("ricker") == Recruitment::ricker);
    CHECK(ow::parse_recruitment("hockey_stick") == Recruitment::hockey_stick);
    CHECK_THROWS_AS(ow::parse_recruitment("shepherd"), ow::InputError);
    CHECK(ow::to_string(Recruitment::hockey_stick) == "hockey stick");
    StockRecruit bh{Recruitment::beverton_holt, 10, 0.02};
    CHECK(bh.recruits(100) == Approx(1000.0 / 3));
    CHECK(bh.recruits(1e9) == Approx(500).epsilon(1e-6));
    StockRecruit rk{Recruitment::ricker, 10, 0.01};
    CHECK(rk.recruits(100) == Approx(1000 * std::exp(-1.0)));
    CHECK(rk.recruits(100) > rk.recruits(300));
    StockRecruit hs{Recruitment::hockey_stick, 5, 80};
    CHECK(hs.recruits(40) == 200);
    CHECK(hs.recruits(500) == 400);
    CHECK(hs.recruits(-1) == 0);
}

TEST_CASE("equilibria where the replacement line meets the curve", "[recruitment]") {
    StockRecruit bh{Recruitment::beverton_holt, 10, 0.02};
    double phi = 0.5;
    double r = bh.equilibrium_recruits(phi);
    CHECK(bh.recruits(phi * r) == Approx(r));
    CHECK(bh.equilibrium_ssb(phi) == Approx(phi * r));
    CHECK(bh.equilibrium_recruits(0.05) == 0);
    StockRecruit rk{Recruitment::ricker, 10, 0.01};
    double rr = rk.equilibrium_recruits(phi);
    CHECK(rk.recruits(phi * rr) == Approx(rr));
    StockRecruit hs{Recruitment::hockey_stick, 5, 80};
    CHECK(hs.equilibrium_recruits(0.5) == 400);
    CHECK(hs.equilibrium_recruits(0.1) == 0);
}

TEST_CASE("steepness round trips through the Beverton-Holt parameters", "[recruitment]") {
    for (double h : {0.5, 0.75, 0.95}) {
        auto sr = StockRecruit::beverton_holt_from(h, 1000, 0.8);
        CHECK(sr.equilibrium_recruits(0.8) == Approx(1000));
        CHECK(sr.steepness(0.8) == Approx(h));
    }
    CHECK_THROWS_AS(StockRecruit::beverton_holt_from(0.2, 1000, 0.8), ow::InputError);
    CHECK_THROWS_AS(StockRecruit::beverton_holt_from(0.7, 0, 0.8), ow::InputError);
    StockRecruit weak{Recruitment::beverton_holt, 1, 0.1};
    CHECK_THROWS_AS(weak.steepness(0.5), ow::EstimateError);
}

TEST_CASE("fits recover the curves that made the data", "[recruitment]") {
    for (auto model : {Recruitment::beverton_holt, Recruitment::ricker}) {
        StockRecruit truth{model, 8, 0.006};
        std::vector<double> s;
        std::vector<double> r;
        pairs(truth, 0, s, r);
        auto fit = ow::fit_recruitment(s, r, model);
        CHECK(fit.relation.a == Approx(8).epsilon(1e-4));
        CHECK(fit.relation.b == Approx(0.006).epsilon(1e-4));
        CHECK(fit.sigma == Approx(0).margin(1e-5));
    }
}

TEST_CASE("a hockey stick fit finds its break point", "[recruitment]") {
    StockRecruit truth{Recruitment::hockey_stick, 6, 100};
    std::vector<double> s;
    std::vector<double> r;
    pairs(truth, 0.1, s, r);
    auto fit = ow::fit_recruitment(s, r, Recruitment::hockey_stick);
    CHECK(fit.relation.b == Approx(100).epsilon(0.1));
    CHECK(fit.relation.a * fit.relation.b == Approx(600).epsilon(0.05));
}

TEST_CASE("residual spread and autocorrelation", "[recruitment]") {
    StockRecruit truth{Recruitment::beverton_holt, 8, 0.006};
    std::vector<double> s;
    std::vector<double> r;
    pairs(truth, 1, s, r);
    auto fit = ow::fit_recruitment(s, r, Recruitment::beverton_holt);
    CHECK(fit.residuals.size() == 12);
    CHECK(fit.sigma > 0.15);
    CHECK(fit.rho < 0);
    CHECK(ow::lognormal_mean_factor(fit.sigma) > 1);
    auto ricker = ow::fit_recruitment(s, r, Recruitment::ricker);
    CHECK(std::isfinite(ricker.aic()));
}

TEST_CASE("a flat recruitment drives Beverton-Holt to its ceiling", "[recruitment]") {
    std::vector<double> s{100, 120, 140, 160, 180, 200, 220};
    std::vector<double> r{5000, 5400, 4700, 5100, 4900, 5300, 5000};
    auto fit = ow::fit_recruitment(s, r, Recruitment::beverton_holt);
    CHECK(fit.flat);
    CHECK(fit.relation.a / fit.relation.b == Approx(5050).epsilon(0.02));
    StockRecruit truth{Recruitment::beverton_holt, 8, 0.006};
    std::vector<double> ps;
    std::vector<double> pr;
    pairs(truth, 0, ps, pr);
    CHECK_FALSE(ow::fit_recruitment(ps, pr, Recruitment::beverton_holt).flat);
}

TEST_CASE("fits refuse too little or impossible data", "[recruitment]") {
    std::vector<double> two{10, 20};
    CHECK_THROWS_AS(ow::fit_recruitment(two, two, Recruitment::ricker), ow::EstimateError);
    std::vector<double> s{10, 20, 30};
    std::vector<double> r{100, 0, 120};
    CHECK_THROWS_AS(ow::fit_recruitment(s, r, Recruitment::ricker), ow::InputError);
}
