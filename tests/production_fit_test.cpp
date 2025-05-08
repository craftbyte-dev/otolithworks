#include "otolithworks/production_fit.hpp"

#include <cmath>
#include <limits>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Production;
using ow::ProductionModel;

namespace {

/// A fishery that develops, overfishes and then eases off, which is what lets r and K be
/// told apart: a one way trip in catch rates is not enough.
std::vector<double> catches() {
    return {200, 400, 700, 1000, 1300, 1500, 1500, 1400, 1200,
            900, 700, 600, 600,  650,  700,  750,  800,  800};
}

std::vector<double> index_for(const ProductionModel& m, double q, double noise) {
    auto c = catches();
    auto b = m.project(m.k, c);
    std::vector<double> idx;
    for (std::size_t i = 0; i < c.size(); ++i) {
        double wobble = noise * ((static_cast<int>(i) * 5 % 7) - 3) / 3.0;
        idx.push_back(q * b[i] * std::exp(wobble));
    }
    return idx;
}

}  // namespace

TEST_CASE("an exact index gives back the model", "[production-fit]") {
    ProductionModel truth{Production::schaefer, 0.45, 12000, 1};
    auto c = catches();
    auto fit = ow::fit_production(c, index_for(truth, 0.0004, 0), ow::ProductionOptions{});
    CHECK(fit.model.r == Approx(0.45).epsilon(1e-3));
    CHECK(fit.model.k == Approx(12000).epsilon(1e-3));
    CHECK(fit.q == Approx(0.0004).epsilon(1e-3));
    CHECK(fit.sigma == Approx(0).margin(1e-4));
    CHECK(fit.biomass.size() == c.size() + 1);
    CHECK(fit.crashed == 0);
    CHECK(fit.model.msy() == Approx(0.45 * 12000 / 4).epsilon(1e-3));
    auto b = fit.b_ratio();
    CHECK(b.front() == Approx(2).epsilon(1e-3));
    auto f = fit.f_ratio(c);
    CHECK(f.size() == c.size());
    CHECK(f[6] > f[0]);
}

TEST_CASE("a free starting depletion is estimated", "[production-fit]") {
    ProductionModel truth{Production::schaefer, 0.45, 12000, 1};
    auto c = catches();
    auto b = truth.project(0.7 * 12000, c);
    std::vector<double> idx;
    for (std::size_t i = 0; i < c.size(); ++i) {
        idx.push_back(0.0004 * b[i]);
    }
    ow::ProductionOptions o;
    o.depletion = std::nullopt;
    auto fit = ow::fit_production(c, idx, o);
    CHECK(fit.depletion == Approx(0.7).epsilon(0.02));
    CHECK(fit.model.k == Approx(12000).epsilon(0.03));
}

TEST_CASE("gaps in the index and noise", "[production-fit]") {
    ProductionModel truth{Production::fox, 0.3, 15000, 1};
    auto c = catches();
    auto idx = index_for(truth, 0.001, 0.08);
    idx[3] = std::numeric_limits<double>::quiet_NaN();
    idx[9] = std::numeric_limits<double>::quiet_NaN();
    ow::ProductionOptions o;
    o.model = Production::fox;
    auto fit = ow::fit_production(c, idx, o);
    CHECK(fit.n == c.size() - 2);
    CHECK(std::isnan(fit.residuals[3]));
    CHECK(fit.sigma > 0.02);
    CHECK(fit.model.k == Approx(15000).epsilon(0.25));
    CHECK(std::isfinite(fit.aic(3)));
}

TEST_CASE("fits refuse what cannot be fitted", "[production-fit]") {
    auto c = catches();
    std::vector<double> few(c.size(), std::numeric_limits<double>::quiet_NaN());
    few[0] = 1;
    few[1] = 1;
    few[2] = 1;
    CHECK_THROWS_AS(ow::fit_production(c, few, {}), ow::EstimateError);
    std::vector<double> zero(c.size(), 1);
    zero[4] = 0;
    CHECK_THROWS_AS(ow::fit_production(c, zero, {}), ow::InputError);
    std::vector<double> short_index{1, 2, 3};
    CHECK_THROWS_AS(ow::fit_production(c, short_index, {}), ow::InputError);
    ow::ProductionOptions o;
    o.depletion = 2;
    std::vector<double> ones(c.size(), 1);
    CHECK_THROWS_AS(ow::fit_production(c, ones, o), ow::InputError);
}
