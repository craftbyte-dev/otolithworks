#include "otolithworks/tagging.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Growth;
using ow::GrowthModel;
using ow::Recapture;

namespace {

std::vector<Recapture> returns(const Growth& g, double scatter) {
    std::vector<Recapture> out;
    const double wobble[] = {0.5, -0.5, 0.0, 1.0, -1.0, 0.25};
    int i = 0;
    for (double released : {22.0, 28.0, 31.0, 36.0, 40.0, 44.0, 49.0, 53.0}) {
        for (double years : {0.5, 1.2, 2.5}) {
            double grown = g.increment(released, years) + scatter * wobble[i++ % 6];
            out.push_back({released, released + grown, years});
        }
    }
    return out;
}

}  // namespace

TEST_CASE("Fabens's method recovers Linf and K from increments alone", "[tagging]") {
    Growth truth{GrowthModel::von_bertalanffy, 68, 0.25, 0};
    auto fish = returns(truth, 0);
    auto fit = ow::fit_fabens(fish);
    CHECK(fit.growth.linf == Approx(68).epsilon(1e-4));
    CHECK(fit.growth.k == Approx(0.25).epsilon(1e-4));
    CHECK(fit.n == fish.size());
    CHECK(fit.sigma == Approx(0).margin(1e-3));
}

TEST_CASE("Fabens's fit with scatter carries standard errors", "[tagging]") {
    Growth truth{GrowthModel::von_bertalanffy, 68, 0.25, 0};
    auto fit = ow::fit_fabens(returns(truth, 1.0));
    CHECK(fit.growth.linf == Approx(68).epsilon(0.03));
    CHECK(fit.growth.k == Approx(0.25).epsilon(0.08));
    CHECK(fit.se_linf > 0);
    CHECK(fit.se_k > 0);
    CHECK(fit.sigma > 0.3);
}

TEST_CASE("Gulland and Holt's line gives rough estimates", "[tagging]") {
    Growth truth{GrowthModel::von_bertalanffy, 68, 0.25, 0};
    auto g = ow::gulland_holt(returns(truth, 0));
    // The plot uses mean length over the time at liberty, so it is only approximate.
    CHECK(g.linf == Approx(68).epsilon(0.05));
    CHECK(g.k == Approx(0.25).epsilon(0.2));
    CHECK(g.line.slope < 0);
}

TEST_CASE("increments that do not fall with length are refused", "[tagging]") {
    std::vector<Recapture> fish{{20, 25, 1}, {30, 36, 1}, {40, 47, 1}};
    CHECK_THROWS_AS(ow::gulland_holt(fish), ow::EstimateError);
    std::vector<Recapture> two{{20, 25, 1}, {30, 33, 1}};
    CHECK_THROWS_AS(ow::fit_fabens(two), ow::EstimateError);
    std::vector<Recapture> instant{{20, 25, 1}, {30, 33, 0}, {40, 41, 1}};
    CHECK_THROWS_AS(ow::fit_fabens(instant), ow::InputError);
}

TEST_CASE("the screen finds shrinking fish and quick returns", "[tagging]") {
    std::vector<Recapture> fish{{30, 34, 1}, {40, 38.5, 0.9}, {35, 34.8, 0.05}, {33, 37, 2}};
    auto s = ow::screen(fish, 1.0, 0.1);
    REQUIRE(s.shrank.size() == 1);
    CHECK(s.shrank[0] == 1);
    REQUIRE(s.too_soon.size() == 1);
    CHECK(s.too_soon[0] == 2);
}
