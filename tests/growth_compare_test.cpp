#include "otolithworks/growth_compare.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Growth;
using ow::GrowthGroup;
using ow::GrowthModel;

namespace {

GrowthGroup group(const std::string& name, const Growth& g, double scatter, int shift) {
    GrowthGroup out{name, {}, {}};
    const double wobble[] = {-1.0, 0.4, 0.0, -0.6, 1.2};
    for (int a = 1; a <= 10; ++a) {
        for (int i = 0; i < 5; ++i) {
            out.ages.push_back(a + 0.3);
            out.lengths.push_back(g.length(a + 0.3) + scatter * wobble[(i + shift) % 5]);
        }
    }
    return out;
}

}  // namespace

TEST_CASE("groups that grow alike pass every test", "[growth-compare]") {
    Growth g{GrowthModel::von_bertalanffy, 60, 0.25, -0.5};
    std::vector<GrowthGroup> groups{group("female", g, 1.5, 0), group("male", g, 1.5, 2)};
    auto c = ow::compare_growth(groups);
    REQUIRE(c.hypotheses.size() == 4);
    CHECK(c.hypotheses[0].name == "all parameters equal");
    CHECK(c.hypotheses[0].df == 3);
    CHECK(c.hypotheses[1].df == 1);
    for (const auto& h : c.hypotheses) {
        INFO(h.name);
        CHECK(h.rss >= c.rss);
        CHECK(h.p > 0.05);
    }
}

TEST_CASE("a larger Linf in one sex is found", "[growth-compare]") {
    Growth female{GrowthModel::von_bertalanffy, 68, 0.25, -0.5};
    Growth male{GrowthModel::von_bertalanffy, 58, 0.25, -0.5};
    std::vector<GrowthGroup> groups{group("female", female, 1.5, 0), group("male", male, 1.5, 2)};
    auto c = ow::compare_growth(groups);
    CHECK(c.fits[0].growth.linf == Approx(68).epsilon(0.03));
    CHECK(c.fits[1].growth.linf == Approx(58).epsilon(0.03));
    CHECK(c.hypotheses[0].p < 0.001);
    CHECK(c.hypotheses[1].p < 0.001);
    // K and t0 are the same in both, so holding either common costs little.
    CHECK(c.hypotheses[2].p > 0.01);
    CHECK(c.hypotheses[3].p > 0.01);
    CHECK(c.hypotheses[1].chi_square == Approx(100 * std::log(c.hypotheses[1].rss / c.rss)));
}

TEST_CASE("a comparison needs two groups that can be fitted", "[growth-compare]") {
    Growth g{GrowthModel::von_bertalanffy, 60, 0.25, -0.5};
    std::vector<GrowthGroup> one{group("all", g, 1, 0)};
    CHECK_THROWS_AS(ow::compare_growth(one), ow::EstimateError);
    GrowthGroup tiny{"tiny", {1, 2}, {20, 30}};
    std::vector<GrowthGroup> pair{group("all", g, 1, 0), tiny};
    CHECK_THROWS_AS(ow::compare_growth(pair), ow::EstimateError);
}
