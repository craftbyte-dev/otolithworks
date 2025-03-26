#include "otolithworks/back_calculation.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::BackCalculation;
using ow::OtolithFish;

namespace {

/// Fish whose otoliths grow as R = 0.05 (L - 2) mm, so a fish of 2 cm has no otolith yet
/// and every method that respects the intercept should agree.
std::vector<OtolithFish> sample() {
    auto radius = [](double l) { return 0.05 * (l - 2); };
    std::vector<OtolithFish> out;
    out.push_back({22, radius(22), {radius(12)}});
    out.push_back({30, radius(30), {radius(13), radius(22)}});
    out.push_back({36, radius(36), {radius(12), radius(21), radius(29)}});
    out.push_back({40, radius(40), {radius(11), radius(20), radius(28), radius(35)}});
    return out;
}

}  // namespace

TEST_CASE("back-calculation names are read loosely", "[back-calculation]") {
    CHECK(ow::parse_back_calculation("Fraser Lee") == BackCalculation::fraser_lee);
    CHECK(ow::parse_back_calculation("dahl_lea") == BackCalculation::dahl_lea);
    CHECK(ow::parse_back_calculation("SPH") == BackCalculation::scale_proportional);
    CHECK(ow::parse_back_calculation("bph") == BackCalculation::body_proportional);
    CHECK(ow::parse_back_calculation("biological intercept") ==
          BackCalculation::biological_intercept);
    CHECK_THROWS_AS(ow::parse_back_calculation("lea"), ow::InputError);
    CHECK(ow::to_string(BackCalculation::fraser_lee) == "Fraser-Lee");
}

TEST_CASE("the body to otolith relation is fitted both ways", "[back-calculation]") {
    auto fish = sample();
    auto rel = ow::relate(fish);
    CHECK(rel.length_on_radius.slope == Approx(20));
    CHECK(rel.length_on_radius.intercept == Approx(2));
    CHECK(rel.radius_on_length.slope == Approx(0.05));
    CHECK(rel.radius_on_length.intercept == Approx(-0.1));
    std::vector<OtolithFish> two(fish.begin(), fish.begin() + 2);
    CHECK_THROWS_AS(ow::relate(two), ow::EstimateError);
}

TEST_CASE("methods that respect the intercept recover the true lengths", "[back-calculation]") {
    auto fish = sample();
    auto rel = ow::relate(fish);
    for (auto m : {BackCalculation::fraser_lee, BackCalculation::scale_proportional,
                   BackCalculation::body_proportional}) {
        auto l = ow::back_calculate(fish[3], m, rel);
        REQUIRE(l.size() == 4);
        CHECK(l[0] == Approx(11));
        CHECK(l[1] == Approx(20));
        CHECK(l[3] == Approx(35));
    }
    auto bi =
        ow::back_calculate(fish[3], BackCalculation::biological_intercept, rel, ow::Hatching{2, 0});
    CHECK(bi[0] == Approx(11));
}

TEST_CASE("direct proportion underestimates when the otolith starts late", "[back-calculation]") {
    auto fish = sample();
    auto rel = ow::relate(fish);
    auto l = ow::back_calculate(fish[3], BackCalculation::dahl_lea, rel);
    // R1 = 0.45, Rc = 1.9: 40 x 0.45 / 1.9 = 9.47 against a true 11.
    CHECK(l[0] == Approx(40 * 0.45 / 1.9));
    CHECK(l[0] < 11);
}

TEST_CASE("radii must make sense", "[back-calculation]") {
    auto rel = ow::relate(sample());
    OtolithFish backwards{30, 1.4, {0.8, 0.6}};
    CHECK_THROWS_AS(ow::back_calculate(backwards, BackCalculation::dahl_lea, rel), ow::InputError);
    OtolithFish outside{30, 1.4, {0.8, 1.5}};
    CHECK_THROWS_AS(ow::back_calculate(outside, BackCalculation::dahl_lea, rel), ow::InputError);
    OtolithFish no_radius{30, 0, {}};
    CHECK_THROWS_AS(ow::back_calculate(no_radius, BackCalculation::dahl_lea, rel), ow::InputError);
    OtolithFish tiny{30, 0.1, {0.05}};
    CHECK_THROWS_AS(
        ow::back_calculate(tiny, BackCalculation::biological_intercept, rel, ow::Hatching{1, 0.2}),
        ow::InputError);
}

TEST_CASE("the table shows mean lengths by age at capture", "[back-calculation]") {
    auto fish = sample();
    auto rel = ow::relate(fish);
    auto t = ow::back_calculation_table(fish, BackCalculation::fraser_lee, rel);
    REQUIRE(t.size() == 4);
    CHECK(t[0].age == 1);
    CHECK(t[0].means.size() == 1);
    CHECK(t[0].means[0] == Approx(12));
    CHECK(t[3].means[2] == Approx(28));
    // Annulus 1 lengths 12, 13, 12, 11 do not fall steadily.
    CHECK_FALSE(ow::shows_lee(t, 1));
}

TEST_CASE("Lee's phenomenon is a steady fall at the first annulus", "[back-calculation]") {
    std::vector<ow::BackCalculationRow> rows{
        {1, 10, {14}}, {2, 8, {13, 22}}, {3, 5, {12.5, 21, 28}}, {4, 1, {15, 22, 29, 34}}};
    CHECK(ow::shows_lee(rows, 3));
    CHECK_FALSE(ow::shows_lee(rows, 1));
    CHECK_FALSE(ow::shows_lee(rows, 6));
}
