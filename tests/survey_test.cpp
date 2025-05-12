#include "otolithworks/survey.hpp"

#include <cmath>
#include <map>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Tow;

namespace {

std::vector<Tow> tows() {
    return {{"shallow", 10, {}}, {"shallow", 14, {}}, {"shallow", 12, {}}, {"deep", 40, {}},
            {"deep", 60, {}},    {"deep", 50, {}},    {"deep", 70, {}}};
}

std::map<std::string, double> areas() {
    return {{"shallow", 300}, {"deep", 100}};
}

}  // namespace

TEST_CASE("the stratified mean weights strata by area", "[survey]") {
    auto s = ow::stratified_mean(tows(), areas());
    REQUIRE(s.strata.size() == 2);
    // Shallow: mean 12, variance 4, area share 0.75. Deep: mean 55, variance 166.67, 0.25.
    CHECK(s.mean == Approx(0.75 * 12 + 0.25 * 55));
    double var = 0.75 * 0.75 * 4 / 3 + 0.25 * 0.25 * (500.0 / 3) / 4;
    CHECK(s.se == Approx(std::sqrt(var)));
    CHECK(s.cv() == Approx(std::sqrt(var) / s.mean));
    CHECK(s.df > 2);
    CHECK(s.df < 5);
    auto [lo, hi] = s.interval(0.95);
    CHECK(lo < s.mean);
    CHECK(hi > s.mean);
}

TEST_CASE("Satterthwaite's degrees of freedom", "[survey]") {
    auto s = ow::stratified_mean(tows(), areas());
    double g1 = 0.75 * 0.75 / 3 * 4;
    double g2 = 0.25 * 0.25 / 4 * (500.0 / 3);
    double df = (g1 + g2) * (g1 + g2) / (g1 * g1 / 2 + g2 * g2 / 3);
    CHECK(s.df == Approx(df));
}

TEST_CASE("swept areas turn catches into densities and a total", "[survey]") {
    std::vector<Tow> t;
    for (const auto& x : tows()) {
        t.push_back({x.stratum, x.catch_value, 0.05});
    }
    auto s = ow::stratified_mean(t, areas());
    CHECK(s.mean == Approx((0.75 * 12 + 0.25 * 55) / 0.05));
    CHECK(s.total() == Approx(s.mean * 400));
    CHECK(s.total(0.5) == Approx(2 * s.total()));
    CHECK_THROWS_AS(s.total(0), ow::InputError);
}

TEST_CASE("survey input that cannot be used", "[survey]") {
    auto t = tows();
    t.push_back({"canyon", 3, {}});
    CHECK_THROWS_AS(ow::stratified_mean(t, areas()), ow::InputError);
    auto lone = tows();
    lone.push_back({"canyon", 3, {}});
    auto with_canyon = areas();
    with_canyon["canyon"] = 50;
    CHECK_THROWS_AS(ow::stratified_mean(lone, with_canyon), ow::EstimateError);
    auto mixed = tows();
    mixed[0].swept = 0.05;
    CHECK_THROWS_AS(ow::stratified_mean(mixed, areas()), ow::InputError);
    auto bad_area = areas();
    bad_area["deep"] = 0;
    CHECK_THROWS_AS(ow::stratified_mean(tows(), bad_area), ow::InputError);
    CHECK_THROWS_AS(ow::stratified_mean({}, areas()), ow::EstimateError);
}

TEST_CASE("Neyman allocation sends tows where the variance is", "[survey]") {
    auto s = ow::stratified_mean(tows(), areas());
    auto n = ow::allocate(s, 30);
    CHECK(n["shallow"] + n["deep"] == 30);
    // area x sd: shallow 300 x 2 = 600, deep 100 x 12.9 = 1291.
    CHECK(n["deep"] > n["shallow"]);
    auto p = ow::allocate(s, 30, false);
    CHECK(p["shallow"] + p["deep"] == 30);
    CHECK(p["shallow"] > p["deep"]);
    CHECK(p["shallow"] == 21);
    CHECK(p["deep"] == 9);
    CHECK_THROWS_AS(ow::allocate(s, 3), ow::InputError);
}
