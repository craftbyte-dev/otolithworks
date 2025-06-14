#include "otolithworks/consistency.hpp"

#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeMatrix;

namespace {

/// A survey of cohorts that vary tenfold in strength, each dying at Z = 0.6, seen with
/// lognormal noise of the given size in a fixed pattern.
AgeMatrix survey(double noise, bool plus) {
    AgeMatrix s(2000, 1, 12, 6, plus);
    for (int y = 2000; y <= 2011; ++y) {
        for (int a = 1; a <= 6; ++a) {
            int cohort = y - a;
            double strength = std::exp(2.3 * std::sin(1.7 * cohort));
            double wobble = noise * std::sin(3.1 * y + 7.3 * a);
            s.at(y, a) = 100 * strength * std::exp(-0.6 * (a - 1) + wobble);
        }
    }
    return s;
}

}  // namespace

TEST_CASE("an exact survey tracks its cohorts perfectly", "[consistency]") {
    auto pairs = ow::internal_consistency(survey(0, false));
    REQUIRE(pairs.size() == 5);
    CHECK(pairs.front().age == 1);
    CHECK(pairs.front().cohorts == 11);
    for (const auto& p : pairs) {
        CHECK(p.r == Approx(1));
        CHECK(p.slope == Approx(1));
    }
    CHECK(ow::mean_consistency(pairs) == Approx(1));
}

TEST_CASE("noise weakens the correlations", "[consistency]") {
    auto good = ow::mean_consistency(ow::internal_consistency(survey(0.2, false)));
    auto poor = ow::mean_consistency(ow::internal_consistency(survey(1.5, false)));
    CHECK(good > 0.9);
    CHECK(poor < good);
    CHECK(poor < 0.8);
}

TEST_CASE("the plus group and empty cells are left out", "[consistency]") {
    auto s = survey(0, true);
    CHECK(ow::internal_consistency(s).size() == 4);
    s.at(2003, 2) = 0;
    auto pairs = ow::internal_consistency(s);
    CHECK(pairs[0].cohorts == 10);
    CHECK(pairs[1].cohorts == 10);
}

TEST_CASE("a survey too short to judge", "[consistency]") {
    AgeMatrix s(2000, 1, 3, 3, false, 5);
    CHECK_THROWS_AS(ow::internal_consistency(s), ow::EstimateError);
    auto pairs = ow::internal_consistency(survey(0.2, false));
    CHECK_THROWS_AS(ow::mean_consistency(pairs, 50), ow::EstimateError);
}
