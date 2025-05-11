#include "otolithworks/cpue.hpp"

#include <cmath>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::CpueRecord;

namespace {

/// A fleet whose abundance halves over five years while it shifts from a weak vessel to a
/// strong one, so raw catch rates hide most of the decline.
std::vector<CpueRecord> logbook(double noise) {
    const double abundance[] = {1.0, 0.85, 0.7, 0.6, 0.5};
    const double power[] = {1.0, 2.0, 3.0};
    const char* vessels[] = {"Morning Star", "Kittiwake", "Northern Light"};
    std::vector<CpueRecord> out;
    int k = 0;
    for (int y = 0; y < 5; ++y) {
        for (int v = 0; v < 3; ++v) {
            // Trips by the strong vessels grow with the years.
            int trips = v == 0 ? 6 - y : 1 + y * v;
            for (int t = 0; t < trips; ++t) {
                double wobble = noise * (((k++ * 7) % 5) - 2) / 2.0;
                double rate = 10 * abundance[y] * power[v] * std::exp(wobble);
                std::string month = t % 2 == 0 ? "spring" : "autumn";
                out.push_back({2018 + y, {vessels[v], month}, rate * 8, 8});
            }
        }
    }
    return out;
}

}  // namespace

TEST_CASE("standardisation removes the change of fleet", "[cpue]") {
    auto records = logbook(0);
    auto idx = ow::standardise(records, {"vessel", "month"});
    REQUIRE(idx.years.size() == 5);
    CHECK(idx.years.front() == 2018);
    double mean = (1.0 + 0.85 + 0.7 + 0.6 + 0.5) / 5;
    CHECK(idx.standardised[0] == Approx(1.0 / mean).epsilon(1e-9));
    CHECK(idx.standardised[4] == Approx(0.5 / mean).epsilon(1e-9));
    // The raw rate falls by much less than half.
    CHECK(idx.nominal[4] / idx.nominal[0] > 0.8);
    CHECK(idx.sigma == Approx(0).margin(1e-9));
    CHECK(idx.r_squared == Approx(1));
    CHECK(idx.zeros == 0);
}

TEST_CASE("factor effects are against the first level", "[cpue]") {
    auto idx = ow::standardise(logbook(0), {"vessel", "month"});
    REQUIRE(idx.effects.size() == 5);
    CHECK(idx.effects[0].level == "Morning Star");
    CHECK(idx.effects[0].coefficient == 0);
    CHECK(idx.effects[1].level == "Kittiwake");
    CHECK(idx.effects[1].coefficient == Approx(std::log(2.0)));
    CHECK(idx.effects[2].coefficient == Approx(std::log(3.0)));
    CHECK(idx.effects[4].factor == "month");
    CHECK(idx.effects[4].coefficient == Approx(0).margin(1e-9));
}

TEST_CASE("scatter gives standard errors and CVs", "[cpue]") {
    auto idx = ow::standardise(logbook(0.3), {"vessel", "month"});
    CHECK(idx.sigma > 0.1);
    CHECK(idx.r_squared < 1);
    for (std::size_t i = 0; i < idx.years.size(); ++i) {
        CHECK(idx.se_log[i] > 0);
        CHECK(idx.cv[i] > 0);
    }
    double sum = 0;
    for (double v : idx.standardised) {
        sum += v;
    }
    CHECK(sum / 5 == Approx(1));
}

TEST_CASE("records that caught nothing are counted and left out", "[cpue]") {
    auto records = logbook(0);
    records[3].catch_weight = 0;
    records[20].catch_weight = 0;
    auto idx = ow::standardise(records, {"vessel", "month"});
    CHECK(idx.zeros == 2);
    CHECK(idx.records == records.size() - 2);
    CHECK(idx.positive_share[0] < 1);
}

TEST_CASE("standardisations that cannot be fitted", "[cpue]") {
    std::vector<CpueRecord> one_year{{2020, {"a"}, 10, 1}, {2020, {"b"}, 12, 1}};
    CHECK_THROWS_AS(ow::standardise(one_year, {"vessel"}), ow::EstimateError);
    // Each vessel fished in only one year: vessel and year cannot be told apart.
    std::vector<CpueRecord> confounded{
        {2020, {"a"}, 10, 1}, {2020, {"a"}, 11, 1}, {2021, {"b"}, 12, 1}, {2021, {"b"}, 13, 1}};
    CHECK_THROWS_AS(ow::standardise(confounded, {"vessel"}), ow::EstimateError);
    std::vector<CpueRecord> no_effort{{2020, {"a"}, 10, 0}};
    CHECK_THROWS_AS(ow::standardise(no_effort, {"vessel"}), ow::InputError);
    std::vector<CpueRecord> mismatched{{2020, {"a", "spring"}, 10, 1}};
    CHECK_THROWS_AS(ow::standardise(mismatched, {"vessel"}), ow::InputError);
}

TEST_CASE("the delta model counts the empty hauls", "[cpue]") {
    auto records = logbook(0);
    // A few hauls catch nothing in the early years, and a third of them in the last two.
    for (std::size_t i = 0; i < records.size(); ++i) {
        bool empty = records[i].year >= 2021 ? i % 3 == 0 : i % 9 == 0;
        if (empty) {
            records[i].catch_weight = 0;
        }
    }
    auto plain = ow::standardise(records, {"vessel", "month"});
    auto delta = ow::standardise(records, {"vessel", "month"}, true);
    REQUIRE(delta.presence.size() == 5);
    CHECK(plain.presence.empty());
    CHECK(delta.presence[0] > delta.presence[4]);
    CHECK(delta.presence[4] < 0.8);
    CHECK(delta.presence[4] == Approx(delta.positive_share[4]));
    CHECK(delta.standardised[4] / delta.standardised[0] <
          plain.standardised[4] / plain.standardised[0]);
}

TEST_CASE("the delta model without empty hauls changes nothing", "[cpue]") {
    auto records = logbook(0.2);
    auto plain = ow::standardise(records, {"vessel", "month"});
    auto delta = ow::standardise(records, {"vessel", "month"}, true);
    for (std::size_t i = 0; i < plain.years.size(); ++i) {
        CHECK(delta.standardised[i] == Approx(plain.standardised[i]));
        CHECK(delta.presence[i] == 1);
    }
}
