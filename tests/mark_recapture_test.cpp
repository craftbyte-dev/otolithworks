#include "otolithworks/mark_recapture.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

using Catch::Approx;
using ow::CensusSample;

TEST_CASE("chi-square quantiles invert the distribution", "[mark-recapture]") {
    CHECK(ow::stats::chi_square_quantile(0.95, 1) == Approx(3.841459).epsilon(1e-6));
    CHECK(ow::stats::chi_square_quantile(0.025, 10) == Approx(3.246973).epsilon(1e-6));
    CHECK(ow::stats::chi_square_quantile(0.975, 22) == Approx(36.780712).epsilon(1e-6));
    CHECK_THROWS(ow::stats::chi_square_quantile(1, 3));
}

TEST_CASE("Chapman's Petersen estimate", "[mark-recapture]") {
    // 200 marked, 150 caught, 30 recaptured.
    auto e = ow::chapman(200, 150, 30);
    CHECK(e.n == Approx(201.0 * 151 / 31 - 1));
    CHECK(e.se == Approx(std::sqrt(201.0 * 151 * 170 * 120 / (31.0 * 31 * 32))));
    CHECK(e.interval == "Poisson");
    CHECK(e.low < e.n);
    CHECK(e.high > e.n);
    CHECK(e.low >= 200 + 150 - 30);
}

TEST_CASE("many recaptures give a normal interval", "[mark-recapture]") {
    auto e = ow::chapman(1000, 800, 160);
    CHECK(e.interval == "normal");
    CHECK(e.high - e.n == Approx(e.n - e.low).epsilon(1e-9));
    auto narrow = ow::chapman(1000, 800, 160, 0.8);
    CHECK(narrow.high - narrow.low < e.high - e.low);
}

TEST_CASE("Bailey's estimate for sampling with replacement", "[mark-recapture]") {
    auto e = ow::bailey(200, 150, 30);
    CHECK(e.n == Approx(200.0 * 151 / 31));
    CHECK(e.se == Approx(std::sqrt(200.0 * 200 * 151 * 120 / (31.0 * 31 * 32))));
    CHECK(e.low >= 200);
}

TEST_CASE("impossible mark-recapture counts are refused", "[mark-recapture]") {
    CHECK_THROWS_AS(ow::chapman(0, 10, 0), ow::InputError);
    CHECK_THROWS_AS(ow::chapman(10, 5, 6), ow::InputError);
    CHECK_THROWS_AS(ow::bailey(10, 20, 11), ow::InputError);
    auto none = ow::chapman(100, 100, 0);
    CHECK(none.n == Approx(101.0 * 101 - 1));
    CHECK(none.low > 0);
}

TEST_CASE("a multiple census by Schnabel and by Schumacher-Eschmeyer", "[mark-recapture]") {
    // A closed population of 1000 sampled five times with catchability held at 10%.
    std::vector<CensusSample> s;
    double at_large = 0;
    for (int i = 0; i < 5; ++i) {
        double caught = 100;
        double recaptured = caught * at_large / 1000;
        double newly = caught - recaptured;
        s.push_back({caught, recaptured, newly});
        at_large += newly;
    }
    auto sn = ow::schnabel(s);
    double sum_cm = 0;
    double sum_r = 0;
    at_large = 0;
    for (const auto& x : s) {
        sum_cm += x.caught * at_large;
        sum_r += x.recaptured;
        at_large += x.newly_marked;
    }
    CHECK(sn.n == Approx(sum_cm / (sum_r + 1)));
    CHECK(sn.n == Approx(1000).epsilon(0.05));
    CHECK(sn.interval == "Poisson");
    auto se = ow::schumacher_eschmeyer(s);
    CHECK(se.n == Approx(1000).epsilon(1e-9));
    CHECK(se.low <= se.n);
}

TEST_CASE("a census needs samples with marks at large", "[mark-recapture]") {
    std::vector<CensusSample> one{{100, 0, 100}};
    CHECK_THROWS_AS(ow::schnabel(one), ow::EstimateError);
    std::vector<CensusSample> early{{100, 5, 100}, {100, 10, 90}};
    CHECK_THROWS_AS(ow::schnabel(early), ow::InputError);
    std::vector<CensusSample> unmarked{{100, 0, 0}, {100, 0, 0}};
    CHECK_THROWS_AS(ow::schnabel(unmarked), ow::EstimateError);
    std::vector<CensusSample> two{{100, 0, 100}, {100, 10, 90}};
    CHECK_THROWS_AS(ow::schumacher_eschmeyer(two), ow::EstimateError);
}

TEST_CASE("planning the second sample of a Petersen study", "[mark-recapture]") {
    // For N = 1000 and 200 marked, 25% accuracy at 95% needs C from the closed form.
    double z = 1.959963985;
    double a = z * z * 1000 / (0.25 * 0.25);
    double c = a * 0.8 / (200 + a * 0.8 / 1000);
    CHECK(ow::second_sample_needed(1000, 200, 0.25) == std::ceil(c));
    double c10 = ow::second_sample_needed(1000, 200, 0.10);
    CHECK(c10 > ow::second_sample_needed(1000, 200, 0.25));
    CHECK(ow::second_sample_needed(1000, 400, 0.25) < ow::second_sample_needed(1000, 200, 0.25));
    // The variance the plan assumes is met at the plan's sample.
    double m = 200;
    double cv = std::sqrt(1000 * (1 - c10 / 1000) * (1 - m / 1000) / (m * c10));
    CHECK(z * cv <= 0.10 + 1e-9);
    CHECK(ow::second_sample_needed(1000, 20, 0.01) == 1000);
    CHECK(ow::expected_recaptures(1000, 200, 150) == 30);
    CHECK_THROWS_AS(ow::second_sample_needed(1000, 1000, 0.25), ow::InputError);
    CHECK_THROWS_AS(ow::second_sample_needed(1000, 100, 1.5), ow::InputError);
    CHECK_THROWS_AS(ow::expected_recaptures(0, 1, 1), ow::InputError);
}
