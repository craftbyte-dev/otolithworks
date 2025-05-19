#include "otolithworks/growth_fit.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Growth;
using ow::GrowthModel;

namespace {

/// Five fish at each age 1 to 10 about a known curve, with a fixed pattern of scatter.
void aged(const Growth& g, double scatter, std::vector<double>& ages,
          std::vector<double>& lengths) {
    const double wobble[] = {-1.0, 0.5, 0.0, -0.5, 1.0};
    for (int a = 1; a <= 10; ++a) {
        for (double w : wobble) {
            ages.push_back(a + 0.4);
            lengths.push_back(g.length(a + 0.4) + scatter * w);
        }
    }
}

}  // namespace

TEST_CASE("Ford-Walford recovers K and Linf from exact means", "[growth-fit]") {
    Growth g{GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    std::vector<int> ages{1, 2, 3, 4, 5, 6};
    std::vector<double> means;
    for (int a : ages) {
        means.push_back(g.length(a));
    }
    auto w = ow::ford_walford(ages, means);
    CHECK(w.k == Approx(0.21));
    CHECK(w.linf == Approx(62.5));
}

TEST_CASE("Ford-Walford needs consecutive ages and slowing growth", "[growth-fit]") {
    std::vector<int> gaps{1, 3, 5, 7};
    std::vector<double> m{10, 20, 30, 40};
    CHECK_THROWS_AS(ow::ford_walford(gaps, m), ow::EstimateError);
    std::vector<int> run{1, 2, 3, 4, 5};
    std::vector<double> linear{10, 20, 30, 40, 50};
    CHECK_THROWS_AS(ow::ford_walford(run, linear), ow::EstimateError);
}

TEST_CASE("mean length at age groups fish by whole years", "[growth-fit]") {
    std::vector<double> ages{1.2, 1.8, 2.4, 2.1, 4.0};
    std::vector<double> lengths{20, 22, 30, 32, 45};
    auto m = ow::mean_length_at_age(ages, lengths);
    REQUIRE(m.size() == 3);
    CHECK(m[0].age == 1);
    CHECK(m[0].n == 2);
    CHECK(m[0].mean == 21);
    CHECK(m[0].mean_age == Approx(1.5));
    CHECK(m[1].mean_age == Approx(2.25));
    CHECK(m[0].sd == Approx(std::sqrt(2.0)));
    CHECK(m[2].age == 4);
    CHECK(m[2].sd == 0);
}

TEST_CASE("a von Bertalanffy fit recovers the curve the fish came from", "[growth-fit]") {
    Growth truth{GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    std::vector<double> ages;
    std::vector<double> lengths;
    aged(truth, 2.0, ages, lengths);
    auto fit = ow::fit_growth(ages, lengths);
    CHECK(fit.growth.linf == Approx(62.5).epsilon(0.01));
    CHECK(fit.growth.k == Approx(0.21).epsilon(0.02));
    CHECK(fit.growth.t0 == Approx(-0.4).margin(0.05));
    CHECK(fit.n == 50);
    CHECK(fit.sigma == Approx(std::sqrt(2.5 * 4 * 10 / 47.0)).epsilon(0.02));
    CHECK(fit.se[0] > 0);
    CHECK(fit.se[1] > 0);
    CHECK(fit.correlation(0, 1) < -0.5);
    auto ci = fit.intervals(0.95);
    CHECK(ci[0].first < 62.5);
    CHECK(ci[0].second > 62.5);
    CHECK(ci[1].first < fit.growth.k);
}

TEST_CASE("the sigmoid curves fit their own data and lose to the true model", "[growth-fit]") {
    Growth truth{GrowthModel::logistic, 80, 0.6, 4};
    std::vector<double> ages;
    std::vector<double> lengths;
    aged(truth, 1.0, ages, lengths);
    auto logistic = ow::fit_growth(ages, lengths, GrowthModel::logistic);
    CHECK(logistic.growth.linf == Approx(80).epsilon(0.01));
    CHECK(logistic.growth.k == Approx(0.6).epsilon(0.02));
    CHECK(logistic.growth.t0 == Approx(4).epsilon(0.01));
    auto vb = ow::fit_growth(ages, lengths, GrowthModel::von_bertalanffy);
    CHECK(logistic.aic() < vb.aic());
    auto gompertz = ow::fit_growth(ages, lengths, GrowthModel::gompertz);
    CHECK(logistic.aic() < gompertz.aic());
}

TEST_CASE("a fit accepts start values", "[growth-fit]") {
    Growth truth{GrowthModel::von_bertalanffy, 45, 0.5, 0.1};
    std::vector<double> ages;
    std::vector<double> lengths;
    aged(truth, 0.5, ages, lengths);
    auto fit = ow::fit_growth(ages, lengths, GrowthModel::von_bertalanffy,
                              Growth{GrowthModel::von_bertalanffy, 100, 0.1, 0});
    CHECK(fit.growth.linf == Approx(45).epsilon(0.01));
}

TEST_CASE("a growth fit needs enough fish and ages", "[growth-fit]") {
    std::vector<double> few{1, 2, 3};
    CHECK_THROWS_AS(ow::fit_growth(few, few), ow::EstimateError);
    std::vector<double> two_ages{1, 1, 2, 2, 1};
    std::vector<double> l{10, 11, 20, 21, 12};
    CHECK_THROWS_AS(ow::fit_growth(two_ages, l), ow::EstimateError);
}

TEST_CASE("a bootstrap brackets the true curve", "[growth-fit]") {
    Growth truth{GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    std::vector<double> ages;
    std::vector<double> lengths;
    aged(truth, 2.0, ages, lengths);
    auto b = ow::bootstrap_growth(ages, lengths, GrowthModel::von_bertalanffy, 200, 0.95, 42);
    CHECK(b.replicates == 200);
    CHECK(b.failed == 0);
    CHECK(b.intervals[0].first < 62.5);
    CHECK(b.intervals[0].second > 62.5);
    CHECK(b.intervals[1].first < 0.21);
    CHECK(b.intervals[1].second > 0.21);
    CHECK(b.medians[0] == Approx(62.5).epsilon(0.02));
    auto again = ow::bootstrap_growth(ages, lengths, GrowthModel::von_bertalanffy, 200, 0.95, 42);
    CHECK(again.intervals[0].first == b.intervals[0].first);
    auto narrow = ow::bootstrap_growth(ages, lengths, GrowthModel::von_bertalanffy, 200, 0.5, 42);
    CHECK(narrow.intervals[0].second - narrow.intervals[0].first <
          b.intervals[0].second - b.intervals[0].first);
    CHECK_THROWS_AS(ow::bootstrap_growth(ages, lengths, GrowthModel::von_bertalanffy, 5, 0.95, 1),
                    ow::InputError);
}
