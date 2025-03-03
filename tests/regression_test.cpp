#include "otolithworks/regression.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::fit_line;

TEST_CASE("an exact line is recovered with no residual error", "[regression]") {
    std::vector<double> x{1, 2, 3, 4, 5};
    std::vector<double> y{3, 5, 7, 9, 11};
    auto l = fit_line(x, y);
    CHECK(l.slope == Approx(2));
    CHECK(l.intercept == Approx(1));
    CHECK(l.sigma == Approx(0).margin(1e-12));
    CHECK(l.r_squared == Approx(1));
    CHECK(l.at(10) == Approx(21));
    CHECK(l.x_at(15) == Approx(7));
}

TEST_CASE("standard errors match a hand worked fit", "[regression]") {
    // x = 1..6, y = 2, 4, 5, 4, 5, 7: slope 0.7714, intercept 1.8, rss 3.0857
    std::vector<double> x{1, 2, 3, 4, 5, 6};
    std::vector<double> y{2, 4, 5, 4, 5, 7};
    auto l = fit_line(x, y);
    CHECK(l.slope == Approx(0.7714285714));
    CHECK(l.intercept == Approx(1.8));
    CHECK(l.sigma == Approx(0.8783100657));
    CHECK(l.se_slope == Approx(0.2099562637));
    CHECK(l.se_intercept == Approx(0.8176621726));
    CHECK(l.r_squared == Approx(0.7714285714));
    CHECK(l.df() == 4);
    auto [lo, hi] = l.slope_interval(0.95);
    CHECK(lo == Approx(0.7714285714 - 2.776445 * 0.2099562637));
    CHECK(hi > l.slope);
    CHECK(l.se_prediction(3.5) > l.se_mean(3.5));
    CHECK(l.se_mean(3.5) == Approx(l.sigma / std::sqrt(6.0)));
}

TEST_CASE("the slope test gives a t statistic and a p value", "[regression]") {
    std::vector<double> x{1, 2, 3, 4, 5, 6};
    std::vector<double> y{2, 4, 5, 4, 5, 7};
    auto l = fit_line(x, y);
    auto [t, p] = l.slope_test(0);
    CHECK(t == Approx(3.6742346142));
    CHECK(p == Approx(0.0213116411).epsilon(1e-6));
    auto [t1, p1] = l.slope_test(l.slope);
    CHECK(t1 == Approx(0));
    CHECK(p1 == Approx(1));
}

TEST_CASE("weights pull the line toward the heavier points", "[regression]") {
    std::vector<double> x{1, 2, 3, 4};
    std::vector<double> y{1, 2, 3, 10};
    std::vector<double> light{1, 1, 1, 0.001};
    auto even = fit_line(x, y);
    auto weighted = fit_line(x, y, light);
    CHECK(weighted.slope < even.slope);
    CHECK(weighted.slope == Approx(1).epsilon(0.01));
    std::vector<double> ones{1, 1, 1, 1};
    CHECK(fit_line(x, y, ones).slope == Approx(even.slope));
}

TEST_CASE("residuals and correlation", "[regression]") {
    std::vector<double> x{1, 2, 3};
    std::vector<double> y{1, 3, 2};
    auto l = fit_line(x, y);
    auto r = ow::residuals(l, x, y);
    CHECK(r[0] + r[1] + r[2] == Approx(0).margin(1e-12));
    CHECK(ow::correlation(x, y) == Approx(0.5));
    std::vector<double> flat{4, 4, 4};
    CHECK_THROWS_AS(ow::correlation(x, flat), ow::EstimateError);
}

TEST_CASE("fits that cannot be made are refused", "[regression]") {
    std::vector<double> two{1, 2};
    CHECK_THROWS_AS(fit_line(two, two), ow::EstimateError);
    std::vector<double> same{3, 3, 3};
    std::vector<double> y{1, 2, 3};
    CHECK_THROWS_AS(fit_line(same, y), ow::EstimateError);
    std::vector<double> four{1, 2, 3, 4};
    CHECK_THROWS(fit_line(four, y));
    std::vector<double> negative{1, -1, 1};
    CHECK_THROWS(fit_line(y, y, negative));
}
