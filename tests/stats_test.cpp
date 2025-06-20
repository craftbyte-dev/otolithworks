#include "otolithworks/stats.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
namespace stats = ow::stats;

TEST_CASE("descriptive statistics of a sample", "[stats]") {
    std::vector<double> x{31, 35, 36, 40, 44, 47};
    CHECK(stats::sum(x) == 233);
    CHECK(stats::mean(x) == Approx(38.8333333333));
    CHECK(stats::variance(x) == Approx(35.7666666667));
    CHECK(stats::sd(x) == Approx(5.9805239458));
    CHECK(stats::cv(x) == Approx(0.1540049085));
    CHECK(stats::median(x) == 38);
}

TEST_CASE("quantiles interpolate as R's default does", "[stats]") {
    std::vector<double> x{10, 20, 30, 40, 50};
    CHECK(stats::quantile(x, 0) == 10);
    CHECK(stats::quantile(x, 1) == 50);
    CHECK(stats::quantile(x, 0.25) == 20);
    CHECK(stats::quantile(x, 0.1) == Approx(14));
    std::vector<double> one{7};
    CHECK(stats::quantile(one, 0.9) == 7);
}

TEST_CASE("statistics refuse samples too small for them", "[stats]") {
    std::vector<double> none;
    std::vector<double> one{3};
    CHECK_THROWS_AS(stats::mean(none), ow::EstimateError);
    CHECK_THROWS_AS(stats::variance(one), ow::EstimateError);
    CHECK_THROWS_AS(stats::quantile(none, 0.5), ow::EstimateError);
    CHECK_THROWS(stats::quantile(one, 1.5));
}

TEST_CASE("the normal distribution and its quantiles", "[stats]") {
    CHECK(stats::normal_cdf(0) == Approx(0.5));
    CHECK(stats::normal_cdf(1.959963985) == Approx(0.975).epsilon(1e-9));
    CHECK(stats::normal_quantile(0.975) == Approx(1.959963985).epsilon(1e-9));
    CHECK(stats::normal_quantile(0.001) == Approx(-3.090232306).epsilon(1e-9));
    CHECK(stats::normal_quantile(0.9999) == Approx(3.719016485).epsilon(1e-9));
    for (double p : {0.01, 0.2, 0.5, 0.77, 0.99}) {
        CHECK(stats::normal_cdf(stats::normal_quantile(p)) == Approx(p).epsilon(1e-12));
    }
    CHECK_THROWS(stats::normal_quantile(0));
    CHECK_THROWS(stats::normal_quantile(1));
}

TEST_CASE("Student's t against published tables", "[stats]") {
    CHECK(stats::t_quantile(0.975, 1) == Approx(12.7062).epsilon(1e-5));
    CHECK(stats::t_quantile(0.975, 5) == Approx(2.570582).epsilon(1e-6));
    CHECK(stats::t_quantile(0.975, 30) == Approx(2.042272).epsilon(1e-6));
    CHECK(stats::t_quantile(0.95, 10) == Approx(1.812461).epsilon(1e-6));
    CHECK(stats::t_quantile(0.025, 12) == Approx(-2.178813).epsilon(1e-6));
    CHECK(stats::t_cdf(0, 4) == Approx(0.5));
    CHECK(stats::t_cdf(2.776445, 4) == Approx(0.975).epsilon(1e-6));
    CHECK_THROWS(stats::t_quantile(0.5, 0));
}

TEST_CASE("incomplete beta and gamma functions", "[stats]") {
    CHECK(stats::incomplete_beta(2, 3, 0.4) == Approx(0.5248));
    CHECK(stats::incomplete_beta(1, 1, 0.3) == Approx(0.3));
    CHECK(stats::incomplete_beta(2, 3, 0) == 0);
    CHECK(stats::incomplete_beta(2, 3, 1) == 1);
    CHECK(stats::incomplete_gamma(1, 2) == Approx(1 - 0.1353352832));
    CHECK(stats::incomplete_gamma(3, 10) == Approx(0.9972306664));
    CHECK(stats::incomplete_gamma(2, 0) == 0);
}

TEST_CASE("chi-square p values", "[stats]") {
    CHECK(stats::chi_square_sf(3.841459, 1) == Approx(0.05).epsilon(1e-6));
    CHECK(stats::chi_square_sf(18.307038, 10) == Approx(0.05).epsilon(1e-6));
    CHECK(stats::chi_square_sf(0, 3) == 1);
    CHECK(stats::chi_square_sf(1.0, 2) == Approx(0.6065306597));
}

TEST_CASE("F distribution p values", "[stats]") {
    CHECK(stats::f_sf(3.10, 3, 20) == Approx(0.05).epsilon(0.01));
    CHECK(stats::f_sf(4.96, 1, 10) == Approx(0.05).epsilon(0.01));
    CHECK(stats::f_sf(1, 5, 5) == Approx(0.5));
    CHECK(stats::f_sf(0, 2, 3) == 1);
    CHECK_THROWS(stats::f_sf(1, 0, 3));
}

TEST_CASE("two sided multipliers", "[stats]") {
    CHECK(stats::two_sided(0.95) == Approx(1.959963985));
    CHECK(stats::two_sided(0.95, 8) == Approx(2.306004));
    CHECK(stats::two_sided(0.9) == Approx(1.644853627));
    CHECK_THROWS(stats::two_sided(1.0));
}
