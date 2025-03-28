#include "otolithworks/natural_mortality.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;

TEST_CASE("estimators from the maximum age", "[natural-mortality]") {
    CHECK(ow::then_max_age(20) == Approx(4.899 * std::pow(20, -0.916)));
    CHECK(ow::then_max_age(20) == Approx(0.3150387).epsilon(1e-5));
    CHECK(ow::hoenig(20) == Approx(0.2089439).epsilon(1e-5));
    CHECK(ow::hewitt_hoenig(20) == Approx(0.211));
    CHECK_THROWS_AS(ow::hoenig(0), ow::InputError);
}

TEST_CASE("estimators from growth and temperature", "[natural-mortality]") {
    CHECK(ow::then_growth(62.5, 0.21) == Approx(0.3367178).epsilon(1e-5));
    CHECK(ow::pauly(62.5, 0.21, 9) == Approx(0.3097944).epsilon(1e-5));
    CHECK(ow::jensen(0.21) == Approx(0.315));
    CHECK(ow::alverson_carney(20, 0.21) == Approx(3 * 0.21 / (std::exp(0.38 * 20 * 0.21) - 1)));
    CHECK(ow::rikhter_efanov(3) == Approx(1.521 / std::pow(3, 0.72) - 0.155));
    CHECK_THROWS_AS(ow::pauly(62.5, 0.21, -1), ow::InputError);
}

TEST_CASE("every estimate the life history allows", "[natural-mortality]") {
    ow::LifeHistory full{20.0, 62.5, 0.21, 9.0, 3.0};
    auto all = ow::estimate_natural_mortality(full);
    REQUIRE(all.size() == 8);
    CHECK(all[0].method == "Then tmax");
    CHECK(all.back().method == "Rikhter and Efanov");
    ow::LifeHistory age_only;
    age_only.max_age = 12;
    auto three = ow::estimate_natural_mortality(age_only);
    CHECK(three.size() == 3);
    ow::LifeHistory growth_only;
    growth_only.linf = 40;
    growth_only.k = 0.4;
    CHECK(ow::estimate_natural_mortality(growth_only).size() == 2);
}

TEST_CASE("the median combines estimates", "[natural-mortality]") {
    std::vector<ow::MortalityEstimate> e{{"a", 0.2}, {"b", 0.4}, {"c", 0.3}, {"d", 0.25}};
    CHECK(ow::median_m(e) == Approx(0.275));
    CHECK_THROWS_AS(ow::median_m({}), ow::EstimateError);
}

TEST_CASE("mortality at length falls as fish grow", "[natural-mortality]") {
    CHECK(ow::gislason(20, 62.5, 0.21) > ow::gislason(40, 62.5, 0.21));
    CHECK(ow::gislason(30, 62.5, 0.21) ==
          Approx(std::exp(0.55 - 1.61 * std::log(30) + 1.44 * std::log(62.5) + std::log(0.21))));
    CHECK(ow::charnov(62.5, 62.5, 0.21) == Approx(0.21));
    CHECK(ow::charnov(62.5 / 4, 62.5, 0.21) == Approx(0.21 * 8));
    CHECK(ow::lorenzen(1) == Approx(3));
    CHECK(ow::lorenzen(1000) == Approx(3 * std::pow(1000, -0.288)));
    CHECK_THROWS_AS(ow::lorenzen(0), ow::InputError);
}

TEST_CASE("M at age can be scaled to the stock's M", "[natural-mortality]") {
    ow::Growth g{ow::GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    auto raw = ow::m_at_age(g, 10);
    REQUIRE(raw.size() == 11);
    CHECK(raw[0] > raw[5]);
    CHECK(raw[5] > raw[10]);
    auto scaled = ow::m_at_age(g, 10, 0.2, 2);
    double mean = 0;
    for (int a = 2; a <= 10; ++a) {
        mean += scaled[static_cast<std::size_t>(a)];
    }
    CHECK(mean / 9 == Approx(0.2));
    CHECK(scaled[1] / scaled[4] == Approx(raw[1] / raw[4]));
    CHECK_THROWS(ow::m_at_age(g, 0));
    CHECK_THROWS(ow::m_at_age(g, 5, 0.2, 7));
}
