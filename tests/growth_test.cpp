#include "otolithworks/growth.hpp"

#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Growth;
using ow::GrowthModel;

TEST_CASE("model names are read loosely", "[growth]") {
    CHECK(ow::parse_growth_model("VB") == GrowthModel::von_bertalanffy);
    CHECK(ow::parse_growth_model(" von Bertalanffy ") == GrowthModel::von_bertalanffy);
    CHECK(ow::parse_growth_model("Gompertz") == GrowthModel::gompertz);
    CHECK(ow::parse_growth_model("logistic") == GrowthModel::logistic);
    CHECK_THROWS_AS(ow::parse_growth_model("richards"), ow::InputError);
    CHECK(ow::to_string(GrowthModel::von_bertalanffy) == "von Bertalanffy");
    CHECK(ow::to_string(GrowthModel::logistic) == "logistic");
}

TEST_CASE("von Bertalanffy length at age and back again", "[growth]") {
    Growth g{GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    CHECK(g.length(-0.4) == Approx(0).margin(1e-12));
    CHECK(g.length(3) == Approx(62.5 * (1 - std::exp(-0.21 * 3.4))));
    CHECK(g.length(200) == Approx(62.5));
    for (double a : {0.5, 2.0, 7.0, 15.0}) {
        CHECK(g.age(g.length(a)) == Approx(a));
    }
    CHECK_THROWS_AS(g.age(62.5), ow::EstimateError);
    CHECK_THROWS_AS(g.age(70), ow::EstimateError);
}

TEST_CASE("the sigmoid curves turn at their inflection", "[growth]") {
    Growth gom{GrowthModel::gompertz, 80, 0.35, 2.5};
    CHECK(gom.length(2.5) == Approx(80 * std::exp(-1.0)));
    CHECK(gom.age(gom.length(6)) == Approx(6));
    Growth lgs{GrowthModel::logistic, 80, 0.5, 3};
    CHECK(lgs.length(3) == Approx(40));
    CHECK(lgs.age(lgs.length(1)) == Approx(1));
    CHECK(lgs.rate(3) > lgs.rate(1));
    CHECK(lgs.rate(3) > lgs.rate(5));
    CHECK_THROWS_AS(lgs.age(0), ow::EstimateError);
    CHECK_THROWS_AS(gom.age(-1), ow::EstimateError);
}

TEST_CASE("growth rates are the slope of the curve", "[growth]") {
    for (auto model :
         {GrowthModel::von_bertalanffy, GrowthModel::gompertz, GrowthModel::logistic}) {
        Growth g{model, 70, 0.3, 1};
        double h = 1e-5;
        double slope = (g.length(4 + h) - g.length(4 - h)) / (2 * h);
        CHECK(g.rate(4) == Approx(slope).epsilon(1e-6));
    }
}

TEST_CASE("increments match moving along the curve", "[growth]") {
    Growth vb{GrowthModel::von_bertalanffy, 62.5, 0.21, -0.4};
    double l = vb.length(3);
    CHECK(vb.increment(l, 1.5) == Approx(vb.length(4.5) - l));
    CHECK(vb.increment(62.5, 2) == Approx(0));
    Growth gom{GrowthModel::gompertz, 80, 0.35, 2.5};
    CHECK(gom.increment(gom.length(1), 2) == Approx(gom.length(3) - gom.length(1)));
}

TEST_CASE("growth performance and longevity", "[growth]") {
    CHECK(ow::growth_performance(100, 0.1) == Approx(3));
    CHECK(ow::growth_performance(62.5, 0.21) == Approx(std::log10(0.21) + 2 * std::log10(62.5)));
    Growth g{GrowthModel::von_bertalanffy, 62.5, 0.2, -0.5};
    CHECK(ow::longevity(g) == Approx(14.5));
    CHECK(g.length(ow::longevity(g)) == Approx(0.95 * 62.5).epsilon(1e-3));
}
