#include "otolithworks/length_based.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Growth;
using ow::GrowthModel;
using ow::LengthClasses;
using ow::LengthFrequency;

namespace {

/// The catch in 1 cm classes of a stock growing to 60 cm with K = 0.3, fully selected from
/// 20 cm and dying at Z = 0.9: numbers in a class are what survive to its lower edge less
/// what survive to its upper edge.
LengthFrequency sample(double z) {
    Growth g{GrowthModel::von_bertalanffy, 60, 0.3, 0};
    std::vector<double> counts;
    double start = g.age(20);
    for (int l = 20; l < 59; ++l) {
        double a = g.age(l) - start;
        double b = g.age(l + 1) - start;
        counts.push_back(1e5 * (std::exp(-z * a) - std::exp(-z * b)));
    }
    return LengthFrequency(LengthClasses{0, 1}, 20, counts);
}

}  // namespace

TEST_CASE("the optimum length", "[length-based]") {
    CHECK(ow::optimum_length(60, 1.5) == Approx(40));
    CHECK(ow::optimum_length(100, 1) == Approx(75));
    CHECK_THROWS_AS(ow::optimum_length(60, 0), ow::InputError);
}

TEST_CASE("Froese's indicators from a catch", "[length-based]") {
    LengthFrequency f(LengthClasses{0, 2}, 10, {10, 20, 40, 20, 10});
    // Classes 20 to 30 cm, Lopt 40 x 3 / 4.5 = 26.67; the band 24 to 29.3 holds most fish.
    auto i = ow::froese(f, 40, 1.5, 23);
    CHECK(i.lopt == Approx(26.6666667));
    CHECK(i.pmat == Approx(100 * (0.5 * 20 + 40 + 20 + 10) / 100));
    CHECK(i.pmega == Approx(100 * f.share_above(1.1 * i.lopt)));
    CHECK(i.popt + i.pmega == Approx(100 * f.share_above(0.9 * i.lopt)));
    CHECK(i.lmean == Approx(25));
    CHECK(i.lmax5 > f.quantile(0.95));
    CHECK(i.lmax5 < 30);
    CHECK(i.sum() == Approx(i.pmat + i.popt + i.pmega));
}

TEST_CASE("Beverton-Holt Z from the mean length", "[length-based]") {
    Growth g{GrowthModel::von_bertalanffy, 60, 0.3, 0};
    auto f = sample(0.9);
    double z = ow::beverton_holt_z(f, g, 20);
    CHECK(z == Approx(0.9).epsilon(0.05));
    CHECK(ow::beverton_holt_z(sample(0.5), g, 20) < z);
    Growth gom{GrowthModel::gompertz, 60, 0.3, 2};
    CHECK_THROWS_AS(ow::beverton_holt_z(f, gom, 20), ow::InputError);
    CHECK_THROWS_AS(ow::beverton_holt_z(f, g, 70), ow::EstimateError);
}

TEST_CASE("the length-converted catch curve finds Z", "[length-based]") {
    Growth g{GrowthModel::von_bertalanffy, 60, 0.3, 0};
    auto cc = ow::length_converted_catch_curve(sample(0.9), g, 20);
    CHECK(cc.z == Approx(0.9).epsilon(0.02));
    auto light = ow::length_converted_catch_curve(sample(0.4), g, 20);
    CHECK(light.z == Approx(0.4).epsilon(0.04));
    CHECK_THROWS_AS(ow::length_converted_catch_curve(sample(0.9), g, 52), ow::EstimateError);
}

TEST_CASE("the Powell-Wetherall plot gives Linf and Z over K", "[length-based]") {
    auto f = sample(0.9);
    auto p = ow::powell_wetherall(f, 20, 50);
    CHECK(p.linf == Approx(60).epsilon(0.03));
    CHECK(p.z_over_k == Approx(0.9 / 0.3).epsilon(0.06));
    CHECK(p.line.slope < 0);
    auto light = ow::powell_wetherall(sample(0.3), 20, 50);
    CHECK(light.z_over_k < p.z_over_k);
    CHECK_THROWS_AS(ow::powell_wetherall(f, 57, 50), ow::EstimateError);
    // Asking for more fish above each cut-off than the catch holds leaves no points.
    CHECK_THROWS_AS(ow::powell_wetherall(f, 20, 1e9), ow::EstimateError);
}
