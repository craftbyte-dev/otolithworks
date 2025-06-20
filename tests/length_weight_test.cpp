#include "otolithworks/length_weight.hpp"

#include <cmath>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;

namespace {

/// Fish whose weights follow 0.0082 L^3.05 grams exactly, with a multiplicative wobble.
void sample(std::vector<double>& l, std::vector<double>& w, double wobble) {
    for (int i = 0; i < 40; ++i) {
        double length = 18 + 0.9 * i;
        double sign = (i % 2 == 0) ? 1 : -1;
        l.push_back(length);
        w.push_back(0.0082 * std::pow(length, 3.05) * std::exp(sign * wobble));
    }
}

}  // namespace

TEST_CASE("an exact power law is recovered", "[length-weight]") {
    std::vector<double> l;
    std::vector<double> w;
    sample(l, w, 0);
    auto lw = ow::fit_length_weight(l, w);
    CHECK(lw.a == Approx(0.0082));
    CHECK(lw.b == Approx(3.05));
    CHECK(lw.correction() == Approx(1));
    CHECK(lw.weight(30) == Approx(0.0082 * std::pow(30, 3.05)));
    CHECK(lw.length(lw.weight(41.5, false)) == Approx(41.5));
}

TEST_CASE("scatter about the fit raises the mean above the median", "[length-weight]") {
    std::vector<double> l;
    std::vector<double> w;
    sample(l, w, 0.1);
    auto lw = ow::fit_length_weight(l, w);
    CHECK(lw.b == Approx(3.05).epsilon(0.02));
    CHECK(lw.correction() > 1.004);
    CHECK(lw.correction() == Approx(std::exp(lw.line.sigma * lw.line.sigma / 2)));
    CHECK(lw.weight(30) > lw.weight(30, false));
    auto [lo, hi] = lw.b_interval(0.95);
    CHECK(lo < lw.b);
    CHECK(hi > lw.b);
}

TEST_CASE("growth is judged isometric unless b differs from 3", "[length-weight]") {
    std::vector<double> l;
    std::vector<double> w;
    sample(l, w, 0.01);
    auto steep = ow::fit_length_weight(l, w);
    CHECK(ow::allometry(steep) == ow::Allometry::positive);
    CHECK(std::string(ow::to_string(ow::allometry(steep))) == "positive allometric");

    std::vector<double> lean;
    for (std::size_t i = 0; i < l.size(); ++i) {
        lean.push_back(0.02 * std::pow(l[i], 2.8) * (i % 2 == 0 ? 1.01 : 0.99));
    }
    CHECK(ow::allometry(ow::fit_length_weight(l, lean)) == ow::Allometry::negative);

    std::vector<double> noisy;
    for (std::size_t i = 0; i < l.size(); ++i) {
        noisy.push_back(0.01 * std::pow(l[i], 3.0) * (i % 2 == 0 ? 1.3 : 0.75));
    }
    CHECK(ow::allometry(ow::fit_length_weight(l, noisy)) == ow::Allometry::isometric);
}

TEST_CASE("a weight recorded in kilograms stands out", "[length-weight]") {
    std::vector<double> l;
    std::vector<double> w;
    sample(l, w, 0.05);
    w[12] /= 1000;
    auto lw = ow::fit_length_weight(l, w);
    auto bad = ow::outliers(lw, l, w);
    REQUIRE(bad.size() == 1);
    CHECK(bad[0] == 12);
}

TEST_CASE("fits refuse lengths and weights that are not positive", "[length-weight]") {
    std::vector<double> l{20, 25, 0, 30};
    std::vector<double> w{80, 150, 10, 260};
    CHECK_THROWS_AS(ow::fit_length_weight(l, w), ow::InputError);
    std::vector<double> short_w{80, 150};
    CHECK_THROWS(ow::fit_length_weight(l, short_w));
}

TEST_CASE("Fulton's K and relative weight", "[condition]") {
    CHECK(ow::fulton_k(30, 270) == Approx(1.0));
    CHECK(ow::fulton_k(40, 768) == Approx(1.2));
    CHECK_THROWS(ow::fulton_k(0, 1));
    // Largemouth bass: log10 Ws = -5.528 + 3.273 log10 L
    ow::StandardWeight bass{-5.528, 3.273};
    CHECK(bass.at(400) == Approx(974.0).epsilon(1e-3));
    CHECK(ow::relative_weight(bass, 400, 974.0) == Approx(100).epsilon(1e-3));
    CHECK(ow::relative_weight(bass, 400, 900) < 100);
}

TEST_CASE("relative condition is one at the fitted median weight", "[condition]") {
    std::vector<double> l;
    std::vector<double> w;
    sample(l, w, 0);
    auto lw = ow::fit_length_weight(l, w);
    CHECK(ow::relative_condition(lw, 33, 0.0082 * std::pow(33, 3.05)) == Approx(1));
    CHECK(ow::relative_condition(lw, 33, 1.1 * 0.0082 * std::pow(33, 3.05)) == Approx(1.1));
}

namespace {

ow::WeighedGroup weighed(const std::string& name, double a, double b, int shift) {
    ow::WeighedGroup g{name, {}, {}};
    const double wobble[] = {1.04, 0.97, 1.0, 0.95, 1.05};
    for (int i = 0; i < 30; ++i) {
        double l = 20 + i;
        g.lengths.push_back(l);
        g.weights.push_back(a * std::pow(l, b) * wobble[(i + shift) % 5]);
    }
    return g;
}

}  // namespace

TEST_CASE("groups with one relationship do not differ", "[condition]") {
    std::vector<ow::WeighedGroup> g{weighed("spring", 0.008, 3.05, 0),
                                    weighed("autumn", 0.008, 3.05, 2)};
    auto c = ow::compare_length_weight(g);
    CHECK(c.n == 60);
    CHECK(c.df_groups == 1);
    CHECK(c.common_b == Approx(3.05).epsilon(0.01));
    CHECK(c.p_slopes > 0.05);
    CHECK(c.p_levels > 0.05);
}

TEST_CASE("fish fatter in one season differ in level, not slope", "[condition]") {
    std::vector<ow::WeighedGroup> g{weighed("spring", 0.008, 3.05, 0),
                                    weighed("autumn", 0.0092, 3.05, 2)};
    auto c = ow::compare_length_weight(g);
    CHECK(c.p_slopes > 0.05);
    CHECK(c.p_levels < 0.001);
    std::vector<ow::WeighedGroup> steep{weighed("a", 0.008, 2.9, 0), weighed("b", 0.004, 3.2, 1)};
    CHECK(ow::compare_length_weight(steep).p_slopes < 0.001);
    std::vector<ow::WeighedGroup> one{weighed("a", 0.008, 3, 0)};
    CHECK_THROWS_AS(ow::compare_length_weight(one), ow::EstimateError);
}
