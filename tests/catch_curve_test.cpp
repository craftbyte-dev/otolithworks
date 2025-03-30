#include "otolithworks/catch_curve.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;

namespace {

/// A catch at ages 1 to 10 that rises to a peak at age 3 and falls with Z = 0.6 after it.
void catches(std::vector<int>& ages, std::vector<double>& c) {
    for (int a = 1; a <= 10; ++a) {
        ages.push_back(a);
        c.push_back(a < 3 ? 200.0 * a : 1000 * std::exp(-0.6 * (a - 3)));
    }
}

}  // namespace

TEST_CASE("the limb starts at the peak and ends at the oldest catch", "[catch-curve]") {
    std::vector<int> ages{1, 2, 3, 4, 5, 6};
    std::vector<double> c{40, 300, 250, 90, 0, 0};
    CHECK(ow::peak_age(ages, c) == 2);
    auto l = ow::descending_limb(ages, c);
    CHECK(l.first == 2);
    CHECK(l.last == 4);
    auto given = ow::descending_limb(ages, c, 3, 6);
    CHECK(given.first == 3);
    CHECK(given.last == 6);
    CHECK_THROWS_AS(ow::descending_limb(ages, c, 5, 4), ow::InputError);
    std::vector<double> none(6, 0);
    CHECK_THROWS_AS(ow::peak_age(ages, none), ow::EstimateError);
}

TEST_CASE("a catch curve recovers an exact Z", "[catch-curve]") {
    std::vector<int> ages;
    std::vector<double> c;
    catches(ages, c);
    auto limb = ow::descending_limb(ages, c);
    auto cc = ow::catch_curve(ages, c, limb);
    CHECK(limb.first == 3);
    CHECK(limb.last == 10);
    CHECK(cc.z == Approx(0.6));
    CHECK(cc.se_z == Approx(0).margin(1e-10));
    auto weighted = ow::catch_curve(ages, c, limb, true);
    CHECK(weighted.z == Approx(0.6));
}

TEST_CASE("weighting tempers the sparse old ages", "[catch-curve]") {
    std::vector<int> ages{3, 4, 5, 6, 7, 8, 9};
    std::vector<double> c{1000, 560, 290, 160, 90, 12, 1};
    ow::Limb limb{3, 9};
    auto plain = ow::catch_curve(ages, c, limb);
    auto weighted = ow::catch_curve(ages, c, limb, true);
    CHECK(weighted.z < plain.z);
    auto [lo, hi] = plain.interval(0.95);
    CHECK(lo < plain.z);
    CHECK(hi > plain.z);
}

TEST_CASE("empty ages inside the limb are skipped", "[catch-curve]") {
    std::vector<int> ages{2, 3, 4, 5, 6};
    std::vector<double> c{500, 300, 0, 110, 66};
    auto cc = ow::catch_curve(ages, c, ow::Limb{2, 6});
    CHECK(cc.line.n == 4);
    std::vector<double> sparse{500, 0, 0, 0, 66};
    CHECK_THROWS_AS(ow::catch_curve(ages, sparse, ow::Limb{2, 6}), ow::EstimateError);
}

TEST_CASE("Chapman-Robson on a worked example", "[catch-curve]") {
    // Recoded ages 0..4 with 100, 60, 36, 22, 13: n = 231, T = 60 + 72 + 66 + 52 = 250.
    std::vector<int> ages{4, 5, 6, 7, 8};
    std::vector<double> c{100, 60, 36, 22, 13};
    auto cr = ow::chapman_robson(ages, c, ow::Limb{4, 8});
    CHECK(cr.fish == 231);
    CHECK(cr.survival == Approx(250.0 / 480));
    double z = -std::log(250.0 / 480) - 230.0 * 229 / (231.0 * 251 * 480);
    CHECK(cr.z == Approx(z));
    CHECK(cr.c_hat == Approx(1.9026789772));
    CHECK(cr.se_z == Approx(0.0600769520));
}

TEST_CASE("an overdispersed catch inflates the Chapman-Robson error", "[catch-curve]") {
    std::vector<int> ages{4, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    std::vector<double> smooth{1000, 600, 360, 216, 130, 78, 47, 28, 17, 10};
    std::vector<double> bumpy{1000, 300, 600, 100, 300, 200, 90, 60, 30, 10};
    auto a = ow::chapman_robson(ages, smooth, ow::Limb{4, 13});
    auto b = ow::chapman_robson(ages, bumpy, ow::Limb{4, 13});
    CHECK(a.c_hat == 1);
    CHECK(a.se_z == Approx(0.0106888190));
    CHECK(b.c_hat == Approx(58.3272866341));
    CHECK(b.se_z == Approx(0.0609368886));
    CHECK(b.se_z / a.se_z > 5);
}

TEST_CASE("catch data must be ordered and positive", "[catch-curve]") {
    std::vector<int> unordered{3, 2, 4};
    std::vector<double> c{10, 20, 5};
    CHECK_THROWS_AS(ow::peak_age(unordered, c), ow::InputError);
    std::vector<int> ages{1, 2, 3};
    std::vector<double> negative{10, -1, 5};
    CHECK_THROWS_AS(ow::catch_curve(ages, negative, ow::Limb{1, 3}), ow::InputError);
    std::vector<double> one{0, 0, 9};
    CHECK_THROWS_AS(ow::chapman_robson(ages, one, ow::Limb{3, 3}), ow::EstimateError);
}
