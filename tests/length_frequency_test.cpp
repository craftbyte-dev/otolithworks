#include "otolithworks/length_frequency.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::LengthClasses;
using ow::LengthFrequency;

TEST_CASE("measured lengths are tallied into classes", "[length-frequency]") {
    std::vector<double> l{20.2, 20.9, 21.0, 23.5, 23.1, 23.9};
    auto f = LengthFrequency::tally(l, LengthClasses{0, 1});
    CHECK(f.first() == 20);
    CHECK(f.last() == 23);
    CHECK(f.counts() == std::vector<double>{2, 1, 0, 3});
    CHECK(f.at(22) == 0);
    CHECK(f.at(30) == 0);
    CHECK(f.total() == 6);
    std::vector<double> w{2, 2, 2, 1, 1, 1};
    CHECK(LengthFrequency::tally(l, LengthClasses{0, 1}, w).total() == 9);
}

TEST_CASE("grouped mean, spread and quantiles", "[length-frequency]") {
    LengthFrequency f(LengthClasses{0, 2}, 10, {10, 30, 10});
    // mid points 21, 23, 25
    CHECK(f.mean() == Approx(23));
    CHECK(f.sd() == Approx(std::sqrt(80.0 / 49)));
    CHECK(f.quantile(0.5) == Approx(23));
    CHECK(f.quantile(0) == Approx(20));
    CHECK(f.quantile(1) == Approx(26));
    CHECK(f.quantile(0.1) == Approx(21));
}

TEST_CASE("the share above a landing size splits its class", "[length-frequency]") {
    LengthFrequency f(LengthClasses{0, 2}, 10, {10, 30, 10});
    CHECK(f.share_above(20) == Approx(1));
    CHECK(f.share_above(24) == Approx(0.2));
    CHECK(f.share_above(23) == Approx((15.0 + 10) / 50));
    CHECK(f.share_above(30) == 0);
}

TEST_CASE("modes find the cohorts in a length sample", "[length-frequency]") {
    LengthFrequency two(LengthClasses{0, 1}, 10, {1, 4, 9, 12, 8, 3, 2, 3, 6, 10, 11, 7, 2});
    auto m = two.modes(1);
    REQUIRE(m.size() == 2);
    CHECK(m[0] == 13);
    CHECK(m[1] == 20);
    LengthFrequency ragged(LengthClasses{0, 1}, 0, {5, 2, 6, 3, 7, 1});
    CHECK(ragged.modes(1).size() == 3);
    CHECK(ragged.modes(3).size() == 2);
    CHECK(ragged.modes(5) == std::vector<double>{2});
    LengthFrequency flat(LengthClasses{0, 1}, 0, {0, 4, 4, 0});
    CHECK(flat.modes(1) == std::vector<double>{1});
    CHECK_THROWS(two.modes(2));
}

TEST_CASE("samples are raised to landings and added together", "[length-frequency]") {
    LengthFrequency a(LengthClasses{0, 1}, 20, {1, 2});
    LengthFrequency b(LengthClasses{0, 1}, 21, {4, 5});
    auto sum = a + b.raised(2);
    CHECK(sum.first() == 20);
    CHECK(sum.counts() == std::vector<double>{1, 10, 10});
    CHECK(ow::raising_factor(25, 1000) == 40);
    CHECK_THROWS_AS(ow::raising_factor(0, 10), ow::InputError);
    CHECK_THROWS_AS(ow::raising_factor(20, 10), ow::InputError);
    LengthFrequency other(LengthClasses{0.5, 1}, 20, {1});
    CHECK_THROWS(a + other);
    CHECK(a.mids() == std::vector<double>{20.5, 21.5});
}

TEST_CASE("frequencies refuse what they cannot hold", "[length-frequency]") {
    std::vector<double> none;
    CHECK_THROWS_AS(LengthFrequency::tally(none, LengthClasses{0, 1}), ow::EstimateError);
    CHECK_THROWS_AS(LengthFrequency(LengthClasses{0, 1}, 0, {1, -2}), ow::InputError);
    LengthFrequency empty(LengthClasses{0, 1}, 0, {0, 0});
    CHECK_THROWS_AS(empty.mean(), ow::EstimateError);
    CHECK_THROWS_AS(empty.quantile(0.5), ow::EstimateError);
    LengthFrequency one(LengthClasses{0, 1}, 0, {1});
    CHECK_THROWS_AS(one.sd(), ow::EstimateError);
}
