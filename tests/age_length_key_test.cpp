#include "otolithworks/age_length_key.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeLengthKey;
using ow::Gaps;
using ow::LengthClasses;

namespace {

/// Aged fish in 2 cm classes from 20 cm: the 20 class all age 1, the 22 class half 1 and
/// half 2, the 24 class a quarter 2 and three quarters 3.
AgeLengthKey key() {
    std::vector<double> lengths{20.1, 21.5, 22.0, 23.9, 22.4, 23.0, 24.0, 25.1, 24.8, 25.9};
    std::vector<int> ages{1, 1, 1, 2, 2, 1, 2, 3, 3, 3};
    return AgeLengthKey::build(lengths, ages, LengthClasses{20, 2});
}

}  // namespace

TEST_CASE("length classes hold their lower bound and not their upper", "[alk]") {
    LengthClasses c{0, 1};
    CHECK(c.index(23.9) == 23);
    CHECK(c.index(24.0) == 24);
    CHECK(c.index(23.9999999999) == 24);
    LengthClasses five{10, 5};
    CHECK(five.index(14.9) == 0);
    CHECK(five.index(15) == 1);
    CHECK(five.index(9) == -1);
    CHECK(five.lower(2) == 20);
    CHECK(five.mid(2) == 22.5);
}

TEST_CASE("a key holds the share of each age in each class", "[alk]") {
    auto k = key();
    CHECK(k.min_age() == 1);
    CHECK(k.max_age() == 3);
    CHECK(k.first_class() == 0);
    CHECK(k.class_count() == 3);
    CHECK(k.aged(0) == 2);
    CHECK(k.aged(1) == 4);
    CHECK(k.aged(2) == 4);
    CHECK(k.proportion(1, 1) == 0.5);
    CHECK(k.proportion(1, 2) == 0.5);
    CHECK(k.proportion(2, 3) == 0.75);
    CHECK(k.proportion(2, 1) == 0);
    CHECK(k.proportion(7, 1) == 0);
    CHECK(k.count(1, 9) == 0);
}

TEST_CASE("applying a key turns lengths into ages", "[alk]") {
    auto k = key();
    std::vector<double> lengths{20.5, 22.5, 24.5};
    std::vector<double> numbers{100, 40, 80};
    auto c = k.apply(lengths, numbers);
    REQUIRE(c.numbers.size() == 3);
    CHECK(c.numbers[0] == Approx(120));
    CHECK(c.numbers[1] == Approx(40));
    CHECK(c.numbers[2] == Approx(60));
    CHECK(c.total() == Approx(220));
    CHECK(c.unaged == 0);
    CHECK(c.proportions[0] == Approx(120.0 / 220));
}

TEST_CASE("unweighted lengths count one fish each", "[alk]") {
    auto k = key();
    std::vector<double> lengths{20.5, 21.0, 22.1, 25.0};
    auto c = k.apply(lengths);
    CHECK(c.total() == Approx(4));
    CHECK(c.numbers[0] == Approx(2.5));
    CHECK(c.numbers[2] == Approx(0.75));
}

TEST_CASE("classes without aged fish are reported or borrowed", "[alk]") {
    auto k = key();
    std::vector<double> lengths{18.0, 22.5, 30.0};
    std::vector<double> numbers{10, 40, 5};
    auto left = k.apply(lengths, numbers);
    CHECK(left.unaged == 15);
    REQUIRE(left.gaps.size() == 2);
    CHECK(left.gaps[0] == 18);
    CHECK(left.gaps[1] == 30);
    CHECK(left.total() == Approx(40));

    auto filled = k.apply(lengths, numbers, Gaps::nearest);
    CHECK(filled.unaged == 0);
    CHECK(filled.numbers[0] == Approx(10 + 20));
    CHECK(filled.numbers[2] == Approx(5 * 0.75));
}

TEST_CASE("the standard errors grow as fewer fish are aged", "[alk]") {
    std::vector<double> lengths{20.5, 22.5, 24.5};
    std::vector<double> numbers{100, 40, 80};
    auto small = key().apply(lengths, numbers);
    std::vector<double> many_l;
    std::vector<int> many_a;
    auto k = key();
    for (int rep = 0; rep < 10; ++rep) {
        for (double l : {20.1, 21.5, 22.0, 23.9, 22.4, 23.0, 24.0, 25.1, 24.8, 25.9}) {
            many_l.push_back(l);
        }
        for (int a : {1, 1, 1, 2, 2, 1, 2, 3, 3, 3}) {
            many_a.push_back(a);
        }
    }
    auto big = AgeLengthKey::build(many_l, many_a, LengthClasses{20, 2}).apply(lengths, numbers);
    CHECK(big.proportions[1] == Approx(small.proportions[1]));
    CHECK(small.se[1] > big.se[1]);
    CHECK(big.se[1] > 0);
}

TEST_CASE("keys refuse empty and negative input", "[alk]") {
    std::vector<double> none;
    std::vector<int> no_ages;
    CHECK_THROWS_AS(AgeLengthKey::build(none, no_ages, LengthClasses{0, 1}), ow::EstimateError);
    std::vector<double> l{20};
    std::vector<int> bad{-1};
    CHECK_THROWS_AS(AgeLengthKey::build(l, bad, LengthClasses{0, 1}), ow::InputError);
    std::vector<int> one{2};
    CHECK_THROWS(AgeLengthKey::build(l, one, LengthClasses{0, 0}));
    std::vector<double> neg{-4};
    CHECK_THROWS_AS(AgeLengthKey::build(l, one, LengthClasses{0, 1}).apply(l, neg), ow::InputError);
}
