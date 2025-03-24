#include "otolithworks/age_reading.hpp"

#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;

TEST_CASE("readers who always agree have no error", "[age-reading]") {
    ow::Readings same{{3, 3}, {5, 5}, {1, 1}};
    auto p = ow::precision(same);
    CHECK(p.fish == 3);
    CHECK(p.exact == 1);
    CHECK(p.within_one == 1);
    CHECK(p.ape == 0);
    CHECK(p.cv == 0);
}

TEST_CASE("APE and CV for a worked pair of readings", "[age-reading]") {
    // Fish one: 4 and 6, mean 5: APE 20%, CV 28.28%. Fish two: 2 and 2. Fish three: 0 and 1,
    // mean 0.5: APE 100%, CV 141.4%.
    ow::Readings r{{4, 6}, {2, 2}, {0, 1}};
    auto p = ow::precision(r);
    CHECK(p.exact == Approx(1.0 / 3));
    CHECK(p.within_one == Approx(2.0 / 3));
    CHECK(p.ape == Approx((20.0 + 0 + 100) / 3));
    CHECK(p.cv == Approx((28.2842712 + 0 + 141.4213562) / 3));
}

TEST_CASE("fish with a mean age of zero are left out of APE and CV", "[age-reading]") {
    ow::Readings r{{0, 0, 0}, {3, 4, 3}};
    auto p = ow::precision(r);
    CHECK(p.exact == 0.5);
    CHECK(p.ape == Approx(100.0 / 3 * (1.0 / 3 + 2.0 / 3 + 1.0 / 3) / (10.0 / 3)));
}

TEST_CASE("precision refuses readings that do not line up", "[age-reading]") {
    CHECK_THROWS_AS(ow::precision({}), ow::EstimateError);
    CHECK_THROWS_AS(ow::precision({{3}, {4}}), ow::EstimateError);
    CHECK_THROWS_AS(ow::precision({{3, 4}, {4}}), ow::InputError);
    CHECK_THROWS_AS(ow::precision({{3, -1}}), ow::InputError);
}

TEST_CASE("an age bias table shows where reader two drifts", "[age-reading]") {
    std::vector<int> one{2, 2, 2, 5, 5, 5, 5, 7};
    std::vector<int> two{2, 2, 2, 6, 6, 7, 6, 8};
    auto t = ow::bias_table(one, two);
    REQUIRE(t.size() == 3);
    CHECK(t[0].age == 2);
    CHECK(t[0].n == 3);
    CHECK(t[0].mean == 2);
    CHECK(t[0].se == 0);
    CHECK(t[0].p == 1);
    CHECK(t[1].age == 5);
    CHECK(t[1].mean == Approx(6.25));
    CHECK(t[1].se == Approx(0.25));
    CHECK(t[1].p < 0.05);
    CHECK(t[2].n == 1);
    CHECK(t[2].p == 1);
}

TEST_CASE("a consistent shift with no spread is certain bias", "[age-reading]") {
    std::vector<int> one{4, 4, 4};
    std::vector<int> two{5, 5, 5};
    auto t = ow::bias_table(one, two);
    CHECK(t[0].p == 0);
}

TEST_CASE("Bowker's test counts each off diagonal pair of cells", "[age-reading]") {
    // Cells (3,4) x6 and (4,3) x2: (6-2)^2/8 = 2. Cells (5,7) x3 and none back: 3.
    std::vector<int> one{3, 3, 3, 3, 3, 3, 4, 4, 5, 5, 5, 6};
    std::vector<int> two{4, 4, 4, 4, 4, 4, 3, 3, 7, 7, 7, 6};
    auto b = ow::bowker(one, two);
    CHECK(b.chi_square == Approx(5));
    CHECK(b.df == 2);
    CHECK(b.p == Approx(0.0820849986));
    std::vector<int> agree{1, 2, 3};
    auto none = ow::bowker(agree, agree);
    CHECK(none.df == 0);
    CHECK(none.p == 1);
}

TEST_CASE("Evans and Hoenig pool by distance from the diagonal", "[age-reading]") {
    std::vector<int> one{3, 3, 3, 3, 3, 3, 4, 4, 5, 5, 5, 6};
    std::vector<int> two{4, 4, 4, 4, 4, 4, 3, 3, 7, 7, 7, 6};
    auto e = ow::evans_hoenig(one, two);
    // Distance one: two read older 6 times, younger 2: 2. Distance two: 3 against 0: 3.
    CHECK(e.chi_square == Approx(5));
    CHECK(e.df == 2);
    std::vector<int> a{1};
    std::vector<int> b{1, 2};
    CHECK_THROWS(ow::evans_hoenig(a, b));
    std::vector<int> none;
    CHECK_THROWS_AS(ow::bowker(none, none), ow::EstimateError);
}
