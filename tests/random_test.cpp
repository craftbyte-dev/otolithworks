#include "otolithworks/random.hpp"

#include <cmath>
#include <numeric>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/stats.hpp"

using Catch::Approx;
using ow::Random;

TEST_CASE("the same seed gives the same draws everywhere", "[random]") {
    Random a(20250301);
    Random b(20250301);
    for (int i = 0; i < 5; ++i) {
        CHECK(a.next() == b.next());
    }
    Random c(1);
    // A fixed first value pins the engine, so a change to it shows here first.
    CHECK(c.next() == 0xb3f2af6d0fc710c5ULL);
    Random d(2);
    CHECK(Random(1).next() != d.next());
}

TEST_CASE("uniform draws fill the unit interval evenly", "[random]") {
    Random r(7);
    std::vector<double> u;
    for (int i = 0; i < 20000; ++i) {
        double x = r.uniform();
        REQUIRE(x >= 0);
        REQUIRE(x < 1);
        u.push_back(x);
    }
    CHECK(ow::stats::mean(u) == Approx(0.5).margin(0.01));
    CHECK(ow::stats::variance(u) == Approx(1.0 / 12).margin(0.003));
    std::vector<int> bins(10, 0);
    for (int i = 0; i < 10000; ++i) {
        ++bins[r.below(10)];
    }
    for (int n : bins) {
        CHECK(n > 900);
        CHECK(n < 1100);
    }
    CHECK_THROWS(r.below(0));
}

TEST_CASE("normal and lognormal draws", "[random]") {
    Random r(11);
    std::vector<double> z;
    std::vector<double> l;
    for (int i = 0; i < 20000; ++i) {
        z.push_back(r.normal(3, 2));
        l.push_back(r.lognormal(0, 0.5));
    }
    CHECK(ow::stats::mean(z) == Approx(3).margin(0.05));
    CHECK(ow::stats::sd(z) == Approx(2).margin(0.05));
    CHECK(ow::stats::mean(l) == Approx(std::exp(0.125)).margin(0.02));
    CHECK(ow::stats::median(l) == Approx(1).margin(0.02));
}

TEST_CASE("binomial and Poisson counts", "[random]") {
    Random r(13);
    std::vector<double> small;
    std::vector<double> large;
    std::vector<double> few;
    std::vector<double> many;
    for (int i = 0; i < 4000; ++i) {
        small.push_back(static_cast<double>(r.binomial(20, 0.3)));
        large.push_back(static_cast<double>(r.binomial(100000, 0.4)));
        few.push_back(static_cast<double>(r.poisson(3.5)));
        many.push_back(static_cast<double>(r.poisson(400)));
    }
    CHECK(ow::stats::mean(small) == Approx(6).margin(0.1));
    CHECK(ow::stats::variance(small) == Approx(4.2).margin(0.3));
    CHECK(ow::stats::mean(large) == Approx(40000).margin(10));
    CHECK(ow::stats::mean(few) == Approx(3.5).margin(0.1));
    CHECK(ow::stats::variance(few) == Approx(3.5).margin(0.3));
    CHECK(ow::stats::mean(many) == Approx(400).margin(1.5));
    CHECK(r.binomial(10, 0) == 0);
    CHECK(r.binomial(10, 1) == 10);
    CHECK(r.poisson(0) == 0);
    CHECK_THROWS(r.binomial(-1, 0.5));
    CHECK_THROWS(r.poisson(-1));
}

TEST_CASE("multinomial counts sum to the draws", "[random]") {
    Random r(17);
    std::vector<double> p{0.5, 0.3, 0.2};
    std::vector<double> share(3, 0);
    for (int i = 0; i < 500; ++i) {
        auto k = r.multinomial(1000, p);
        REQUIRE(std::accumulate(k.begin(), k.end(), 0L) == 1000);
        for (std::size_t j = 0; j < 3; ++j) {
            share[j] += static_cast<double>(k[j]) / 500000;
        }
    }
    CHECK(share[0] == Approx(0.5).margin(0.005));
    CHECK(share[2] == Approx(0.2).margin(0.005));
    std::vector<double> unscaled{5, 3, 2};
    CHECK(r.multinomial(10, unscaled).size() == 3);
    std::vector<double> none{0, 0};
    CHECK_THROWS(r.multinomial(5, none));
}
