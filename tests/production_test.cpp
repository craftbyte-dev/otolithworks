#include "otolithworks/production.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::Production;
using ow::ProductionModel;

TEST_CASE("production model names", "[production]") {
    CHECK(ow::parse_production("Schaefer") == Production::schaefer);
    CHECK(ow::parse_production("fox") == Production::fox);
    CHECK(ow::parse_production("Pella Tomlinson") == Production::pella_tomlinson);
    CHECK(ow::parse_production("pt") == Production::pella_tomlinson);
    CHECK_THROWS_AS(ow::parse_production("deriso"), ow::InputError);
    CHECK(ow::to_string(Production::fox) == "Fox");
}

TEST_CASE("Schaefer reference points", "[production]") {
    ProductionModel s{Production::schaefer, 0.4, 10000, 1};
    CHECK(s.b_msy() == 5000);
    CHECK(s.f_msy() == 0.2);
    CHECK(s.msy() == Approx(1000));
    CHECK(s.surplus(5000) == Approx(1000));
    CHECK(s.surplus(10000) == Approx(0));
    CHECK(s.surplus(0) == 0);
    CHECK(s.surplus(2500) < s.surplus(5000));
}

TEST_CASE("Fox and Pella-Tomlinson reference points", "[production]") {
    ProductionModel f{Production::fox, 0.3, 10000, 1};
    CHECK(f.b_msy() == Approx(10000 / std::exp(1.0)));
    CHECK(f.f_msy() == 0.3);
    CHECK(f.surplus(f.b_msy()) == Approx(f.msy()));
    CHECK(f.surplus(f.b_msy() * 1.05) < f.msy());
    ProductionModel pt{Production::pella_tomlinson, 0.4, 10000, 1};
    ProductionModel schaefer{Production::schaefer, 0.4, 10000, 1};
    CHECK(pt.msy() == Approx(schaefer.msy()));
    CHECK(pt.surplus(3000) == Approx(schaefer.surplus(3000)));
    ProductionModel skewed{Production::pella_tomlinson, 0.4, 10000, 0.2};
    CHECK(skewed.b_msy() < 0.5 * 10000);
    CHECK(skewed.surplus(skewed.b_msy()) == Approx(skewed.msy()));
    CHECK(skewed.surplus(skewed.b_msy() * 0.95) < skewed.msy());
}

TEST_CASE("projection follows the catch", "[production]") {
    ProductionModel s{Production::schaefer, 0.4, 10000, 1};
    std::vector<double> none(5, 0);
    auto b = s.project(2000, none);
    REQUIRE(b.size() == 6);
    CHECK(b[1] == Approx(2000 + 0.4 * 2000 * 0.8));
    CHECK(b[5] > b[4]);
    std::vector<double> msy(10, s.msy());
    auto steady = s.project(5000, msy);
    CHECK(steady.back() == Approx(5000));
    CHECK(s.replacement_yield(5000) == Approx(1000));
}

TEST_CASE("catches the stock cannot yield hit a floor", "[production]") {
    ProductionModel s{Production::schaefer, 0.4, 10000, 1};
    std::vector<double> heavy{3000, 3000, 3000};
    int crashed = 0;
    auto b = s.project(4000, heavy, &crashed);
    CHECK(crashed >= 1);
    CHECK(b.back() == Approx(1e-6 * 10000));
    std::vector<double> negative{-1};
    CHECK_THROWS_AS(s.project(4000, negative), ow::InputError);
    ProductionModel bad{Production::schaefer, 0, 10000, 1};
    CHECK_THROWS_AS(bad.project(1, heavy), ow::InputError);
}
