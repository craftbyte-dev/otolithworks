#include "otolithworks/stock.hpp"

#include <string>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "otolithworks/error.hpp"
#include "otolithworks/natural_mortality.hpp"

using Catch::Approx;
using Catch::Matchers::ContainsSubstring;
using ow::Ini;

namespace {

const std::string whiting =
    "[stock]\n"
    "name = North Shoal whiting\n"
    "first age = 1\n"
    "last age = 8\n"
    "fbar from = 2\n"
    "fbar to = 5\n"
    "spawning = 0.25\n"
    "[growth]\n"
    "linf = 45\n"
    "k = 0.3\n"
    "t0 = -0.3\n"
    "[length weight]\n"
    "a = 0.006\n"
    "b = 3.1\n"
    "[maturity]\n"
    "l50 = 22\n"
    "l95 = 27\n"
    "[selectivity]\n"
    "l50 = 25\n"
    "l95 = 30\n"
    "[mortality]\n"
    "m = 0.2\n";

}  // namespace

TEST_CASE("a stock file gives its biology and schedule", "[stock]") {
    auto st = ow::load_stock(Ini::parse(whiting));
    CHECK(st.name == "North Shoal whiting");
    CHECK(st.biology.growth.linf == 45);
    CHECK(st.biology.spawning == 0.25);
    CHECK(st.fbar_from == 2);
    CHECK(st.fbar_to == 5);
    CHECK(st.schedule.size() == 8);
    CHECK(st.schedule.f_before_spawning == 0.25);
    CHECK(st.schedule.m[3] == 0.2);
    CHECK(st.biology.maturity.x50() == Approx(22));
    CHECK_FALSE(st.recruitment.has_value());
    CHECK(st.unused.empty());
}

TEST_CASE("tables at age take the place of the curves", "[stock]") {
    auto text = whiting +
                "[at age]\n"
                "maturity = 0 0.2 0.7 1 1 1 1 1\n"
                "m = 0.4, 0.3, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2\n";
    auto st = ow::load_stock(Ini::parse(text));
    CHECK(st.schedule.maturity[1] == 0.2);
    CHECK(st.schedule.m[0] == 0.4);
    auto bad = whiting + "[at age]\nmaturity = 0 0.5 1\n";
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(bad)), ContainsSubstring("3 values for 8 ages"));
}

TEST_CASE("M can come from the maximum age", "[stock]") {
    auto text = whiting;
    text.replace(text.find("m = 0.2"), 7, "max age = 14");
    auto st = ow::load_stock(Ini::parse(text));
    CHECK(st.biology.m == Approx(ow::then_max_age(14)));
    CHECK(st.max_age == 14.0);
}

TEST_CASE("recruitment by steepness or by its parameters", "[stock]") {
    auto steep = ow::load_stock(
        Ini::parse(whiting + "[recruitment]\nsteepness = 0.8\nr0 = 20000\nsigma = 0.5\n"));
    REQUIRE(steep.recruitment.has_value());
    double phi0 = ow::per_recruit(steep.schedule, 0).ssb;
    CHECK(steep.recruitment->steepness(phi0) == Approx(0.8));
    CHECK(steep.recruitment->equilibrium_recruits(phi0) == Approx(20000));
    CHECK(steep.recruitment_sigma == 0.5);
    auto runs = ow::load_stock(Ini::parse(
        whiting + "[recruitment]\nsteepness = 0.8\nr0 = 20000\nsigma = 0.5\nrho = 0.6\n"));
    CHECK(runs.recruitment_rho == 0.6);
    CHECK_THROWS_AS(
        ow::load_stock(Ini::parse(whiting + "[recruitment]\na = 4\nb = 0.1\nrho = 1.5\n")),
        ow::InputError);
    auto direct =
        ow::load_stock(Ini::parse(whiting + "[recruitment]\nmodel = ricker\na = 4\nb = 0.001\n"));
    CHECK(direct.recruitment->model == ow::Recruitment::ricker);
    CHECK(direct.recruitment->a == 4);
    auto half = whiting + "[recruitment]\nsteepness = 0.8\n";
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(half)), ContainsSubstring("go together"));
}

TEST_CASE("misspelt keys are kept for a warning", "[stock]") {
    auto st = ow::load_stock(Ini::parse(whiting + "[growth extra]\nlinfinity = 50\n"));
    REQUIRE(st.unused.size() == 1);
    CHECK_THAT(st.unused[0], ContainsSubstring("linfinity"));
}

TEST_CASE("stock files with missing or impossible values", "[stock]") {
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse("[growth]\nlinf = 4\n")),
                      ContainsSubstring("no [stock] section"));
    auto no_k = whiting;
    no_k.replace(no_k.find("k = 0.3\n"), 8, "");
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(no_k)), ContainsSubstring("[growth] needs k"));
    auto fbar = whiting;
    fbar.replace(fbar.find("fbar to = 5"), 11, "fbar to = 9");
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(fbar)), ContainsSubstring("F-bar ages"));
    auto half_year = whiting;
    half_year.replace(half_year.find("last age = 8"), 12, "last age = 8.5");
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(half_year)), ContainsSubstring("whole number"));
    auto spawn = whiting;
    spawn.replace(spawn.find("spawning = 0.25"), 15, "spawning = 1.2");
    CHECK_THROWS_AS(ow::load_stock(Ini::parse(spawn)), ow::InputError);
}

TEST_CASE("a stock's units turn its sums into tonnes", "[stock]") {
    auto st = ow::load_stock(Ini::parse(whiting));
    CHECK(st.count == ow::units::Count::thousands);
    CHECK(st.weight_unit == ow::units::Weight::g);
    CHECK(st.tonnes(1200 * 450.0) == Approx(540));
    CHECK(st.linf_cm() == 45);
    auto text = whiting;
    text.replace(text.find("[growth]"), 8,
                 "length unit = mm\nweight unit = kg\nnumbers = millions\n[growth]");
    text.replace(text.find("linf = 45"), 9, "linf = 450");
    auto mm = ow::load_stock(Ini::parse(text));
    CHECK(mm.linf_cm() == Approx(45));
    CHECK(mm.tonnes(2) == Approx(2000));
    auto bad = whiting;
    bad.replace(bad.find("[growth]"), 8, "weight unit = stone\n[growth]");
    CHECK_THROWS_WITH(ow::load_stock(Ini::parse(bad)), ContainsSubstring("unknown weight unit"));
}
