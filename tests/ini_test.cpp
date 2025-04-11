#include "otolithworks/ini.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "otolithworks/error.hpp"

using Catch::Matchers::ContainsSubstring;
using ow::Ini;

namespace {

const char* stock =
    "# North Shoal whiting\n"
    "[stock]\n"
    "name = North Shoal whiting\n"
    "first age = 1\n"
    "Last_Age = 10   # plus group\n"
    "plus group = yes\n"
    "\n"
    "[growth]\n"
    "linf = 45.2\n"
    "k = 0.31\n"
    "\n"
    "[fleet  trawl]\n"
    "selectivity = 0.1, 0.5 0.9,1\n"
    "[fleet seine]\n"
    "l50 = 24\n";

}  // namespace

TEST_CASE("sections and keys are found loosely", "[ini]") {
    auto ini = Ini::parse(stock);
    CHECK(ini.sections().size() == 4);
    CHECK(ini.text("STOCK", "name") == "North Shoal whiting");
    CHECK(ini.number("stock", "first_age") == 1.0);
    CHECK(ini.number("stock", "last-age") == 10.0);
    CHECK(ini.number("growth", "linf") == 45.2);
    CHECK_FALSE(ini.number("growth", "t0").has_value());
    CHECK_FALSE(ini.text("maturity", "l50").has_value());
    CHECK(ini.section("fleet trawl") != nullptr);
    CHECK(ini.section("growth")->line == 8);
}

TEST_CASE("sections of a kind carry their labels", "[ini]") {
    auto ini = Ini::parse(stock);
    auto fleets = ini.sections_of("fleet");
    REQUIRE(fleets.size() == 2);
    CHECK(fleets[0]->label() == "trawl");
    CHECK(fleets[1]->label() == "seine");
    CHECK(ini.section("stock")->label().empty());
    auto sel = Ini::numbers(*fleets[0], "selectivity");
    REQUIRE(sel.has_value());
    CHECK(*sel == std::vector<double>{0.1, 0.5, 0.9, 1});
    CHECK(Ini::need(*fleets[1], "l50") == 24);
    CHECK_THROWS_WITH(Ini::need(*fleets[1], "l95"), ContainsSubstring("[fleet seine] needs l95"));
}

TEST_CASE("flags read yes and no in their usual spellings", "[ini]") {
    auto ini = Ini::parse("[a]\nx = Yes\ny = off\nz = maybe\n");
    const auto& s = *ini.section("a");
    CHECK(Ini::flag(s, "x") == true);
    CHECK(Ini::flag(s, "y") == false);
    CHECK_FALSE(Ini::flag(s, "w").has_value());
    CHECK_THROWS_WITH(Ini::flag(s, "z"), ContainsSubstring("line 4"));
}

TEST_CASE("keys that were never read are reported", "[ini]") {
    auto ini = Ini::parse(stock);
    ini.text("stock", "name");
    ini.number("growth", "linf");
    auto left = ini.unused();
    CHECK(left.size() == 6);
    CHECK(left[0] == "line 4: [stock] first age");
    CHECK(left.back() == "line 15: [fleet seine] l50");
}

TEST_CASE("values that are not numbers name their line", "[ini]") {
    auto ini = Ini::parse("[growth]\nlinf = 45 cm\nk = 0.3 0.4x\n");
    CHECK_THROWS_WITH(ini.number("growth", "linf"),
                      ContainsSubstring("line 2: [growth] linf is not a number: 45 cm"));
    CHECK_THROWS_WITH(Ini::numbers(*ini.section("growth"), "k"), ContainsSubstring("holds 0.4x"));
}

TEST_CASE("malformed files are refused with their line", "[ini]") {
    CHECK_THROWS_WITH(Ini::parse("linf = 3\n"), ContainsSubstring("before any [section]"));
    CHECK_THROWS_WITH(Ini::parse("[a]\nlinf\n"), ContainsSubstring("line 2: expected key = value"));
    CHECK_THROWS_WITH(Ini::parse("[a]\n= 3\n"), ContainsSubstring("needs a key"));
    CHECK_THROWS_WITH(Ini::parse("[a\n"), ContainsSubstring("must end with ]"));
    CHECK_THROWS_WITH(Ini::parse("[ ]\n"), ContainsSubstring("needs a name"));
    CHECK_THROWS_WITH(Ini::parse("[a]\nk = 1\nK = 2\n"), ContainsSubstring("given twice in [a]"));
    CHECK_THROWS_WITH(Ini::parse("[a]\n[A]\n"), ContainsSubstring("section [A] is given twice"));
    CHECK_THROWS_AS(Ini::read("no-such-stock-file.ini"), ow::InputError);
}
