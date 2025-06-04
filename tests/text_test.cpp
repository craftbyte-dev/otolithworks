#include "otolithworks/text.hpp"

#include <catch2/catch_test_macros.hpp>

namespace text = ow::text;

TEST_CASE("trim removes surrounding whitespace only", "[text]") {
    CHECK(text::trim("  a b \t\r\n") == "a b");
    CHECK(text::trim("") == "");
    CHECK(text::trim(" \t ") == "");
}

TEST_CASE("a comment needs a hash at the start or after a space", "[text]") {
    CHECK(text::strip_comment("linf = 62.5  # from the 2024 fit") == "linf = 62.5");
    CHECK(text::strip_comment("# whole line").empty());
    CHECK(text::strip_comment("tag = T#4471") == "tag = T#4471");
    CHECK(text::strip_comment("plain") == "plain");
}

TEST_CASE("fields split on runs of whitespace", "[text]") {
    auto f = text::fields("  3\t41.5   F  0.82 ");
    REQUIRE(f.size() == 4);
    CHECK(f[0] == "3");
    CHECK(f[2] == "F");
    CHECK(f[3] == "0.82");
    CHECK(text::fields("   ").empty());
}

TEST_CASE("split keeps empty pieces between separators", "[text]") {
    auto p = text::split("a, b,,c ", ',');
    REQUIRE(p.size() == 4);
    CHECK(p[1] == "b");
    CHECK(p[2].empty());
    CHECK(p[3] == "c");
    CHECK(text::split("  ", ',').empty());
}

TEST_CASE("case-insensitive comparison and case mapping", "[text]") {
    CHECK(text::iequals("Length", "LENGTH"));
    CHECK_FALSE(text::iequals("age", "ages"));
    CHECK(text::istarts_with("Weight_g", "weight"));
    CHECK_FALSE(text::istarts_with("wt", "weight"));
    CHECK(text::lower("TotalLength") == "totallength");
    CHECK(text::upper("ices 4a") == "ICES 4A");
}

TEST_CASE("numbers must fill the whole field", "[text]") {
    CHECK(text::number("12") == 12.0);
    CHECK(text::number(" -3.5 ") == -3.5);
    CHECK(text::number("1e3") == 1000.0);
    CHECK(text::number("+0.25") == 0.25);
    for (const char* bad : {"", "-", ".", "12cm", "1,5", "0x10", "inf", "nan", "1e999", "e"}) {
        INFO(bad);
        CHECK_FALSE(text::number(bad).has_value());
    }
}

TEST_CASE("integers refuse fractions and trailing text", "[text]") {
    CHECK(text::integer("7") == 7);
    CHECK(text::integer("+12") == 12);
    CHECK(text::integer(" -2 ") == -2);
    for (const char* bad : {"", "3.0", "4+", "1e2", "nine", "99999999999"}) {
        INFO(bad);
        CHECK_FALSE(text::integer(bad).has_value());
    }
}

TEST_CASE("fixed prints exactly the places asked for", "[text]") {
    CHECK(text::fixed(0.2, 3) == "0.200");
    CHECK(text::fixed(1234.5678, 1) == "1234.6");
    CHECK(text::fixed(-0.0004, 2) == "0.00");
    CHECK(text::fixed(-1.5, 0) == "-2");
    CHECK(text::fixed(2.5, 0) == "2");
}

TEST_CASE("significant keeps the figures asked for", "[text]") {
    CHECK(text::significant(0.000018734, 4) == "1.873e-05");
    CHECK(text::significant(22.722575, 4) == "22.72");
    CHECK(text::significant(250654031410633.6, 4) == "2.507e+14");
    CHECK(text::significant(1500, 4) == "1500");
}

TEST_CASE("format drops trailing zeros", "[text]") {
    CHECK(text::format(0.2, 3) == "0.2");
    CHECK(text::format(41.0, 2) == "41");
    CHECK(text::format(0.18375, 3) == "0.184");
    CHECK(text::format(-0.00001, 3) == "0");
    CHECK(text::format(1e-9, 4) == "0");
}
