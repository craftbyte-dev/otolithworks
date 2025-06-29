#include "otolithworks/sheet.hpp"

#include <filesystem>
#include <fstream>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "otolithworks/error.hpp"

using Catch::Matchers::ContainsSubstring;
using ow::InputError;
using ow::Sheet;

TEST_CASE("a sheet reads its header and rows", "[sheet]") {
    auto s = Sheet::parse(
        "fish,length_cm,age\n"
        "# reader two re-read these\n"
        "A1, 31.5 ,2\n"
        "\n"
        "A2,44.0,4\n");
    REQUIRE(s.rows() == 2);
    CHECK(s.header().size() == 3);
    CHECK(s.cell(0, 1) == "31.5");
    CHECK(s.number(1, 1) == 44.0);
    CHECK(s.integer(1, 2) == 4);
    CHECK(s.line(0) == 3);
    CHECK(s.line(1) == 5);
}

TEST_CASE("columns are matched loosely and by any of their names", "[sheet]") {
    auto s = Sheet::parse("Fish ID,Total Length,Weight-g\nx,1,2\n");
    CHECK(s.column({"total_length"}) == 1u);
    CHECK(s.column({"tl", "TOTAL-LENGTH"}) == 1u);
    CHECK(s.column({"weight_g"}) == 2u);
    CHECK_FALSE(s.column({"age"}).has_value());
    CHECK(s.need({"fish_id"}, "fish") == 0u);
    CHECK_THROWS_WITH(s.need({"age", "ring_count"}, "age"),
                      ContainsSubstring("no age column (age, ring_count)"));
}

TEST_CASE("quoted fields keep their commas and quotes", "[sheet]") {
    auto s = Sheet::parse("station,note\nS4,\"rough, \"\"short tow\"\"\"\n");
    CHECK(s.cell(0, 1) == "rough, \"short tow\"");
    CHECK_THROWS_WITH(Sheet::parse("a,b\n1,\"open\n"), ContainsSubstring("line 2"));
}

TEST_CASE("short rows read blank and long rows are refused", "[sheet]") {
    auto s = Sheet::parse("length,age,sex\n40,3\n41,3,F,,\n");
    CHECK(s.cell(0, 2).empty());
    CHECK_FALSE(s.maybe_number(0, 2).has_value());
    CHECK(s.cell(1, 2) == "F");
    CHECK_THROWS_WITH(Sheet::parse("a,b\n1,2,3\n"),
                      ContainsSubstring("row has 3 fields but the header names 2"));
}

TEST_CASE("cells that are not numbers name their column and line", "[sheet]") {
    auto s = Sheet::parse("length,age\n40,three\n,2\n");
    CHECK_THROWS_WITH(s.integer(0, 1), ContainsSubstring("line 2: age is not a whole number"));
    CHECK_THROWS_WITH(s.number(1, 0), ContainsSubstring("line 3: length is blank"));
    CHECK_THROWS_WITH(s.maybe_number(0, 1), ContainsSubstring("age is not a number: three"));
}

TEST_CASE("a header must exist and name each column once", "[sheet]") {
    CHECK_THROWS_WITH(Sheet::parse("# nothing\n\n"), ContainsSubstring("no header row"));
    CHECK_THROWS_WITH(Sheet::parse("Length,length\n"), ContainsSubstring("names length twice"));
}

TEST_CASE("a byte order mark and carriage returns are ignored", "[sheet]") {
    auto s = Sheet::parse(
        "\xEF\xBB\xBF"
        "age,count\r\n1,20\r\n2,31\r\n");
    CHECK(s.header()[0] == "age");
    CHECK(s.integer(1, 1) == 31);
}

TEST_CASE("sheets are read from files", "[sheet]") {
    auto path = std::filesystem::temp_directory_path() / "otolithworks-sheet-test.csv";
    {
        std::ofstream out(path, std::ios::binary);
        out << "age,count\n3,12\n";
    }
    auto s = Sheet::read(path);
    std::filesystem::remove(path);
    CHECK(s.integer(0, 1) == 12);
    CHECK_THROWS_AS(Sheet::read(path), InputError);
}

TEST_CASE("errors from a file name it", "[sheet]") {
    auto path = std::filesystem::temp_directory_path() / "otolithworks-named-sheet.csv";
    {
        std::ofstream out(path, std::ios::binary);
        out << "age,count\n3,twelve\n4,\n";
    }
    auto s = Sheet::read(path);
    CHECK(s.source() == "otolithworks-named-sheet.csv");
    CHECK_THROWS_WITH(s.integer(0, 1),
                      "otolithworks-named-sheet.csv, line 2: count is not a whole number: twelve");
    CHECK_THROWS_WITH(s.number(1, 1), ContainsSubstring("sheet.csv, line 3: count is blank"));
    CHECK_THROWS_WITH(s.need({"length"}, "length"), ContainsSubstring("sheet.csv: the sheet has"));
    {
        std::ofstream out(path, std::ios::binary);
        out << "a,b\n1,2,3\n";
    }
    CHECK_THROWS_WITH(Sheet::read(path), ContainsSubstring("named-sheet.csv, line 2: the row has"));
    std::filesystem::remove(path);
}

TEST_CASE("an input error keeps its parts", "[sheet]") {
    InputError e("k is missing", 7);
    CHECK(std::string(e.what()) == "line 7: k is missing");
    auto named = e.from("stock.ini");
    CHECK(std::string(named.what()) == "stock.ini, line 7: k is missing");
    CHECK(named.detail() == "k is missing");
    CHECK(named.line() == 7);
    CHECK(named.from("other.ini").source() == "stock.ini");
    CHECK(std::string(InputError("no file", 0, "a.csv").what()) == "a.csv: no file");
}
