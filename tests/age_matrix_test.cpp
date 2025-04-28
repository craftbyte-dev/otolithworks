#include "otolithworks/age_matrix.hpp"

#include <sstream>
#include <stdexcept>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "otolithworks/error.hpp"

using Catch::Matchers::ContainsSubstring;
using ow::AgeMatrix;
using ow::Sheet;

namespace {

const char* catches =
    "year,1,2,3,4+\n"
    "2019,120,340,210,90\n"
    "2020,150,300,,85\n"
    "2021,110,310,190,70\n";

}  // namespace

TEST_CASE("a catch at age matrix reads years and ages", "[age-matrix]") {
    auto m = AgeMatrix::from_sheet(Sheet::parse(catches));
    CHECK(m.first_year() == 2019);
    CHECK(m.last_year() == 2021);
    CHECK(m.first_age() == 1);
    CHECK(m.last_age() == 4);
    CHECK(m.plus_group());
    CHECK(m.years() == 3);
    CHECK(m.ages() == 4);
    CHECK(m.at(2020, 2) == 300);
    CHECK(m.at(2020, 3) == 0);
    CHECK(m.has(2021, 4));
    CHECK_FALSE(m.has(2022, 1));
    CHECK_THROWS_AS(m.at(2018, 1), std::out_of_range);
}

TEST_CASE("rows, columns and totals", "[age-matrix]") {
    auto m = AgeMatrix::from_sheet(Sheet::parse(catches), -1);
    CHECK(m.at(2020, 3) == -1);
    auto clean = AgeMatrix::from_sheet(Sheet::parse(catches));
    CHECK(clean.year(2019) == std::vector<double>{120, 340, 210, 90});
    CHECK(clean.age(1) == std::vector<double>{120, 150, 110});
    CHECK(clean.totals() == std::vector<double>{760, 535, 680});
    AgeMatrix w(2019, 1, 3, 4, true, 0.5);
    CHECK(clean.totals(w) == std::vector<double>{380, 267.5, 340});
    AgeMatrix other(2019, 1, 2, 4, true);
    CHECK_THROWS_AS(clean.totals(other), ow::InputError);
}

TEST_CASE("a retrospective peel drops the last years", "[age-matrix]") {
    auto m = AgeMatrix::from_sheet(Sheet::parse(catches));
    auto peeled = m.without_last(1);
    CHECK(peeled.last_year() == 2020);
    CHECK(peeled.at(2020, 2) == 300);
    CHECK(peeled.plus_group());
    CHECK_THROWS(m.without_last(3));
    CHECK(m.same_shape(m));
    CHECK_FALSE(m.same_shape(peeled));
}

TEST_CASE("a matrix writes what it reads", "[age-matrix]") {
    auto m = AgeMatrix::from_sheet(Sheet::parse(catches));
    std::ostringstream out;
    m.write(out, 1);
    CHECK_THAT(out.str(), ContainsSubstring("year,1,2,3,4+\n2019,120.0,340.0"));
    auto back = AgeMatrix::from_sheet(Sheet::parse(out.str()));
    CHECK(back.at(2021, 3) == 190);
}

TEST_CASE("badly formed matrices are refused", "[age-matrix]") {
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("age,1,2\n2020,1,2\n")),
                      ContainsSubstring("must be the year"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,1,3\n2020,1,2\n")),
                      ContainsSubstring("without gaps"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,1+,2\n2020,1,2\n")),
                      ContainsSubstring("plus group must be the last"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,one\n2020,1\n")),
                      ContainsSubstring("not an age"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,1\n2020,1\n2022,1\n")),
                      ContainsSubstring("line 3: years must follow"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,1\n2020,-4\n")),
                      ContainsSubstring("negative"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year,1\n")),
                      ContainsSubstring("no years"));
    CHECK_THROWS_WITH(AgeMatrix::from_sheet(Sheet::parse("year\n2020\n")),
                      ContainsSubstring("at least one age"));
    CHECK_THROWS_WITH(AgeMatrix::read("missing-catch.csv"), ContainsSubstring("cannot open"));
}
