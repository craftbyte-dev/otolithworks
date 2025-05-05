#include "otolithworks/units.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"

using Catch::Approx;
namespace u = ow::units;

TEST_CASE("unit names are read in their usual spellings", "[units]") {
    CHECK(u::parse_length("MM") == u::Length::mm);
    CHECK(u::parse_length("centimetres") == u::Length::cm);
    CHECK(u::parse_length("in") == u::Length::inch);
    CHECK(u::parse_weight("g") == u::Weight::g);
    CHECK(u::parse_weight("Tonnes") == u::Weight::tonne);
    CHECK(u::parse_weight("lb") == u::Weight::lb);
    CHECK(u::parse_count("thousands") == u::Count::thousands);
    CHECK(u::parse_count("fish") == u::Count::fish);
    CHECK(u::parse_count("1000000") == u::Count::millions);
    CHECK_THROWS_AS(u::parse_length("fathoms"), ow::InputError);
    CHECK_THROWS_AS(u::parse_weight("stone"), ow::InputError);
    CHECK_THROWS_AS(u::parse_count("dozens"), ow::InputError);
}

TEST_CASE("units print as they are written", "[units]") {
    CHECK(u::to_string(u::Length::mm) == "mm");
    CHECK(u::to_string(u::Length::inch) == "in");
    CHECK(u::to_string(u::Weight::tonne) == "t");
    CHECK(u::to_string(u::Weight::lb) == "lb");
    CHECK(u::to_string(u::Count::millions) == "millions");
    CHECK(u::to_string(u::Count::fish) == "fish");
}

TEST_CASE("conversions between units", "[units]") {
    CHECK(u::convert(452, u::Length::mm, u::Length::cm) == Approx(45.2));
    CHECK(u::convert(10, u::Length::inch, u::Length::cm) == Approx(25.4));
    CHECK(u::convert(1500, u::Weight::g, u::Weight::kg) == Approx(1.5));
    CHECK(u::convert(1, u::Weight::lb, u::Weight::g) == Approx(453.59237));
    CHECK(u::convert(2, u::Weight::tonne, u::Weight::kg) == Approx(2000));
}

TEST_CASE("biomass in tonnes from numbers and weights", "[units]") {
    // 1200 thousand fish of 450 g are 540 tonnes.
    CHECK(u::tonnes(1200 * 450.0, u::Count::thousands, u::Weight::g) == Approx(540));
    // 3 million fish of 0.2 kg are 600 tonnes.
    CHECK(u::tonnes(3 * 0.2, u::Count::millions, u::Weight::kg) == Approx(600));
    CHECK(u::tonnes(5000, u::Count::fish, u::Weight::kg) == Approx(5));
}
