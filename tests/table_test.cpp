#include "otolithworks/table.hpp"

#include <sstream>
#include <stdexcept>

#include <catch2/catch_test_macros.hpp>

using ow::Table;

TEST_CASE("a table pads its columns to the widest cell", "[table]") {
    Table t;
    t.column("stratum", Table::Align::left).column("tows");
    t.row({"inner", "8"}).row({"banks", "12"}).row({"deep"});
    std::ostringstream out;
    t.print(out);
    CHECK(out.str() ==
          "  stratum  tows\n"
          "  -------------\n"
          "  inner       8\n"
          "  banks      12\n"
          "  deep\n");
    CHECK(t.rows() == 3);
    CHECK(t.columns() == 2);
    CHECK_THROWS_AS(t.row({"a", "b", "c"}), std::logic_error);
}

TEST_CASE("csv quotes the cells that need it", "[table]") {
    Table t;
    t.column("vessel", Table::Align::left).column("note", Table::Align::left);
    t.row({"Morning Star", "a \"short\" trip"}).row({"Kittiwake", "nets, lines"}).row({" padded "});
    std::ostringstream out;
    t.print_csv(out);
    CHECK(out.str() ==
          "vessel,note\n"
          "Morning Star,\"a \"\"short\"\" trip\"\n"
          "Kittiwake,\"nets, lines\"\n"
          "\" padded \",\n");
    CHECK(ow::fixed_or_dash(std::nullopt, 2) == "-");
    CHECK(ow::fixed_or_dash(1.234, 2) == "1.23");
}
