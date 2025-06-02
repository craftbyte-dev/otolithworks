#include "otolithworks/json.hpp"

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <catch2/catch_test_macros.hpp>

using ow::JsonWriter;

TEST_CASE("objects, arrays and values nest with indents", "[json]") {
    std::ostringstream out;
    JsonWriter j(out);
    std::vector<double> f{0.25, 0.5};
    j.begin_object()
        .key("stock")
        .value("North Shoal whiting")
        .key("years")
        .value(12)
        .key("plus group")
        .value(true)
        .key("fbar")
        .numbers(f)
        .key("fleets")
        .begin_array()
        .value("trawl")
        .value("seine")
        .end_array()
        .key("none")
        .null()
        .end_object();
    j.finish();
    CHECK(out.str() ==
          "{\n"
          "  \"stock\": \"North Shoal whiting\",\n"
          "  \"years\": 12,\n"
          "  \"plus group\": true,\n"
          "  \"fbar\": [0.25, 0.5],\n"
          "  \"fleets\": [\n"
          "    \"trawl\",\n"
          "    \"seine\"\n"
          "  ],\n"
          "  \"none\": null\n"
          "}\n");
}

TEST_CASE("numbers that are not finite become null", "[json]") {
    std::ostringstream out;
    JsonWriter j(out);
    std::vector<double> v{1.5, std::numeric_limits<double>::quiet_NaN()};
    j.begin_array()
        .value(std::numeric_limits<double>::infinity())
        .numbers(v)
        .value(1e-7)
        .end_array();
    j.finish();
    CHECK(out.str() == "[\n  null,\n  [1.5, null],\n  1e-07\n]\n");
}

TEST_CASE("strings are escaped", "[json]") {
    CHECK(ow::json_quote("a \"b\" \\ c") == "\"a \\\"b\\\" \\\\ c\"");
    CHECK(ow::json_quote("line\nnext\ttab") == "\"line\\nnext\\ttab\"");
    CHECK(ow::json_quote(std::string(1, '\x01')) == "\"\\u0001\"");
}

TEST_CASE("empty containers stay on one line", "[json]") {
    std::ostringstream out;
    JsonWriter j(out);
    j.begin_object().key("a").begin_array().end_array().key("b").begin_object().end_object();
    j.end_object().finish();
    CHECK(out.str() == "{\n  \"a\": [],\n  \"b\": {}\n}\n");
}

TEST_CASE("misuse is a logic error", "[json]") {
    std::ostringstream out;
    JsonWriter j(out);
    j.begin_object();
    CHECK_THROWS_AS(j.value(1), std::logic_error);
    CHECK_THROWS_AS(j.end_array(), std::logic_error);
    CHECK_THROWS_AS(j.finish(), std::logic_error);
    j.key("x");
    CHECK_THROWS_AS(j.key("y"), std::logic_error);
    CHECK_THROWS_AS(j.end_object(), std::logic_error);
    j.value(2).end_object().finish();
    CHECK_THROWS_AS(j.value(3), std::logic_error);
    std::ostringstream other;
    JsonWriter k(other);
    k.begin_array();
    CHECK_THROWS_AS(k.key("z"), std::logic_error);
}
