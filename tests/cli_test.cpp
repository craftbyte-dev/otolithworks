#include <filesystem>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "cli_support.hpp"

using Catch::Matchers::ContainsSubstring;
using cli_test::run;
using cli_test::scratch;

TEST_CASE("the program describes itself", "[cli]") {
    auto none = run({});
    CHECK(none.status == 2);
    CHECK_THAT(none.err, ContainsSubstring("usage: otolithworks COMMAND"));
    auto help = run({"help"});
    CHECK(help.status == 0);
    CHECK_THAT(help.out, ContainsSubstring("growth"));
    CHECK_THAT(help.out, ContainsSubstring("lw"));
    auto version = run({"--version"});
    CHECK(version.status == 0);
    CHECK_THAT(version.out, ContainsSubstring("otolithworks 0."));
    auto lw_help = run({"lw", "--help"});
    CHECK_THAT(lw_help.out, ContainsSubstring("--outliers SD"));
    CHECK(run({"help", "growth"}).status == 0);
    CHECK(run({"help", "nonsense"}).status == 2);
    auto unknown = run({"fly"});
    CHECK(unknown.status == 2);
    CHECK_THAT(unknown.err, ContainsSubstring("unknown command 'fly'"));
}

TEST_CASE("help files describes every file the commands read", "[cli]") {
    auto r = run({"help", "files"});
    CHECK(r.status == 0);
    for (const char* section :
         {"stock file (.ini)", "[recruitment]", "age readings", "otolith radii",
          "catch at age and indices", "logbook", "strata: stratum, area", "numbers at age"}) {
        INFO(section);
        CHECK_THAT(r.out, ContainsSubstring(section));
    }
    CHECK_THAT(run({"help"}).out, ContainsSubstring("help files"));
}
