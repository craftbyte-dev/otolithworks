#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "cli_support.hpp"

using Catch::Matchers::ContainsSubstring;
using cli_test::run;

namespace {

/// A file in the examples folder.
std::string example(const std::string& name) {
    return std::string(OTOLITHWORKS_EXAMPLES) + "/" + name;
}

const std::string whiting = example("north-shoal-whiting/whiting.ini");

}  // namespace

TEST_CASE("the whiting assessment runs from its example files", "[examples]") {
    auto vpa = run({"vpa", "--stock", whiting, "--index",
                    example("north-shoal-whiting/survey.csv") + "@0.6", "--retro", "3",
                    example("north-shoal-whiting/catch.csv")});
    CHECK(vpa.status == 0);
    CHECK_THAT(vpa.out, ContainsSubstring("North Shoal whiting, 2009 to 2024"));
    CHECK_THAT(vpa.out, ContainsSubstring("Mohn's rho"));
    auto ypr = run({"ypr", whiting});
    CHECK(ypr.status == 0);
    CHECK_THAT(ypr.out, ContainsSubstring("F0.1"));
    auto msy = run({"msy", whiting});
    CHECK(msy.status == 0);
    CHECK_THAT(msy.out, ContainsSubstring("steepness      0.780"));
    auto sr = run({"sr", example("north-shoal-whiting/recruitment.csv")});
    CHECK(sr.status == 0);
    auto project = run({"project", "--stock", whiting, "--from-f", "0.6", "--rule", "ices", "--f",
                        "0.29", "--btrigger", "150000", "--blim", "100000", "--replicates", "50"});
    CHECK(project.status == 0);
    CHECK_THAT(project.out, ContainsSubstring("ICES advice rule"));
}

TEST_CASE("the whiting samples give back the stock's biology", "[examples]") {
    auto fish = example("north-shoal-whiting/fish.csv");
    auto lengths = example("north-shoal-whiting/market-lengths.csv");
    auto growth = run({"growth", fish});
    CHECK(growth.status == 0);
    auto lw = run({"lw", fish});
    CHECK(lw.status == 0);
    CHECK_THAT(lw.out, ContainsSubstring("L^3.1"));
    auto maturity = run({"maturity", fish});
    CHECK(maturity.status == 0);
    CHECK_THAT(maturity.out, ContainsSubstring("L50 22."));
    CHECK(run({"alk", "--fill", fish, lengths}).status == 0);
    CHECK(run({"lengths", "--mls", "27", lengths}).status == 0);
    CHECK(run({"lbi", "--stock", whiting, lengths}).status == 0);
    CHECK(run({"mortality", "--stock", whiting}).status == 0);
    auto cc = run({"catchcurve", "--m", "0.25", example("north-shoal-whiting/catch-2024.csv")});
    CHECK(cc.status == 0);
    CHECK_THAT(cc.out, ContainsSubstring("Chapman-Robson"));
}

TEST_CASE("the otolith, fishery and survey examples run", "[examples]") {
    auto precision = run({"precision", example("otoliths/readings.csv")});
    CHECK(precision.status == 0);
    CHECK_THAT(precision.out, ContainsSubstring("read by 2 readers"));
    CHECK(run({"backcalc", example("otoliths/radii.csv")}).status == 0);
    auto cpue =
        run({"cpue", "--factors", "vessel,month", "--delta", example("fisheries/logbook.csv")});
    CHECK(cpue.status == 0);
    CHECK_THAT(cpue.out, ContainsSubstring("Orcadia"));
    CHECK(run({"production", example("fisheries/production.csv")}).status == 0);
    CHECK(run({"survey", "--strata", example("surveys/strata.csv"), "--allocate", "40",
               example("surveys/tows.csv")})
              .status == 0);
    CHECK(run({"mark", example("surveys/census.csv")}).status == 0);
    CHECK(run({"depletion", "--removal", example("surveys/removal.csv")}).status == 0);
    CHECK(run({"depletion", example("surveys/depletion.csv")}).status == 0);
}
