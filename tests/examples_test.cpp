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
    auto delta = run({"survey", "--delta", "--strata", example("surveys/strata.csv"),
                      example("surveys/tows.csv")});
    CHECK(delta.status == 0);
    CHECK_THAT(delta.out, ContainsSubstring("by Pennington's delta distribution"));
    CHECK(run({"mark", example("surveys/census.csv")}).status == 0);
    CHECK(run({"depletion", "--removal", example("surveys/removal.csv")}).status == 0);
    CHECK(run({"depletion", example("surveys/depletion.csv")}).status == 0);
}

TEST_CASE("tables come out as comma separated values", "[examples]") {
    auto vpa =
        run({"vpa", "--csv", "--stock", whiting, "--index",
             example("north-shoal-whiting/survey.csv"), example("north-shoal-whiting/catch.csv")});
    CHECK(vpa.status == 0);
    CHECK(vpa.out.rfind("year,recruits age 1,SSB t,F2-4,catch,catch t\n2009,", 0) == 0);
    CHECK(vpa.out.find("Virtual population") == std::string::npos);
    auto ypr = run({"ypr", "--csv", whiting});
    CHECK(ypr.out.rfind("F,yield/R,catch/R,SSB/R,SPR\n0.00,0.00,", 0) == 0);
    auto cpue = run({"cpue", "--csv", "--factors", "vessel", example("fisheries/logbook.csv")});
    CHECK(cpue.out.rfind("year,nominal,standardised,cv,positive\n2015,", 0) == 0);
    auto lengths = run({"lengths", "--csv", example("north-shoal-whiting/market-lengths.csv")});
    CHECK(lengths.out.rfind("length,fish,percent,cumulative\n", 0) == 0);
    CHECK(lengths.out.find("100.0\n") != std::string::npos);
    auto back = run({"lengths", "--csv", "-"}, "length,number\n20,3\n21,5\n");
    CHECK(back.out == "length,fish,percent,cumulative\n20,3,37.5,37.5\n21,5,62.5,100.0\n");
}

TEST_CASE("status judges the whiting against its reference points", "[examples]") {
    auto r = run({"status", "--stock", whiting, "--index",
                  example("north-shoal-whiting/survey.csv") + "@0.6",
                  example("north-shoal-whiting/catch.csv")});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Status of North Shoal whiting in 2024"));
    CHECK_THAT(r.out, ContainsSubstring("the hockey stick break point"));
    CHECK_THAT(r.out, ContainsSubstring("MSY Btrigger t"));
    CHECK_THAT(r.out, ContainsSubstring("the stock is "));
    CHECK_THAT(r.out, ContainsSubstring("the advice rule would set F at"));
    auto loss =
        run({"status", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
             "--blim-from", "bloss", example("north-shoal-whiting/catch.csv")});
    CHECK_THAT(loss.out, ContainsSubstring("Bloss"));
    auto given =
        run({"status", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
             "--blim", "60000", example("north-shoal-whiting/catch.csv")});
    CHECK_THAT(given.out, ContainsSubstring("Blim t           60000  given"));
    CHECK(run({"status", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
               "--blim-from", "guess", example("north-shoal-whiting/catch.csv")})
              .status == 2);
}

TEST_CASE("consistency judges the whiting survey", "[examples]") {
    auto r = run({"consistency", example("north-shoal-whiting/survey.csv")});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("1 to 2"));
    CHECK_THAT(r.out, ContainsSubstring("6 to 7"));
    CHECK_THAT(r.out, ContainsSubstring("mean r over pairs"));
    CHECK(run({"consistency"}).status == 2);
    auto short_survey = run({"consistency", "-"}, "year,1,2\n2020,1,2\n2021,2,1\n");
    CHECK(short_survey.status == 1);
    CHECK_THAT(short_survey.err, ContainsSubstring("three cohorts"));
}

TEST_CASE("the whiting catch is checked against its landings", "[examples]") {
    auto landings = example("north-shoal-whiting/landings.csv");
    auto r = run({"vpa", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
                  "--landings", landings, example("north-shoal-whiting/catch.csv")});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("sum of products against reported landings\n"));
    CHECK_THAT(r.out, ContainsSubstring("catch x weight t"));
    auto fixed =
        run({"vpa", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
             "--landings", landings, "--sop-correct", example("north-shoal-whiting/catch.csv")});
    CHECK_THAT(fixed.out, ContainsSubstring("catches corrected to match"));
    auto shrunk =
        run({"vpa", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
             "--shrink", "0.5", example("north-shoal-whiting/catch.csv")});
    CHECK(shrunk.status == 0);
    CHECK_THAT(shrunk.out, ContainsSubstring("shrunk toward its mean of the 5 years before"));
    CHECK(run({"vpa", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
               "--shrink", "-1", example("north-shoal-whiting/catch.csv")})
              .status == 2);
    CHECK(run({"vpa", "--stock", whiting, "--terminal-f", "0.5", "--sop-correct",
               example("north-shoal-whiting/catch.csv")})
              .status == 2);
}

TEST_CASE("forecast tabulates the whiting's catch options", "[examples]") {
    auto r = run({"forecast", "--stock", whiting, "--index",
                  example("north-shoal-whiting/survey.csv") + "@0.6",
                  example("north-shoal-whiting/catch.csv")});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("intermediate year 2025 at status quo F"));
    CHECK_THAT(r.out, ContainsSubstring("catch 2026 t"));
    CHECK_THAT(r.out, ContainsSubstring("F status quo x 1.25"));
    CHECK_THAT(r.out, ContainsSubstring("Fmsy"));
    CHECK_THAT(r.out, ContainsSubstring("F0.1"));
    CHECK(run({"forecast", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
               "--recent", "40", example("north-shoal-whiting/catch.csv")})
              .status == 2);
}
