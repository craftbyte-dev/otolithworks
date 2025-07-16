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
    auto iso = run({"ypr", "--isopleth", whiting});
    CHECK(iso.status == 0);
    CHECK_THAT(iso.out, ContainsSubstring("by length at first capture and F"));
    CHECK_THAT(iso.out, ContainsSubstring("the most yield on the grid at L50"));
    auto msy = run({"msy", whiting});
    CHECK(msy.status == 0);
    CHECK_THAT(msy.out, ContainsSubstring("steepness      0.780"));
    auto msy_json = run({"msy", "--json", whiting});
    CHECK(msy_json.status == 0);
    CHECK_THAT(msy_json.out, ContainsSubstring("\"steepness\": 0.78"));
    CHECK_THAT(msy_json.out, ContainsSubstring("\"fcrash\": 1."));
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
    CHECK_THAT(precision.out, ContainsSubstring("Chang's D"));
    auto by_age = run({"precision", "--by-age", example("otoliths/readings.csv")});
    CHECK_THAT(by_age.out, ContainsSubstring("precision by mean age"));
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

TEST_CASE("the production fit states the stock's status", "[examples]") {
    auto r = run({"production", example("fisheries/production.csv")});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("in 2024 B/Bmsy "));
    CHECK_THAT(r.out, ContainsSubstring(": the stock is "));
    auto json = run({"production", "--json", example("fisheries/production.csv")});
    CHECK(json.status == 0);
    CHECK_THAT(json.out, ContainsSubstring("\"b_over_bmsy\": ["));
    CHECK_THAT(json.out, ContainsSubstring("\"status\": \""));
    CHECK_THAT(json.out, ContainsSubstring("\"years\": [1990, 1991"));
    auto ahead = run(
        {"production", "--project", "5", "--catch", "9000", example("fisheries/production.csv")});
    CHECK(ahead.status == 0);
    CHECK_THAT(ahead.out, ContainsSubstring("projected at a catch of 9000 a year"));
    CHECK_THAT(ahead.out, ContainsSubstring("2029"));
    auto greedy = run(
        {"production", "--project", "20", "--catch", "40000", example("fisheries/production.csv")});
    CHECK_THAT(greedy.out, ContainsSubstring("more than the stock can yield"));
    CHECK(run({"production", "--catch", "100", example("fisheries/production.csv")}).status == 2);
    CHECK(run({"production", "--project", "2.5", example("fisheries/production.csv")}).status == 2);
}

TEST_CASE("the age composition and survey come out as CSV", "[examples]") {
    auto alk = run({"alk", "--csv", "--fill", example("north-shoal-whiting/fish.csv"),
                    example("north-shoal-whiting/market-lengths.csv")});
    CHECK(alk.status == 0);
    CHECK(alk.out.rfind("age,numbers,proportion,se\n1,", 0) == 0);
    auto survey = run({"survey", "--csv", "--strata", example("surveys/strata.csv"),
                       example("surveys/tows.csv")});
    CHECK(survey.status == 0);
    CHECK(survey.out.rfind("stratum,area,tows,mean,variance\nbanks,1450,", 0) == 0);
    CHECK(survey.out.find("\nall,,") != std::string::npos);
}

TEST_CASE("status and forecast write JSON for an advice pipeline", "[examples]") {
    auto status = run({"status", "--json", "--stock", whiting, "--index",
                       example("north-shoal-whiting/survey.csv") + "@0.6",
                       example("north-shoal-whiting/catch.csv")});
    CHECK(status.status == 0);
    CHECK_THAT(status.out, ContainsSubstring("\"year\": 2024"));
    CHECK_THAT(status.out, ContainsSubstring("\"bpa_tonnes\": "));
    CHECK_THAT(status.out, ContainsSubstring("\"status\": \"overfished and overfishing\""));
    CHECK_THAT(status.out, ContainsSubstring("\"advice_f\": 0."));
    auto forecast = run({"forecast", "--json", "--stock", whiting, "--index",
                         example("north-shoal-whiting/survey.csv") + "@0.6",
                         example("north-shoal-whiting/catch.csv")});
    CHECK(forecast.status == 0);
    CHECK_THAT(forecast.out, ContainsSubstring("\"options\": ["));
    CHECK_THAT(forecast.out, ContainsSubstring("\"basis\": \"Fmsy\""));
    CHECK_THAT(forecast.out, ContainsSubstring("\"assessment_year\": 2024"));
}

TEST_CASE("the index commands write JSON", "[examples]") {
    auto cpue =
        run({"cpue", "--json", "--factors", "vessel,month", example("fisheries/logbook.csv")});
    CHECK(cpue.status == 0);
    CHECK_THAT(cpue.out, ContainsSubstring("\"standardised\": ["));
    CHECK_THAT(cpue.out, ContainsSubstring("\"level\": \"Kittiwake\""));
    auto survey = run({"survey", "--json", "--strata", example("surveys/strata.csv"),
                       example("surveys/tows.csv")});
    CHECK(survey.status == 0);
    CHECK_THAT(survey.out, ContainsSubstring("\"total\": "));
    CHECK_THAT(survey.out, ContainsSubstring("\"name\": \"banks\""));
}

TEST_CASE("every JSON document names the version that wrote it", "[examples]") {
    auto version = run({"--version"}).out;
    REQUIRE(version.rfind("otolithworks ", 0) == 0);
    std::string generator = "\"generator\": \"" + version.substr(0, version.size() - 1) + "\"";
    std::vector<std::vector<std::string>> commands{
        {"growth", "--json", example("north-shoal-whiting/fish.csv")},
        {"ypr", "--json", whiting},
        {"msy", "--json", whiting},
        {"vpa", "--json", "--stock", whiting, "--index", example("north-shoal-whiting/survey.csv"),
         example("north-shoal-whiting/catch.csv")},
        {"production", "--json", example("fisheries/production.csv")},
        {"cpue", "--json", example("fisheries/logbook.csv")},
        {"survey", "--json", "--strata", example("surveys/strata.csv"),
         example("surveys/tows.csv")},
    };
    for (const auto& words : commands) {
        INFO(words.front());
        auto r = run(words);
        CHECK(r.status == 0);
        CHECK(r.out.find(generator) != std::string::npos);
        CHECK(r.out.back() == '\n');
    }
}
