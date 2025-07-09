#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "cli_support.hpp"

using Catch::Matchers::ContainsSubstring;
using cli_test::run;
using cli_test::scratch;
using cli_test::whiting_stock;

TEST_CASE("ypr tabulates per recruit values and reference points", "[cli]") {
    auto path = scratch("ypr.ini", whiting_stock);
    auto r = run({"ypr", "--fmax", "1", "--step", "0.25", "--schedule", path});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Per recruit analysis of North Shoal whiting"));
    CHECK_THAT(r.out, ContainsSubstring("10+"));
    CHECK_THAT(r.out, ContainsSubstring("1.00"));
    CHECK_THAT(r.out, ContainsSubstring("Fmax"));
    CHECK_THAT(r.out, ContainsSubstring("F0.1"));
    CHECK_THAT(r.out, ContainsSubstring("F40%"));
    auto json = run({"ypr", "--json", "--fmax", "0.5", path});
    CHECK(json.status == 0);
    CHECK_THAT(json.out, ContainsSubstring("\"reference_points\": {"));
    CHECK_THAT(json.out, ContainsSubstring("\"F0.1\": 0."));
    auto typo = scratch("ypr-typo.ini", std::string(whiting_stock) + "[growth curve]\nlinfx = 3\n");
    auto w = run({"ypr", typo});
    CHECK_THAT(w.out, ContainsSubstring("warning: the stock file's line"));
    auto bad = run({"ypr", "--step", "0", path});
    CHECK(bad.status == 2);
    std::filesystem::remove(path);
    std::filesystem::remove(typo);
}

TEST_CASE("sr fits and compares the relations", "[cli]") {
    std::string s = "year,ssb,recruits\n";
    const double e[] = {0.3, -0.2, 0.1, -0.4, 0.2, -0.1, 0.4, -0.3, 0.0, 0.1};
    int i = 0;
    for (double x : {20.0, 35.0, 50.0, 70.0, 90.0, 120.0, 150.0, 180.0, 220.0, 260.0}) {
        double r = 8 * x / (1 + 0.006 * x) * std::exp(0.5 * e[i]);
        s += std::to_string(2010 + i) + "," + std::to_string(x) + "," + std::to_string(r) + "\n";
        ++i;
    }
    auto r = run({"sr", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("over 10 years"));
    CHECK_THAT(r.out, ContainsSubstring("Beverton-Holt"));
    CHECK_THAT(r.out, ContainsSubstring("hockey stick"));
    CHECK_THAT(r.out, ContainsSubstring("lowest AIC"));
    CHECK_THAT(r.out, ContainsSubstring("2019"));
    auto one = run({"sr", "--model", "ricker", "-"}, s);
    CHECK_THAT(one.out, !ContainsSubstring("lowest AIC"));
    auto hockey = run({"sr", "--model", "hockey", "-"}, s);
    CHECK_THAT(hockey.out, ContainsSubstring("candidate for Blim"));
}

TEST_CASE("msy needs a recruitment relation", "[cli]") {
    auto without = scratch("msy-none.ini", whiting_stock);
    auto none = run({"msy", without});
    CHECK(none.status == 1);
    CHECK_THAT(none.err, ContainsSubstring("no [recruitment] section"));
    auto with = scratch(
        "msy.ini", std::string(whiting_stock) + "[recruitment]\nsteepness = 0.75\nr0 = 50000\n");
    auto r = run({"msy", with});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Fmsy"));
    CHECK_THAT(r.out, ContainsSubstring("MSY t"));
    CHECK_THAT(r.out, ContainsSubstring("steepness     0.750"));
    CHECK_THAT(r.out, ContainsSubstring("equilibrium by F"));
    std::filesystem::remove(without);
    std::filesystem::remove(with);
}

TEST_CASE("project runs a harvest rule forward", "[cli]") {
    auto stock = scratch("project.ini", std::string(whiting_stock) +
                                            "[recruitment]\nsteepness = 0.75\nr0 = 50000\n"
                                            "sigma = 0.6\n");
    auto r = run({"project", "--stock", stock, "--from-f", "0.4", "--rule", "constant-f", "--f",
                  "0.2", "--years", "5", "--start-year", "2026"});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("under the constant F for 5 years"));
    CHECK_THAT(r.out, ContainsSubstring("2030"));
    auto many =
        run({"project", "--stock", stock, "--from-f", "0.8", "--rule", "ices", "--f", "0.3",
             "--btrigger", "40000", "--blim", "25000", "--replicates", "100", "--years", "8"});
    CHECK(many.status == 0);
    CHECK_THAT(many.out, ContainsSubstring("100 runs with recruitment sigma 0.6"));
    CHECK_THAT(many.out, ContainsSubstring("P(SSB<Blim)"));
    CHECK_THAT(many.out, ContainsSubstring("largest yearly risk"));
    auto numbers = scratch("project-numbers.csv",
                           "age,number\n1,40000\n2,30000\n3,20000\n4,12000\n5,8000\n6,5000\n"
                           "7,3000\n8,2000\n9,1000\n10+,1500\n");
    auto fixed = run({"project", "--stock", stock, "--numbers", numbers, "--rule", "constant-catch",
                      "--catch", "2000", "--max-change", "0.2"});
    CHECK(fixed.status == 0);
    CHECK_THAT(fixed.out, ContainsSubstring("2000"));
    CHECK(run({"project", "--stock", stock, "--rule", "ices", "--f", "0.3"}).status == 2);
    CHECK(run({"project", "--stock", stock, "--from-f", "0.3", "--rule", "ices", "--f", "0.3"})
              .status == 2);
    CHECK(
        run({"project", "--stock", stock, "--from-f", "0.3", "--rule", "constant-catch"}).status ==
        2);
    auto short_numbers = scratch("project-short.csv", "age,number\n1,40000\n");
    CHECK(run({"project", "--stock", stock, "--numbers", short_numbers, "--f", "0.2"}).status == 1);
    for (const auto& p : {stock, numbers, short_numbers}) {
        std::filesystem::remove(p);
    }
}

TEST_CASE("simulate writes data an assessment can read back", "[cli]") {
    auto stock = scratch("simulate.ini", std::string(whiting_stock) +
                                             "[recruitment]\nsteepness = 0.75\nr0 = 50000\n"
                                             "sigma = 0.4\n");
    auto dir = (std::filesystem::temp_directory_path() / "otolithworks-cli-simulated").string();
    auto r = run({"simulate", "--stock", stock, "--out", dir, "--f-start", "0.2", "--f-end", "0.6",
                  "--years", "12", "--first-year", "2010", "--seed", "4"});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("for 12 years from 2010 with seed 4"));
    CHECK(std::filesystem::exists(dir + "/catch.csv"));
    CHECK(std::filesystem::exists(dir + "/truth.csv"));
    auto vpa = run({"vpa", "--stock", stock, "--index", dir + "/survey.csv", dir + "/catch.csv"});
    CHECK(vpa.status == 0);
    CHECK_THAT(vpa.out, ContainsSubstring("2010 to 2021"));
    auto growth = run({"growth", dir + "/fish.csv"});
    CHECK(growth.status == 0);
    auto listed = run({"simulate", "--stock", stock, "--out", dir, "--f", "0.2,0.3,0.4"});
    CHECK(listed.status == 0);
    CHECK(run({"simulate", "--stock", stock, "--out", dir, "--f", "0.2,x"}).status == 2);
    CHECK(run({"simulate", "--stock", stock, "--out", dir, "--f", "0.2", "--years", "3"}).status ==
          2);
    CHECK(run({"simulate", "--stock", stock, "--f-start", "0.2"}).status == 2);
    std::filesystem::remove_all(dir);
    std::filesystem::remove(stock);
}

TEST_CASE("check looks over a stock file", "[cli]") {
    auto good = scratch("check-good.ini", std::string(whiting_stock) +
                                              "[recruitment]\nsteepness = 0.75\nr0 = 50000\n");
    auto r = run({"check", good});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("North Shoal whiting, ages 1 to 10+"));
    CHECK_THAT(r.out, ContainsSubstring("M/K 0.67"));
    CHECK_THAT(r.out, ContainsSubstring("steepness 0.750"));
    CHECK_THAT(r.out, ContainsSubstring("no problems found"));
    std::string odd = whiting_stock;
    odd.replace(odd.find("k = 0.3"), 7, "k = 0.05");
    odd.replace(odd.find("[selectivity]\nl50 = 25"), 22, "[selectivity]\nl50 = 15");
    auto bad = scratch("check-bad.ini", odd + "[mortality extra]\nmax_age = 3\n");
    auto w = run({"check", bad});
    CHECK(w.status == 3);
    CHECK_THAT(w.out, ContainsSubstring("before half of them mature"));
    CHECK_THAT(w.out, ContainsSubstring("lies outside the 0.5 to 3"));
    CHECK_THAT(w.out, ContainsSubstring("is not a setting otolithworks reads"));
    std::filesystem::remove(good);
    std::filesystem::remove(bad);
}
