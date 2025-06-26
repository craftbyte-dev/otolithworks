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

namespace {

/// A stock of ages 1 to 6+ fished for ten years, written as the files the vpa command reads.
struct Assessment {
    std::string stock;
    std::string catches;
    std::string survey;
};

Assessment assessment(const std::string& tag) {
    const int years = 10;
    const double sel[] = {0.1, 0.4, 0.8, 1.0, 1.0, 1.0};
    double n[years][6];
    double f[years][6];
    for (int y = 0; y < years; ++y) {
        double effort = 0.4 + 0.05 * ((y * 7) % 5);
        for (int a = 0; a < 6; ++a) {
            f[y][a] = effort * sel[a];
        }
        f[y][4] = (f[y][1] + f[y][2] + f[y][3]) / 3;
        f[y][5] = f[y][4];
        n[y][0] = 1000 + 300 * ((y * 3) % 4);
    }
    for (int a = 1; a < 6; ++a) {
        n[0][a] = 700.0 / (a + 1);
    }
    std::string c = "year,1,2,3,4,5,6+\n";
    std::string s = "year,1,2,3,4\n";
    for (int y = 0; y < years; ++y) {
        c += std::to_string(2012 + y);
        s += std::to_string(2012 + y);
        for (int a = 0; a < 6; ++a) {
            double z = f[y][a] + 0.2;
            c += "," + std::to_string(f[y][a] / z * n[y][a] * (1 - std::exp(-z)));
            if (a < 4) {
                s += "," + std::to_string(0.004 * n[y][a] * std::exp(-0.5 * z));
            }
        }
        c += "\n";
        s += "\n";
        if (y + 1 < years) {
            for (int a = 1; a < 5; ++a) {
                n[y + 1][a] = n[y][a - 1] * std::exp(-(f[y][a - 1] + 0.2));
            }
            n[y + 1][5] =
                n[y][4] * std::exp(-(f[y][4] + 0.2)) + n[y][5] * std::exp(-(f[y][5] + 0.2));
        }
    }
    std::string stock =
        "[stock]\nname = Test Bank haddock\nfirst age = 1\nlast age = 6\nfbar from = 2\n"
        "fbar to = 4\n[growth]\nlinf = 60\nk = 0.25\n[length weight]\na = 0.01\nb = 3\n"
        "[maturity]\na50 = 2\na95 = 3\n[at age]\nmaturity = 0 0.5 1 1 1 1\n"
        "selectivity = 0.1 0.4 0.8 1 1 1\n[mortality]\nm = 0.2\n";
    return {scratch(tag + "-stock.ini", stock), scratch(tag + "-catch.csv", c),
            scratch(tag + "-survey.csv", s)};
}

void forget(const Assessment& a) {
    for (const auto& p : {a.stock, a.catches, a.survey}) {
        std::filesystem::remove(p);
    }
}

}  // namespace

TEST_CASE("vpa reconstructs a stock tuned to a survey", "[cli]") {
    auto files = assessment("vpa");
    auto r = run({"vpa", "--stock", files.stock, "--index", files.survey + "@0.5", "--matrices",
                  files.catches});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Virtual population analysis of Test Bank haddock"));
    CHECK_THAT(r.out, ContainsSubstring("tuned to 1 index in"));
    CHECK_THAT(r.out, ContainsSubstring("recruits age 1"));
    CHECK_THAT(r.out, ContainsSubstring("F2-4"));
    CHECK_THAT(r.out, ContainsSubstring("catchability by index and age"));
    CHECK_THAT(r.out, ContainsSubstring("-5.52"));
    CHECK_THAT(r.out, ContainsSubstring("fishing mortality at age"));
    auto retro = run(
        {"vpa", "--stock", files.stock, "--index", files.survey, "--retro", "3", files.catches});
    CHECK(retro.status == 0);
    CHECK_THAT(retro.out, ContainsSubstring("Mohn's rho"));
    CHECK_THAT(retro.out, ContainsSubstring("SSB 0.000"));
    CHECK_THAT(r.out, ContainsSubstring("numbers in thousands, biomass in tonnes"));
    CHECK_THAT(r.out, ContainsSubstring("SSB t"));
    auto json =
        run({"vpa", "--json", "--stock", files.stock, "--index", files.survey, files.catches});
    CHECK(json.status == 0);
    CHECK_THAT(json.out, ContainsSubstring("\"first_year\": 2012"));
    CHECK_THAT(json.out, ContainsSubstring("\"log_q\": {"));
    CHECK_THAT(json.out, ContainsSubstring("\"converged\": true"));
    forget(files);
}

TEST_CASE("vpa without an index runs from a terminal F", "[cli]") {
    auto files = assessment("vpa-terminal");
    auto r = run({"vpa", "--stock", files.stock, "--terminal-f", "0.5", "--pope", files.catches});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("by Pope's approximation"));
    auto neither = run({"vpa", "--stock", files.stock, files.catches});
    CHECK(neither.status == 2);
    auto no_stock = run({"vpa", files.catches});
    CHECK(no_stock.status == 2);
    auto retro =
        run({"vpa", "--stock", files.stock, "--terminal-f", "0.5", "--retro", "2", files.catches});
    CHECK(retro.status == 2);
    auto bad_timing =
        run({"vpa", "--stock", files.stock, "--index", files.survey + "@soon", files.catches});
    CHECK(bad_timing.status == 2);
    forget(files);
}

TEST_CASE("vpa refuses a stock whose ages differ from the catch", "[cli]") {
    auto files = assessment("vpa-ages");
    auto other = scratch("vpa-ages-other.ini", whiting_stock);
    auto r = run({"vpa", "--stock", other, "--terminal-f", "0.5", files.catches});
    CHECK(r.status == 1);
    CHECK_THAT(r.err, ContainsSubstring("do not match the catch's (1 to 6+)"));
    forget(files);
    std::filesystem::remove(other);
}

TEST_CASE("production fits a biomass model to catch and an index", "[cli]") {
    const double catches[] = {200, 400, 700, 1000, 1300, 1500, 1500, 1400, 1200,
                              900, 700, 600, 600,  650,  700,  750,  800,  800};
    double b = 12000;
    std::string s = "year,catch,cpue\n";
    for (int i = 0; i < 18; ++i) {
        std::string idx = i == 4 ? "" : std::to_string(0.0004 * b);
        s += std::to_string(2000 + i) + "," + std::to_string(catches[i]) + "," + idx + "\n";
        b += 0.45 * b * (1 - b / 12000) - catches[i];
    }
    auto r = run({"production", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Schaefer production model fitted to 17 years"));
    CHECK_THAT(r.out, ContainsSubstring("MSY"));
    CHECK_THAT(r.out, ContainsSubstring("B1 / K (fixed)"));
    CHECK_THAT(r.out, ContainsSubstring("replacement yield"));
    auto pt = run({"production", "--model", "pt", "--shape", "0.5", "--depletion", "free", "-"}, s);
    CHECK(pt.status == 0);
    CHECK_THAT(pt.out, ContainsSubstring("shape"));
    auto wrong = run({"production", "--shape", "0.5", "-"}, s);
    CHECK(wrong.status == 2);
    auto bad = run({"production", "--depletion", "most", "-"}, s);
    CHECK(bad.status == 2);
}

TEST_CASE("cpue standardises a logbook", "[cli]") {
    const double abundance[] = {1.0, 0.85, 0.7, 0.6, 0.5};
    const char* vessels[] = {"Morning Star", "Kittiwake", "Northern Light"};
    std::string s = "year,vessel,month,catch,effort\n";
    int k = 0;
    for (int y = 0; y < 5; ++y) {
        for (int v = 0; v < 3; ++v) {
            int trips = v == 0 ? 6 - y : 1 + y * v;
            for (int t = 0; t < trips; ++t) {
                double rate = 10 * abundance[y] * (v + 1) * (1 + 0.1 * (((k++ * 7) % 5) - 2));
                bool empty = k % 9 == 0;
                s += std::to_string(2018 + y) + "," + vessels[v] + "," +
                     (t % 2 == 0 ? "spring" : "autumn") + "," +
                     (empty ? "0" : std::to_string(rate * 8)) + ",8\n";
            }
        }
    }
    auto r = run({"cpue", "--factors", "vessel,month", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("by year and vessel,month"));
    CHECK_THAT(r.out, ContainsSubstring("records caught nothing and are left out"));
    CHECK_THAT(r.out, ContainsSubstring("Kittiwake"));
    CHECK_THAT(r.out, ContainsSubstring("multiplier"));
    auto d = run({"cpue", "--factors", "vessel", "--delta", "-"}, s);
    CHECK(d.status == 0);
    CHECK_THAT(d.out, ContainsSubstring("presence"));
    auto raw = run({"cpue", "-"}, s);
    CHECK(raw.status == 0);
    CHECK_THAT(raw.out, !ContainsSubstring("effects on log catch rate"));
    auto missing = run({"cpue", "--factors", "gear", "-"}, s);
    CHECK(missing.status == 1);
}

TEST_CASE("survey gives the stratified mean and an allocation", "[cli]") {
    auto strata = scratch("survey-strata.csv", "stratum,area\nshallow,300\ndeep,100\n");
    auto tows = scratch("survey-tows.csv",
                        "tow,stratum,catch,swept\n1,shallow,10,0.05\n2,shallow,14,0.05\n"
                        "3,shallow,12,0.05\n4,deep,40,0.05\n5,deep,60,0.05\n6,deep,50,0.05\n"
                        "7,deep,70,0.05\n");
    auto r = run({"survey", "--strata", strata, "--allocate", "30", "--q", "0.5", tows});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("from 7 tows in 2 strata"));
    CHECK_THAT(r.out, ContainsSubstring("stratified mean 455.000"));
    CHECK_THAT(r.out, ContainsSubstring("swept area total 364000 at catchability 0.5"));
    CHECK_THAT(r.out, ContainsSubstring("Neyman"));
    auto none = run({"survey", tows});
    CHECK(none.status == 2);
    auto half = run({"survey", "--strata", strata, "--allocate", "7.5", tows});
    CHECK(half.status == 2);
    std::filesystem::remove(strata);
    std::filesystem::remove(tows);
}

TEST_CASE("mark gives Petersen and census estimates", "[cli]") {
    auto r = run({"mark", "--marked", "200", "--caught", "150", "--recaptured", "30"});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Chapman"));
    CHECK_THAT(r.out, ContainsSubstring("978"));
    CHECK_THAT(r.out, ContainsSubstring("Poisson"));
    auto few = run({"mark", "--marked", "200", "--caught", "150", "--recaptured", "4"});
    CHECK_THAT(few.out, ContainsSubstring("likely biased high"));
    std::string census =
        "sample,caught,recaptured,newly_marked\n1,100,0,100\n2,100,10,90\n"
        "3,100,19,81\n4,100,27.1,72.9\n";
    auto c = run({"mark", "-"}, census);
    CHECK(c.status == 0);
    CHECK_THAT(c.out, ContainsSubstring("Schumacher-Eschmeyer"));
    auto plan = run({"mark", "--plan", "5000", "--accuracy", "0.1"});
    CHECK(plan.status == 0);
    CHECK_THAT(plan.out, ContainsSubstring("about 5000 fish to within 10%"));
    CHECK_THAT(plan.out, ContainsSubstring("recaptures expected"));
    CHECK(run({"mark", "--plan", "5000", "--marked", "10"}).status == 2);
    CHECK(run({"mark"}).status == 2);
    CHECK(run({"mark", "--marked", "10", "-"}, census).status == 2);
}

TEST_CASE("depletion by catch and effort or by passes", "[cli]") {
    auto r = run({"depletion", "-"},
                 "period,catch,effort\n1,210,10\n2,160,10\n3,150,10\n"
                 "4,100,10\n5,92,10\n6,60,10\n");
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Leslie"));
    CHECK_THAT(r.out, ContainsSubstring("DeLury"));
    auto p = run({"depletion", "--removal", "-"}, "pass,catch\n1,200\n2,120\n3,72\n");
    CHECK(p.status == 0);
    CHECK_THAT(p.out, ContainsSubstring("Zippin     500"));
    CHECK_THAT(p.out, ContainsSubstring("chance of capture on a pass 0.400"));
    auto low = run({"depletion", "--removal", "-"}, "pass,catch\n1,30\n2,27\n3,25\n");
    CHECK_THAT(low.out, ContainsSubstring("unreliable"));
    auto flat = run({"depletion", "--removal", "-"}, "pass,catch\n1,30\n2,30\n3,30\n");
    CHECK(flat.status == 1);
}
