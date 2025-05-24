#include "otolithworks/cli.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "otolithworks/growth.hpp"

using Catch::Matchers::ContainsSubstring;

namespace {

struct Result {
    int status;
    std::string out;
    std::string err;
};

Result run(std::vector<std::string> words, const std::string& input = "") {
    std::istringstream in(input);
    std::ostringstream out;
    std::ostringstream err;
    int status = ow::cli::run(words, in, out, err);
    return {status, out.str(), err.str()};
}

std::string weighed() {
    std::string s = "fish,length_cm,weight_g\n";
    for (int i = 0; i < 30; ++i) {
        double l = 20 + i;
        double w = 0.007 * std::pow(l, 3.05) * (i % 2 == 0 ? 1.03 : 0.97);
        if (i == 11) {
            w *= 2.5;
        }
        s += "F" + std::to_string(i) + "," + std::to_string(l) + "," + std::to_string(w) + "\n";
    }
    s += "F99,33,\n";
    return s;
}

std::string aged() {
    ow::Growth g{ow::GrowthModel::von_bertalanffy, 58, 0.25, -0.5};
    std::string s = "age,length\n";
    for (int a = 1; a <= 9; ++a) {
        for (double e : {-1.5, 0.0, 1.5}) {
            s += std::to_string(a) + "," + std::to_string(g.length(a + 0.5) + e) + "\n";
        }
    }
    return s;
}

}  // namespace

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

TEST_CASE("lw fits the relationship and finds the odd fish", "[cli]") {
    auto r = run({"lw", "-"}, weighed());
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("from 30 fish"));
    CHECK_THAT(r.out, ContainsSubstring("W = 0.00"));
    CHECK_THAT(r.out, ContainsSubstring("bias correction"));
    CHECK_THAT(r.out, ContainsSubstring("line 13: length 31"));
}

TEST_CASE("lw takes named columns and refuses bad ones", "[cli]") {
    std::string s = "tl,wt_kg\n20,0.08\n25,0.16\n30,0.27\n35,0.43\n";
    auto r = run({"lw", "--weight", "wt_kg", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("from 4 fish"));
    auto missing = run({"lw", "--weight", "mass", "-"}, s);
    CHECK(missing.status == 1);
    CHECK_THAT(missing.err, ContainsSubstring("no column called mass"));
    auto bad_level = run({"lw", "--level", "95", "-"}, s);
    CHECK(bad_level.status == 2);
    auto no_file = run({"lw"});
    CHECK(no_file.status == 2);
    CHECK_THAT(no_file.err, ContainsSubstring("expected a file"));
}

TEST_CASE("growth fits a curve and tabulates mean length at age", "[cli]") {
    auto r = run({"growth", "-"}, aged());
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("von Bertalanffy growth from 27 fish"));
    CHECK_THAT(r.out, ContainsSubstring("Linf"));
    CHECK_THAT(r.out, ContainsSubstring("phi'"));
    CHECK_THAT(r.out, ContainsSubstring("mean length at age"));
    auto boot = run({"growth", "--bootstrap", "50", "--seed", "9", "-"}, aged());
    CHECK(boot.status == 0);
    CHECK_THAT(boot.out, ContainsSubstring("bootstrap of 50 resamples"));
    CHECK(run({"growth", "--bootstrap", "2.5", "-"}, aged()).status == 2);
}

TEST_CASE("growth compares the three curves", "[cli]") {
    auto r = run({"growth", "--model", "all", "-"}, aged());
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Gompertz"));
    CHECK_THAT(r.out, ContainsSubstring("delta AIC"));
    auto g = run({"growth", "--model", "gompertz", "-"}, aged());
    CHECK_THAT(g.out, ContainsSubstring("ti"));
}

TEST_CASE("growth reports data that cannot support a curve", "[cli]") {
    auto r = run({"growth", "-"}, "age,length\n1,10\n1,11\n2,20\n2,21\n");
    CHECK(r.status == 1);
    CHECK_THAT(r.err, ContainsSubstring("three ages"));
    auto bad = run({"growth", "--model", "richards", "-"}, aged());
    CHECK(bad.status == 1);
    auto file = run({"growth", "no-such-ages.csv"});
    CHECK(file.status == 1);
    CHECK_THAT(file.err, ContainsSubstring("cannot open"));
    auto option = run({"growth", "--colour", "red", "-"}, aged());
    CHECK(option.status == 2);
    CHECK_THAT(option.err, ContainsSubstring("unknown option --colour"));
}

namespace {

const char* aged_sheet =
    "length,age\n"
    "20.1,1\n21.5,1\n22.0,1\n23.9,2\n22.4,2\n23.0,1\n24.0,2\n25.1,3\n24.8,3\n25.9,3\n";

}  // namespace

TEST_CASE("alk ages a length sample", "[cli]") {
    auto dir = std::filesystem::temp_directory_path() / "otolithworks-cli-alk";
    std::filesystem::create_directories(dir);
    {
        std::ofstream(dir / "aged.csv") << aged_sheet;
        std::ofstream(dir / "lengths.csv") << "length,number\n20.5,100\n22.5,40\n24.5,80\n18,10\n";
    }
    auto aged = (dir / "aged.csv").string();
    auto lengths = (dir / "lengths.csv").string();
    auto r = run({"alk", "--width", "2", "--start", "20", "--key", aged, lengths});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("from 10 aged fish in 3 length classes of 2"));
    CHECK_THAT(r.out, ContainsSubstring("0.75"));
    CHECK_THAT(r.out, ContainsSubstring("120.0"));
    CHECK_THAT(r.out, ContainsSubstring("10 fish are in length classes with no aged fish: 18"));
    auto filled = run({"alk", "--width", "2", "--start", "20", "--fill", aged, lengths});
    CHECK_THAT(filled.out, ContainsSubstring("130.0"));
    CHECK_THAT(filled.out, !ContainsSubstring("no aged fish"));
    auto one = run({"alk", aged});
    CHECK(one.status == 2);
    auto bad_width = run({"alk", "--width", "0", aged, lengths});
    CHECK(bad_width.status == 2);
    std::filesystem::remove_all(dir);
}

TEST_CASE("lengths summarises a sample", "[cli]") {
    std::string s = "length,count\n";
    int counts[] = {1, 4, 9, 12, 8, 3, 2, 3, 6, 10, 11, 7, 2};
    for (int i = 0; i < 13; ++i) {
        s += std::to_string(10 + i) + "," + std::to_string(counts[i]) + "\n";
    }
    auto r = run({"lengths", "--mls", "18", "--smooth", "1", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Length frequency of 78 fish"));
    CHECK_THAT(r.out, ContainsSubstring("modes at 13 20"));
    CHECK_THAT(r.out, ContainsSubstring("at or above 18"));
    CHECK_THAT(r.out, ContainsSubstring("100.0"));
    auto even = run({"lengths", "--smooth", "2", "-"}, s);
    CHECK(even.status == 2);
    auto negative = run({"lengths", "-"}, "length,count\n10,-2\n");
    CHECK(negative.status == 1);
    auto named = run({"lengths", "--number", "fish", "-"}, s);
    CHECK(named.status == 1);
}

TEST_CASE("mortality lists the estimators the life history allows", "[cli]") {
    auto r = run({"mortality", "--max-age", "20", "--linf", "62.5", "--k", "0.21"});
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Then tmax"));
    CHECK_THAT(r.out, ContainsSubstring("0.315"));
    CHECK_THAT(r.out, ContainsSubstring("Alverson and Carney"));
    CHECK_THAT(r.out, ContainsSubstring("median of 6 estimates"));
    auto none = run({"mortality"});
    CHECK(none.status == 2);
    auto extra = run({"mortality", "--k", "0.3", "file.csv"});
    CHECK(extra.status == 2);
}

TEST_CASE("catchcurve estimates Z three ways", "[cli]") {
    std::string s = "age,catch\n";
    for (int a = 1; a <= 10; ++a) {
        double c = a < 3 ? 200.0 * a : 1000 * std::exp(-0.6 * (a - 3));
        s += std::to_string(a) + "," + std::to_string(c) + "\n";
    }
    auto r = run({"catchcurve", "--m", "0.2", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("over ages 3 to 10"));
    CHECK_THAT(r.out, ContainsSubstring("regression           0.600  0.000"));
    CHECK_THAT(r.out, ContainsSubstring("Chapman-Robson"));
    CHECK_THAT(r.out, ContainsSubstring("F is Z less M"));
    auto later = run({"catchcurve", "--first", "4", "--last", "8", "-"}, s);
    CHECK_THAT(later.out, ContainsSubstring("over ages 4 to 8"));
    auto half = run({"catchcurve", "--first", "3.5", "-"}, s);
    CHECK(half.status == 2);
    auto short_limb = run({"catchcurve", "--first", "9", "-"}, s);
    CHECK(short_limb.status == 1);
}

TEST_CASE("precision compares readers", "[cli]") {
    std::string s =
        "otolith,reader_1,reader_2\n"
        "1,3,4\n2,3,4\n3,3,4\n4,3,4\n5,3,4\n6,3,4\n7,4,3\n8,4,3\n9,5,7\n10,5,7\n11,5,7\n"
        "12,6,6\n13,2,\n";
    auto r = run({"precision", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("over 12 otoliths read by 2 readers"));
    CHECK_THAT(r.out, ContainsSubstring("exact agreement   8.3%"));
    CHECK_THAT(r.out, ContainsSubstring("chi-square 5.00 on 2 df, p = 0.0821"));
    CHECK_THAT(r.out, ContainsSubstring("age bias of reader_2 against reader_1"));
    auto named = run({"precision", "--readers", "reader_2,reader_1", "-"}, s);
    CHECK_THAT(named.out, ContainsSubstring("age bias of reader_1 against reader_2"));
    auto one = run({"precision", "-"}, "otolith,reader_1\n1,3\n");
    CHECK(one.status == 1);
    auto missing = run({"precision", "--readers", "a,b", "-"}, s);
    CHECK(missing.status == 1);
}

TEST_CASE("backcalc tabulates lengths at each annulus", "[cli]") {
    auto radius = [](double l) { return std::to_string(0.05 * (l - 2)); };
    std::string s = "fish,length,radius,annulus_1,annulus_2,annulus_3\n";
    s += "a,22," + radius(22) + "," + radius(12) + ",,\n";
    s += "b,30," + radius(30) + "," + radius(13) + "," + radius(22) + ",\n";
    s += "c,36," + radius(36) + "," + radius(12) + "," + radius(21) + "," + radius(29) + "\n";
    s += "d,34," + radius(34) + "," + radius(11) + "," + radius(20) + "," + radius(28) + "\n";
    auto r = run({"backcalc", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("Fraser-Lee back-calculation of 4 fish"));
    CHECK_THAT(r.out, ContainsSubstring("length = 2.000 + 20.000 radius"));
    CHECK_THAT(r.out, ContainsSubstring("3     2  11.5  20.5  28.5"));
    std::string short_names =
        "length,radius,r1,r2\n22,1.0,0.5,\n30,1.4,0.55,1.0\n36,1.7,0.5,0.95\n";
    auto rn = run({"backcalc", "--method", "dahl-lea", "-"}, short_names);
    CHECK(rn.status == 0);
    CHECK_THAT(rn.out, ContainsSubstring("L2"));
    auto bad = run({"backcalc", "--method", "guess", "-"}, s);
    CHECK(bad.status == 1);
}

namespace {

/// Writes a file into the temporary directory under a name unique to the test that asks.
std::string scratch(const std::string& name, const std::string& content) {
    auto path = std::filesystem::temp_directory_path() / ("otolithworks-cli-" + name);
    std::ofstream(path, std::ios::binary) << content;
    return path.string();
}

const char* whiting_stock =
    "[stock]\nname = North Shoal whiting\nfirst age = 1\nlast age = 10\nfbar from = 2\n"
    "fbar to = 5\n"
    "[growth]\nlinf = 45\nk = 0.3\nt0 = -0.3\n"
    "[length weight]\na = 0.006\nb = 3.1\n"
    "[maturity]\nl50 = 22\nl95 = 27\n"
    "[selectivity]\nl50 = 25\nl95 = 30\n"
    "[mortality]\nm = 0.2\n";

}  // namespace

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
    auto typo = scratch("ypr-typo.ini", std::string(whiting_stock) + "[growth curve]\nlinfx = 3\n");
    auto w = run({"ypr", typo});
    CHECK_THAT(w.out, ContainsSubstring("warning: the stock file's line"));
    auto bad = run({"ypr", "--step", "0", path});
    CHECK(bad.status == 2);
    std::filesystem::remove(path);
    std::filesystem::remove(typo);
}

TEST_CASE("maturity fits an ogive to fish or to groups", "[cli]") {
    std::string fish = "length,mature\n";
    const char* flags[] = {"I", "I",      "i",   "0", "M", "no", "1",
                           "I", "mature", "yes", "0", "M", "m",  "1"};
    double lengths[] = {20, 22, 22, 24, 24, 26, 26, 26, 28, 28, 30, 30, 32, 34};
    for (int i = 0; i < 14; ++i) {
        fish += std::to_string(lengths[i]) + "," + flags[i] + "\n";
    }
    auto r = run({"maturity", "-"}, fish);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("from 14 fish at 8 lengths"));
    CHECK_THAT(r.out, ContainsSubstring("L50"));
    auto grouped =
        run({"maturity", "--age", "-"}, "age,mature,fish\n1,1,10\n2,3,10\n3,7,10\n4,9,10\n");
    CHECK(grouped.status == 0);
    CHECK_THAT(grouped.out, ContainsSubstring("A50 2.50"));
    CHECK_THAT(grouped.out, ContainsSubstring("from 40 fish at 4 ages"));
    auto unknown = run({"maturity", "-"}, "length,mature\n20,spent?\n");
    CHECK(unknown.status == 1);
    CHECK_THAT(unknown.err, ContainsSubstring("line 2"));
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

TEST_CASE("lbi reads indicators and Z from a length sample", "[cli]") {
    ow::Growth g{ow::GrowthModel::von_bertalanffy, 60, 0.3, 0};
    std::string s = "length,number\n";
    double start = g.age(20);
    for (int l = 14; l < 59; ++l) {
        double n;
        if (l < 20) {
            n = 300.0 * (l - 13);
        } else {
            double a = g.age(l) - start;
            double b = g.age(l + 1) - start;
            n = 1e4 * (std::exp(-0.9 * a) - std::exp(-0.9 * b));
        }
        s += std::to_string(l) + "," + std::to_string(n) + "\n";
    }
    auto r = run(
        {"lbi", "--linf", "60", "--k", "0.3", "--m", "0.3", "--lmat", "30", "--lc", "20", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("M/K 1.00"));
    CHECK_THAT(r.out, ContainsSubstring("Lopt        45.0"));
    CHECK_THAT(r.out, ContainsSubstring("Pmega %"));
    CHECK_THAT(r.out, ContainsSubstring("length-converted curve      Z 0.9"));
    auto peak = run({"lbi", "--linf", "60", "--k", "0.3", "--m", "0.3", "--lmat", "30", "-"}, s);
    CHECK(peak.status == 0);
    CHECK_THAT(peak.out, ContainsSubstring("from lengths above"));
    auto missing = run({"lbi", "--linf", "60", "-"}, s);
    CHECK(missing.status == 2);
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
