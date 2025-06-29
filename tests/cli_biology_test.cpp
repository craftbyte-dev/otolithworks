#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "cli_support.hpp"
#include "otolithworks/growth.hpp"

using Catch::Matchers::ContainsSubstring;
using cli_test::run;
using cli_test::scratch;

namespace {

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
    auto json = run({"growth", "--json", "-"}, aged());
    CHECK(json.status == 0);
    CHECK_THAT(json.out, ContainsSubstring("\"generator\": \"otolithworks 0."));
    CHECK_THAT(json.out, ContainsSubstring("\"model\": \"von Bertalanffy\""));
    CHECK_THAT(json.out, ContainsSubstring("\"mean_length_at_age\": ["));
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
        run({"maturity", "--age", "-"}, "age,mature,total\n1,1,10\n2,3,10\n3,7,10\n4,9,10\n");
    CHECK(grouped.status == 0);
    CHECK_THAT(grouped.out, ContainsSubstring("A50 2.50"));
    CHECK_THAT(grouped.out, ContainsSubstring("from 40 fish at 4 ages"));
    auto unknown = run({"maturity", "-"}, "length,mature\n20,spent?\n");
    CHECK(unknown.status == 1);
    CHECK_THAT(unknown.err, ContainsSubstring("line 2"));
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

TEST_CASE("growth compares two groups", "[cli]") {
    ow::Growth female{ow::GrowthModel::von_bertalanffy, 68, 0.25, -0.5};
    ow::Growth male{ow::GrowthModel::von_bertalanffy, 58, 0.25, -0.5};
    std::string s = "age,length,sex\n";
    const double wobble[] = {-1.0, 0.4, 0.0, -0.6, 1.2};
    for (int a = 1; a <= 10; ++a) {
        for (int i = 0; i < 5; ++i) {
            s += std::to_string(a) + "," + std::to_string(female.length(a) + 1.5 * wobble[i]) +
                 ",F\n";
            s += std::to_string(a) + "," +
                 std::to_string(male.length(a) + 1.5 * wobble[(i + 2) % 5]) + ",M\n";
        }
    }
    auto r = run({"growth", "--by", "sex", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("growth of F and M compared"));
    CHECK_THAT(r.out, ContainsSubstring("Linf equal"));
    CHECK_THAT(r.out, ContainsSubstring("all parameters equal"));
    CHECK(run({"growth", "--by", "area", "-"}, s).status == 1);
    CHECK(run({"growth", "--by", "age", "-"}, s).status == 1);
}

TEST_CASE("lw compares the groups in a column", "[cli]") {
    std::string s = "length,weight,season\n";
    const double wobble[] = {1.04, 0.97, 1.0, 0.95, 1.05};
    for (int i = 0; i < 30; ++i) {
        double l = 20 + i;
        s += std::to_string(l) + "," + std::to_string(0.008 * std::pow(l, 3.05) * wobble[i % 5]) +
             ",spring\n";
        s += std::to_string(l) + "," +
             std::to_string(0.0092 * std::pow(l, 3.05) * wobble[(i + 2) % 5]) + ",autumn\n";
    }
    auto r = run({"lw", "--by", "season", "-"}, s);
    CHECK(r.status == 0);
    CHECK_THAT(r.out, ContainsSubstring("of 2 groups by season"));
    CHECK_THAT(r.out, ContainsSubstring("with the common exponent 3.05"));
    CHECK_THAT(r.out, ContainsSubstring("the levels differ"));
    CHECK(run({"lw", "--by", "gear", "-"}, s).status == 1);
}

TEST_CASE("errors name the file and line they come from", "[cli]") {
    auto path = scratch("named-ages.csv", "age,length\n1,20\n2,thirty\n");
    auto r = run({"growth", path});
    CHECK(r.status == 1);
    CHECK_THAT(r.err, ContainsSubstring(
                          "otolithworks-cli-named-ages.csv, line 3: length is not a number"));
    auto stock = scratch("named-stock.ini", "[stock]\nlast age = 5\n[growth]\nlinf = 40\n");
    auto y = run({"ypr", stock});
    CHECK(y.status == 1);
    CHECK_THAT(y.err,
               ContainsSubstring("otolithworks-cli-named-stock.ini, line 3: [growth] needs k"));
    std::filesystem::remove(path);
    std::filesystem::remove(stock);
}
