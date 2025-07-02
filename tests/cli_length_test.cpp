#include <cmath>
#include <filesystem>
#include <fstream>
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

const char* aged_sheet =
    "length,age\n"
    "20.1,1\n21.5,1\n22.0,1\n23.9,2\n22.4,2\n23.0,1\n24.0,2\n25.1,3\n24.8,3\n25.9,3\n";

}  // namespace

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
    CHECK_THAT(r.out, ContainsSubstring("Powell-Wetherall            Linf 6"));
    auto peak = run({"lbi", "--linf", "60", "--k", "0.3", "--m", "0.3", "--lmat", "30", "-"}, s);
    CHECK(peak.status == 0);
    CHECK_THAT(peak.out, ContainsSubstring("from lengths above"));
    auto missing = run({"lbi", "--linf", "60", "-"}, s);
    CHECK(missing.status == 2);
}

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
    auto m = run({"precision", "--error-matrix", "-"}, s);
    CHECK_THAT(m.out, ContainsSubstring("ageing error of reader_2 with reader_1 as the reference"));
    CHECK_THAT(m.out, ContainsSubstring("true"));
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
