#include "otolithworks/vpa.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeMatrix;

namespace {

/// A population run forward for 8 years at ages 1 to 6+, with F at age following the same
/// rules the analysis assumes, and the exact catches it would give.
struct Truth {
    AgeMatrix n{2015, 1, 8, 6, true};
    AgeMatrix f{2015, 1, 8, 6, true};
    AgeMatrix c{2015, 1, 8, 6, true};
    AgeMatrix m{2015, 1, 8, 6, true, 0.2};
};

Truth simulate() {
    Truth t;
    const double sel[] = {0.1, 0.4, 0.8, 1.0, 1.0, 1.0};
    const double effort[] = {0.5, 0.6, 0.7, 0.65, 0.55, 0.5, 0.45, 0.4};
    const double recruits[] = {1000, 1500, 800, 1200, 2000, 900, 1100, 1300};
    for (int y = 2015; y <= 2022; ++y) {
        int i = y - 2015;
        for (int a = 1; a <= 6; ++a) {
            t.f.at(y, a) = effort[i] * sel[a - 1];
        }
        // The oldest true age's F is the mean of the three below it; the plus group's equals it.
        t.f.at(y, 5) = (t.f.at(y, 2) + t.f.at(y, 3) + t.f.at(y, 4)) / 3;
        t.f.at(y, 6) = t.f.at(y, 5);
        t.n.at(y, 1) = recruits[i];
    }
    for (int a = 2; a <= 6; ++a) {
        t.n.at(2015, a) = 600.0 / a;
    }
    for (int y = 2015; y <= 2022; ++y) {
        for (int a = 1; a <= 6; ++a) {
            t.c.at(y, a) = ow::baranov::catch_from(t.n.at(y, a), t.f.at(y, a), 0.2);
        }
        if (y == 2022) {
            break;
        }
        for (int a = 2; a <= 5; ++a) {
            t.n.at(y + 1, a) = ow::baranov::survivors(t.n.at(y, a - 1), t.f.at(y, a - 1), 0.2);
        }
        t.n.at(y + 1, 6) = ow::baranov::survivors(t.n.at(y, 5), t.f.at(y, 5), 0.2) +
                           ow::baranov::survivors(t.n.at(y, 6), t.f.at(y, 6), 0.2);
    }
    return t;
}

}  // namespace

TEST_CASE("the analysis recovers a simulated population", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = t.f.year(2022);
    auto v = ow::vpa(t.c, t.m, o);
    for (int y = 2015; y <= 2022; ++y) {
        for (int a = 1; a <= 5; ++a) {
            INFO("year " << y << " age " << a);
            CHECK(v.n.at(y, a) == Approx(t.n.at(y, a)).epsilon(1e-8));
            CHECK(v.f.at(y, a) == Approx(t.f.at(y, a)).epsilon(1e-8));
        }
    }
    CHECK(v.recruits()[3] == Approx(1200).epsilon(1e-8));
    auto fbar = v.fbar(2, 4);
    CHECK(fbar[0] == Approx(0.5 * (0.4 + 0.8 + 1.0) / 3).epsilon(1e-8));
}

TEST_CASE("the plus group takes the oldest age's F", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = t.f.year(2022);
    auto v = ow::vpa(t.c, t.m, o);
    for (int y = 2015; y <= 2021; ++y) {
        CHECK(v.f.at(y, 6) == Approx(v.f.at(y, 5)));
        CHECK(v.n.at(y, 6) == Approx(t.n.at(y, 6)).epsilon(1e-8));
    }
}

TEST_CASE("a wrong terminal F fades back through the cohorts", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = t.f.year(2022);
    for (double& f : o.terminal_f) {
        f *= 2;
    }
    auto v = ow::vpa(t.c, t.m, o);
    double late = std::fabs(v.n.at(2022, 3) - t.n.at(2022, 3)) / t.n.at(2022, 3);
    double early = std::fabs(v.n.at(2017, 1) - t.n.at(2017, 1)) / t.n.at(2017, 1);
    CHECK(late > 0.2);
    CHECK(early < late / 4);
}

TEST_CASE("Pope's approximation stays close", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = t.f.year(2022);
    o.pope = true;
    auto v = ow::vpa(t.c, t.m, o);
    CHECK(v.n.at(2015, 1) == Approx(t.n.at(2015, 1)).epsilon(0.03));
    CHECK(v.f.at(2016, 3) == Approx(t.f.at(2016, 3)).epsilon(0.05));
}

TEST_CASE("spawning stock and biomass from the numbers", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = t.f.year(2022);
    auto v = ow::vpa(t.c, t.m, o);
    auto w = ow::constant_like(t.c, 0.5);
    auto mat = ow::constant_like(t.c, 1);
    auto ssb = v.ssb(w, mat, t.m);
    auto total = v.biomass(w);
    CHECK(ssb[0] == Approx(total[0]));
    auto later = v.ssb(w, mat, t.m, 0.5, 0.5);
    CHECK(later[0] < ssb[0]);
    AgeMatrix wrong(2015, 1, 3, 6, true);
    CHECK_THROWS_AS(v.ssb(wrong, mat, t.m), ow::InputError);
}

TEST_CASE("the analysis refuses what it cannot run", "[vpa]") {
    auto t = simulate();
    ow::VpaOptions o;
    o.terminal_f = {0.1, 0.2};
    CHECK_THROWS_AS(ow::vpa(t.c, t.m, o), ow::InputError);
    o.terminal_f = t.f.year(2022);
    o.terminal_f[2] = 0;
    CHECK_THROWS_AS(ow::vpa(t.c, t.m, o), ow::InputError);
    o.terminal_f = t.f.year(2022);
    o.oldest_from = 5;
    CHECK_THROWS_AS(ow::vpa(t.c, t.m, o), ow::InputError);
    AgeMatrix short_m(2015, 1, 7, 6, true, 0.2);
    o.oldest_from = 3;
    CHECK_THROWS_AS(ow::vpa(t.c, short_m, o), ow::InputError);
    auto v = ow::vpa(t.c, t.m, o);
    CHECK_THROWS_AS(v.fbar(4, 9), ow::InputError);
}
