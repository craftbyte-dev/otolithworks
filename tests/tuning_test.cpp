#include "otolithworks/tuning.hpp"

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"

using Catch::Approx;
using ow::AgeMatrix;

namespace {

struct Truth {
    AgeMatrix n{2012, 1, 10, 6, true};
    AgeMatrix f{2012, 1, 10, 6, true};
    AgeMatrix c{2012, 1, 10, 6, true};
    AgeMatrix m{2012, 1, 10, 6, true, 0.2};
};

Truth simulate() {
    Truth t;
    const double sel[] = {0.1, 0.4, 0.8, 1.0, 1.0, 1.0};
    for (int y = 2012; y <= 2021; ++y) {
        double effort = 0.4 + 0.05 * ((y * 7) % 5);
        for (int a = 1; a <= 6; ++a) {
            t.f.at(y, a) = effort * sel[a - 1];
        }
        t.f.at(y, 5) = (t.f.at(y, 2) + t.f.at(y, 3) + t.f.at(y, 4)) / 3;
        t.f.at(y, 6) = t.f.at(y, 5);
        t.n.at(y, 1) = 1000 + 300 * ((y * 3) % 4);
    }
    for (int a = 2; a <= 6; ++a) {
        t.n.at(2012, a) = 700.0 / a;
    }
    for (int y = 2012; y <= 2021; ++y) {
        for (int a = 1; a <= 6; ++a) {
            t.c.at(y, a) = ow::baranov::catch_from(t.n.at(y, a), t.f.at(y, a), 0.2);
        }
        if (y == 2021) {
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

/// A survey at ages 1 to 4 halfway through the year with catchability rising with age.
ow::AbundanceIndex survey(const Truth& t, double noise) {
    ow::AbundanceIndex s{"summer survey", AgeMatrix(2014, 1, 8, 4, false), 0.5};
    const double q[] = {0.002, 0.004, 0.005, 0.005};
    for (int y = 2014; y <= 2021; ++y) {
        for (int a = 1; a <= 4; ++a) {
            double z = t.f.at(y, a) + 0.2;
            double wobble = noise * (((y + a) % 3) - 1.0);
            s.values.at(y, a) = q[a - 1] * t.n.at(y, a) * std::exp(-0.5 * z + wobble);
        }
    }
    return s;
}

}  // namespace

TEST_CASE("an exact survey tunes the terminal F to the truth", "[tuning]") {
    auto t = simulate();
    ow::TuningOptions o;
    o.vpa.terminal_f.assign(6, 0.25);
    auto tuned = ow::tune(t.c, t.m, {survey(t, 0)}, o);
    CHECK(tuned.converged);
    for (int a = 1; a <= 4; ++a) {
        INFO("age " << a);
        CHECK(tuned.terminal_f[static_cast<std::size_t>(a - 1)] ==
              Approx(t.f.at(2021, a)).epsilon(1e-4));
    }
    CHECK(tuned.terminal_f[4] == Approx(t.f.at(2021, 5)).epsilon(1e-4));
    CHECK(tuned.vpa.n.at(2021, 2) == Approx(t.n.at(2021, 2)).epsilon(1e-4));
    CHECK(tuned.log_q[0][1] == Approx(std::log(0.004)).margin(1e-4));
    CHECK(std::isnan(tuned.log_q[0][5]));
    CHECK(tuned.residuals[0].at(2018, 3) == Approx(0).margin(1e-4));
}

TEST_CASE("a noisy survey still pulls the analysis toward the truth", "[tuning]") {
    auto t = simulate();
    ow::TuningOptions o;
    o.vpa.terminal_f.assign(6, 1.0);
    auto start = ow::vpa(t.c, t.m, o.vpa);
    auto tuned = ow::tune(t.c, t.m, {survey(t, 0.15)}, o);
    double before = std::fabs(start.n.at(2021, 3) - t.n.at(2021, 3));
    double after = std::fabs(tuned.vpa.n.at(2021, 3) - t.n.at(2021, 3));
    CHECK(after < before / 3);
    CHECK(tuned.iterations > 1);
}

TEST_CASE("two indices are pooled by their precision", "[tuning]") {
    auto t = simulate();
    auto good = survey(t, 0);
    auto poor = survey(t, 0.5);
    poor.name = "commercial cpue";
    ow::TuningOptions o;
    auto both = ow::tune(t.c, t.m, {good, poor}, o);
    auto alone = ow::tune(t.c, t.m, {poor}, o);
    double err_both = std::fabs(both.terminal_f[2] - t.f.at(2021, 3));
    double err_poor = std::fabs(alone.terminal_f[2] - t.f.at(2021, 3));
    CHECK(err_both < err_poor);
    CHECK(both.residuals.size() == 2);
}

TEST_CASE("indices that cannot tune are refused", "[tuning]") {
    auto t = simulate();
    ow::TuningOptions o;
    auto old = survey(t, 0);
    old.values = old.values.without_last(2);
    CHECK_THROWS_AS(ow::tune(t.c, t.m, {old}, o), ow::EstimateError);
    ow::AbundanceIndex wide{"wide", AgeMatrix(2014, 1, 8, 8, false, 1), 0.5};
    CHECK_THROWS_AS(ow::tune(t.c, t.m, {wide}, o), ow::InputError);
    auto late = survey(t, 0);
    late.timing = 1.5;
    CHECK_THROWS_AS(ow::tune(t.c, t.m, {late}, o), ow::InputError);
    auto zero = survey(t, 0);
    zero.values.at(2016, 2) = 0;
    o.skip_zeros = false;
    CHECK_THROWS_AS(ow::tune(t.c, t.m, {zero}, o), ow::InputError);
    o.skip_zeros = true;
    CHECK(ow::tune(t.c, t.m, {zero}, o).converged);
}

TEST_CASE("shrinkage pulls the final F toward its recent mean", "[tuning]") {
    auto t = simulate();
    // A survey that badly overstates the final year makes the F it implies too low.
    auto s = survey(t, 0.05);
    for (int a = 1; a <= 4; ++a) {
        s.values.at(2021, a) *= 3;
    }
    ow::TuningOptions plain;
    auto loose = ow::tune(t.c, t.m, {s}, plain);
    ow::TuningOptions firm;
    firm.shrink_se = 0.2;
    auto tight = ow::tune(t.c, t.m, {s}, firm);
    double truth = t.f.at(2021, 3);
    CHECK(loose.terminal_f[2] < truth);
    CHECK(std::fabs(tight.terminal_f[2] - truth) < std::fabs(loose.terminal_f[2] - truth));
    ow::TuningOptions none;
    none.shrink_se = 0;
    CHECK(ow::tune(t.c, t.m, {s}, none).terminal_f[2] == Approx(loose.terminal_f[2]));
}

TEST_CASE("a firm shrinkage lands on the recent mean F", "[tuning]") {
    auto t = simulate();
    ow::TuningOptions o;
    o.shrink_se = 0.001;
    o.shrink_years = 4;
    auto tuned = ow::tune(t.c, t.m, {survey(t, 0.1)}, o);
    double logs = 0;
    for (int y = 2017; y <= 2020; ++y) {
        logs += std::log(tuned.vpa.f.at(y, 2)) / 4;
    }
    CHECK(tuned.terminal_f[1] == Approx(std::exp(logs)).epsilon(0.01));
    CHECK(tuned.converged);
}
