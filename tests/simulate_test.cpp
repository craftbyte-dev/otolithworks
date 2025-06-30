#include "otolithworks/simulate.hpp"

#include <cmath>
#include <string>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/error.hpp"
#include "otolithworks/growth_fit.hpp"
#include "otolithworks/length_weight.hpp"
#include "otolithworks/tuning.hpp"

using Catch::Approx;

namespace {

ow::Stock stock(double sigma) {
    std::string text =
        "[stock]\nname = Test Bank haddock\nfirst age = 1\nlast age = 8\n"
        "fbar from = 2\nfbar to = 5\n"
        "[growth]\nlinf = 60\nk = 0.25\nt0 = -0.5\n"
        "[length weight]\na = 0.008\nb = 3.05\n"
        "[maturity]\nl50 = 28\nl95 = 34\n"
        "[selectivity]\nl50 = 26\nl95 = 32\n"
        "[mortality]\nm = 0.2\n"
        "[recruitment]\nsteepness = 0.8\nr0 = 20000\nsigma = " +
        std::to_string(sigma) + "\n";
    return ow::load_stock(ow::Ini::parse(text));
}

ow::SimulationSetup setup() {
    ow::SimulationSetup s;
    s.first_year = 2005;
    for (int y = 0; y < 15; ++y) {
        s.f.push_back(0.2 + 0.04 * y);
    }
    s.seed = 99;
    return s;
}

}  // namespace

TEST_CASE("the operating model fills its matrices", "[simulate]") {
    auto sim = ow::simulate(stock(0.4), setup());
    CHECK(sim.numbers.first_year() == 2005);
    CHECK(sim.numbers.last_year() == 2019);
    CHECK(sim.numbers.ages() == 8);
    CHECK(sim.catches.plus_group());
    CHECK(sim.ssb.size() == 15);
    CHECK(sim.f.at(2019, 8) == Approx(0.2 + 0.04 * 14).epsilon(0.05));
    CHECK(sim.ssb.back() < sim.ssb.front());
    CHECK(sim.fish.size() == 400);
}

TEST_CASE("the sampled catch keeps the year's true total", "[simulate]") {
    auto sim = ow::simulate(stock(0.4), setup());
    for (int y = 2005; y <= 2019; ++y) {
        double truth = 0;
        for (int a = 1; a <= 8; ++a) {
            double fa = sim.f.at(y, a);
            truth += fa / (fa + 0.2) * sim.numbers.at(y, a) * (1 - std::exp(-(fa + 0.2)));
        }
        double sampled = 0;
        for (double v : sim.catches.year(y)) {
            sampled += v;
        }
        CHECK(sampled == Approx(truth).epsilon(1e-9));
    }
}

TEST_CASE("the same seed simulates the same data", "[simulate]") {
    auto a = ow::simulate(stock(0.5), setup());
    auto b = ow::simulate(stock(0.5), setup());
    CHECK(a.survey.at(2012, 3) == b.survey.at(2012, 3));
    CHECK(a.fish[17].length == b.fish[17].length);
    auto other = setup();
    other.seed = 100;
    auto c = ow::simulate(stock(0.5), other);
    CHECK(a.survey.at(2012, 3) != c.survey.at(2012, 3));
}

TEST_CASE("the aged fish carry the stock's biology", "[simulate]") {
    auto sim = ow::simulate(stock(0.3), setup());
    std::vector<double> ages;
    std::vector<double> lengths;
    std::vector<double> weights;
    for (const auto& f : sim.fish) {
        ages.push_back(f.age + 0.5);
        lengths.push_back(f.length);
        weights.push_back(f.weight);
    }
    auto lw = ow::fit_length_weight(lengths, weights);
    CHECK(lw.b == Approx(3.05).epsilon(0.03));
    auto g = ow::fit_growth(ages, lengths);
    CHECK(g.growth.linf == Approx(60).epsilon(0.15));
}

TEST_CASE("a VPA tuned to the simulated survey finds the stock", "[simulate]") {
    auto setup_long = setup();
    setup_long.survey_cv = 0.15;
    setup_long.catch_sample = 5000;
    auto sim = ow::simulate(stock(0.4), setup_long);
    ow::AbundanceIndex survey{"survey", sim.survey, 0.5};
    ow::TuningOptions o;
    auto m = ow::constant_like(sim.catches, 0.2);
    auto tuned = ow::tune(sim.catches, m, {survey}, o);
    double truth = sim.numbers.at(2015, 3);
    CHECK(tuned.vpa.n.at(2015, 3) == Approx(truth).epsilon(0.25));
}

TEST_CASE("an operating model needs its pieces", "[simulate]") {
    auto st = stock(0.3);
    st.recruitment.reset();
    CHECK_THROWS_AS(ow::simulate(st, setup()), ow::InputError);
    auto two = setup();
    two.f = {0.2, 0.3};
    CHECK_THROWS_AS(ow::simulate(stock(0.3), two), ow::InputError);
    auto negative = setup();
    negative.f[4] = -0.1;
    CHECK_THROWS_AS(ow::simulate(stock(0.3), negative), ow::InputError);
}

TEST_CASE("simulated recruitment carries the stock's autocorrelation", "[simulate]") {
    auto lag_one = [](double rho) {
        auto st = stock(0.6);
        st.recruitment_rho = rho;
        auto s = setup();
        s.f.assign(300, 0.3);
        auto sim = ow::simulate(st, s);
        std::vector<double> logs;
        for (int y = sim.numbers.first_year() + 1; y <= sim.numbers.last_year(); ++y) {
            logs.push_back(std::log(sim.numbers.at(y, 1)));
        }
        double mean = 0;
        for (double v : logs) {
            mean += v / static_cast<double>(logs.size());
        }
        double num = 0;
        double den = 0;
        for (std::size_t i = 0; i < logs.size(); ++i) {
            den += (logs[i] - mean) * (logs[i] - mean);
            if (i > 0) {
                num += (logs[i] - mean) * (logs[i - 1] - mean);
            }
        }
        return num / den;
    };
    CHECK(lag_one(0.7) > lag_one(0) + 0.3);
}
