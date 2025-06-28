// Properties that must hold for any inputs, checked over many drawn at random from fixed seeds
// so that a failure can be reproduced.

#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "otolithworks/age_length_key.hpp"
#include "otolithworks/baranov.hpp"
#include "otolithworks/growth.hpp"
#include "otolithworks/per_recruit.hpp"
#include "otolithworks/random.hpp"
#include "otolithworks/text.hpp"
#include "otolithworks/vpa.hpp"

using Catch::Approx;

TEST_CASE("growth curves invert at every age they reach", "[properties]") {
    ow::Random r(101);
    for (int i = 0; i < 300; ++i) {
        auto model = static_cast<ow::GrowthModel>(r.below(3));
        ow::Growth g{model, 20 + 80 * r.uniform(), 0.05 + 0.8 * r.uniform(), r.uniform() * 3 - 1};
        double age = g.t0 + 0.2 + 15 * r.uniform();
        double l = g.length(age);
        if (l <= 0 || l >= g.linf * (1 - 1e-9)) {
            continue;
        }
        INFO(ow::to_string(model) << " Linf " << g.linf << " k " << g.k << " age " << age);
        CHECK(g.age(l) == Approx(age).epsilon(1e-6).margin(1e-6));
        CHECK(g.rate(age) >= 0);
    }
}

TEST_CASE("the catch equation and its inverses agree", "[properties]") {
    ow::Random r(202);
    for (int i = 0; i < 300; ++i) {
        double n = 10 + 1e6 * r.uniform();
        double f = 0.01 + 3 * r.uniform();
        double m = 0.05 + r.uniform();
        double c = ow::baranov::catch_from(n, f, m);
        double left = ow::baranov::survivors(n, f, m);
        INFO("n " << n << " f " << f << " m " << m);
        CHECK(c < n);
        CHECK(c + left < n);
        CHECK(ow::baranov::f_for_catch(c, n, m) == Approx(f).epsilon(1e-8));
        CHECK(ow::baranov::n_backward(c, left, m) == Approx(n).epsilon(1e-8));
    }
}

TEST_CASE("an age-length key loses no fish", "[properties]") {
    ow::Random r(303);
    for (int trial = 0; trial < 40; ++trial) {
        std::vector<double> lengths;
        std::vector<int> ages;
        for (int i = 0; i < 60; ++i) {
            int a = 1 + static_cast<int>(r.below(6));
            lengths.push_back(10 + 6 * a + r.normal(0, 3));
            ages.push_back(a);
        }
        auto key = ow::AgeLengthKey::build(lengths, ages, ow::LengthClasses{0, 2});
        std::vector<double> sample;
        std::vector<double> numbers;
        double total = 0;
        for (int i = 0; i < 40; ++i) {
            sample.push_back(5 + 45 * r.uniform());
            numbers.push_back(1 + 20 * r.uniform());
            total += numbers.back();
        }
        for (auto gaps : {ow::Gaps::leave, ow::Gaps::nearest}) {
            auto c = key.apply(sample, numbers, gaps);
            CHECK(c.total() + c.unaged == Approx(total));
            double shares = 0;
            for (double p : c.proportions) {
                CHECK(p >= 0);
                shares += p;
            }
            CHECK(shares == Approx(1));
        }
    }
}

TEST_CASE("spawning potential falls as fishing rises", "[properties]") {
    ow::Random r(404);
    for (int trial = 0; trial < 60; ++trial) {
        ow::AgeSchedule s;
        std::size_t ages = 4 + r.below(10);
        for (std::size_t i = 0; i < ages; ++i) {
            double age = static_cast<double>(i + 1);
            s.catch_weight.push_back(100 * (1 - std::exp(-0.3 * age)));
            s.stock_weight.push_back(s.catch_weight.back());
            s.maturity.push_back(1 / (1 + std::exp(-(age - 3))));
            s.selectivity.push_back(1 / (1 + std::exp(-2 * (age - 2.5))));
            s.m.push_back(0.1 + 0.3 * r.uniform());
        }
        s.plus_group = r.uniform() < 0.5;
        double last = 1.01;
        for (double f = 0; f <= 2; f += 0.25) {
            auto pr = ow::per_recruit(s, f);
            CHECK(pr.spr <= last);
            CHECK(pr.yield >= 0);
            last = pr.spr;
        }
        CHECK(ow::per_recruit(s, 0).spr == Approx(1));
    }
}

TEST_CASE("a VPA with the true terminal F gives back any population", "[properties]") {
    ow::Random r(505);
    for (int trial = 0; trial < 20; ++trial) {
        int years = 6 + static_cast<int>(r.below(6));
        ow::AgeMatrix n(2000, 1, static_cast<std::size_t>(years), 5, false);
        ow::AgeMatrix f = n;
        ow::AgeMatrix c = n;
        double m = 0.1 + 0.3 * r.uniform();
        for (int y = 2000; y < 2000 + years; ++y) {
            for (int a = 1; a <= 5; ++a) {
                f.at(y, a) = 0.05 + 0.8 * r.uniform();
            }
            f.at(y, 5) = (f.at(y, 2) + f.at(y, 3) + f.at(y, 4)) / 3;
            n.at(y, 1) = 500 + 5000 * r.uniform();
        }
        for (int a = 2; a <= 5; ++a) {
            n.at(2000, a) = 200 + 2000 * r.uniform();
        }
        for (int y = 2000; y < 2000 + years; ++y) {
            for (int a = 1; a <= 5; ++a) {
                c.at(y, a) = ow::baranov::catch_from(n.at(y, a), f.at(y, a), m);
                if (a < 5 && y + 1 < 2000 + years) {
                    n.at(y + 1, a + 1) = ow::baranov::survivors(n.at(y, a), f.at(y, a), m);
                }
            }
        }
        ow::VpaOptions o;
        o.terminal_f = f.year(2000 + years - 1);
        auto v = ow::vpa(c, ow::constant_like(c, m), o);
        for (int y = 2000; y < 2000 + years; ++y) {
            for (int a = 1; a <= 5; ++a) {
                CHECK(v.n.at(y, a) == Approx(n.at(y, a)).epsilon(1e-7));
            }
        }
    }
}

TEST_CASE("numbers survive printing and reading back", "[properties]") {
    ow::Random r(606);
    for (int i = 0; i < 500; ++i) {
        double v = (r.uniform() - 0.5) * std::pow(10.0, r.normal(0, 3));
        auto printed = ow::text::fixed(v, 6);
        auto read = ow::text::number(printed);
        REQUIRE(read.has_value());
        CHECK(*read == Approx(v).margin(1e-6));
        auto short_form = ow::text::format(v, 4);
        CHECK(ow::text::number(short_form).has_value());
    }
}
