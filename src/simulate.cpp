#include "otolithworks/simulate.hpp"

#include <algorithm>
#include <cmath>

#include "otolithworks/baranov.hpp"
#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/random.hpp"

namespace ow {

Simulation simulate(const Stock& stock, const SimulationSetup& setup) {
    if (!stock.recruitment) {
        throw InputError("an operating model needs the stock's [recruitment] relation");
    }
    if (setup.f.size() < 3) {
        throw InputError("simulate at least three years");
    }
    for (double f : setup.f) {
        if (!(f >= 0)) {
            throw InputError("F cannot be negative");
        }
    }
    if (setup.catch_sample < 1 || setup.aged_fish < 0 || !(setup.survey_q > 0)) {
        throw InputError("the samples need fish and the survey a positive catchability");
    }
    const auto& s = stock.schedule;
    const auto& sr = *stock.recruitment;
    std::size_t years = setup.f.size();
    std::size_t ages = s.size();
    Random random(setup.seed);
    Simulation out;
    out.numbers = AgeMatrix(setup.first_year, s.first_age, years, ages, s.plus_group);
    out.f = out.numbers;
    out.catches = out.numbers;
    out.survey = out.numbers;

    // Start from the equilibrium of the first year's F.
    double f0 = setup.f.front();
    double r0 = equilibrium(s, sr, f0).recruits;
    std::vector<double> n;
    double x = r0;
    for (std::size_t i = 0; i < ages; ++i) {
        double z = f0 * s.selectivity[i] + s.m[i];
        bool plus = s.plus_group && i + 1 == ages;
        n.push_back(plus ? x / (1 - std::exp(-z)) : x);
        x *= std::exp(-z);
    }
    double sigma_r = stock.recruitment_sigma;
    double rho = stock.recruitment_rho;
    double deviation = 0;
    double sigma_s = std::sqrt(std::log(1 + setup.survey_cv * setup.survey_cv));
    for (std::size_t t = 0; t < years; ++t) {
        int year = setup.first_year + static_cast<int>(t);
        double f = setup.f[t];
        double ssb = 0;
        std::vector<double> c(ages);
        double total = 0;
        for (std::size_t i = 0; i < ages; ++i) {
            int age = s.first_age + static_cast<int>(i);
            double fa = f * s.selectivity[i];
            out.numbers.at(year, age) = n[i];
            out.f.at(year, age) = fa;
            c[i] = baranov::catch_from(n[i], fa, s.m[i]);
            total += c[i];
            double spawn = s.f_before_spawning * fa + s.m_before_spawning * s.m[i];
            ssb += n[i] * std::exp(-spawn) * s.maturity[i] * s.stock_weight[i];
            double seen = n[i] * std::exp(-setup.survey_timing * (fa + s.m[i]));
            out.survey.at(year, age) =
                setup.survey_q * seen * random.lognormal(-sigma_s * sigma_s / 2, sigma_s);
        }
        out.ssb.push_back(ssb);
        // The catch at age as a market sampling programme would see it.
        if (total > 0) {
            auto counts = random.multinomial(setup.catch_sample, c);
            for (std::size_t i = 0; i < ages; ++i) {
                out.catches.at(year, s.first_age + static_cast<int>(i)) =
                    total * static_cast<double>(counts[i]) /
                    static_cast<double>(setup.catch_sample);
            }
        }
        if (t + 1 == years && setup.aged_fish > 0 && total > 0) {
            auto counts = random.multinomial(setup.aged_fish, c);
            for (std::size_t i = 0; i < ages; ++i) {
                int age = s.first_age + static_cast<int>(i);
                for (long k = 0; k < counts[i]; ++k) {
                    // Fish caught through the year are measured at their age plus a part year.
                    double when = age + random.uniform();
                    double mean_length = std::max(stock.biology.growth.length(when), 1.0);
                    double length = mean_length * random.lognormal(0, setup.length_cv);
                    double weight = stock.biology.length_weight.weight(length, false) *
                                    random.lognormal(0, setup.weight_cv);
                    bool mature = random.uniform() < stock.biology.maturity.at(length);
                    out.fish.push_back({age, length, weight, mature});
                }
            }
        }
        // Survivors and recruits for next year.
        std::vector<double> next(ages, 0);
        for (std::size_t i = 0; i + 1 < ages; ++i) {
            next[i + 1] = baranov::survivors(n[i], f * s.selectivity[i], s.m[i]);
        }
        if (s.plus_group) {
            next[ages - 1] +=
                baranov::survivors(n[ages - 1], f * s.selectivity[ages - 1], s.m[ages - 1]);
        }
        double r = sr.recruits(ssb);
        if (sigma_r > 0) {
            // The same AR(1) deviations the projections draw, so a simulated history and a
            // projection of it share the runs of good and bad years.
            double innovation = random.normal(0, sigma_r);
            deviation =
                t == 0 ? innovation : rho * deviation + std::sqrt(1 - rho * rho) * innovation;
            r *= std::exp(deviation - sigma_r * sigma_r / 2);
        }
        next[0] = r;
        n = std::move(next);
    }
    return out;
}

}  // namespace ow
