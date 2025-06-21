#include "otolithworks/forecast.hpp"

#include <cmath>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

namespace {

/// The F at each age for an F-bar, from the forecast's selectivity.
std::vector<double> f_at_age(const ForecastSetup& p, double fbar) {
    double mean = 0;
    for (int a = p.fbar_from; a <= p.fbar_to; ++a) {
        mean += p.selectivity[static_cast<std::size_t>(a - p.schedule.first_age)];
    }
    mean /= p.fbar_to - p.fbar_from + 1;
    std::vector<double> f;
    for (double s : p.selectivity) {
        f.push_back(mean > 0 ? fbar * s / mean : 0);
    }
    return f;
}

struct Year {
    double catch_weight = 0;
    double ssb = 0;
    std::vector<double> next;
};

Year fish(const ForecastSetup& p, const std::vector<double>& n, double fbar) {
    const auto& s = p.schedule;
    auto f = f_at_age(p, fbar);
    Year y;
    y.next.assign(n.size(), 0);
    for (std::size_t i = 0; i < n.size(); ++i) {
        y.catch_weight += baranov::catch_from(n[i], f[i], s.m[i]) * s.catch_weight[i];
        double z = s.f_before_spawning * f[i] + s.m_before_spawning * s.m[i];
        y.ssb += n[i] * std::exp(-z) * s.maturity[i] * s.stock_weight[i];
        double left = baranov::survivors(n[i], f[i], s.m[i]);
        if (i + 1 < n.size()) {
            y.next[i + 1] += left;
        } else if (s.plus_group) {
            y.next[i] += left;
        }
    }
    y.next[0] = p.recruits;
    return y;
}

double ssb_at_start(const ForecastSetup& p, const std::vector<double>& n) {
    double ssb = 0;
    const auto& s = p.schedule;
    for (std::size_t i = 0; i < n.size(); ++i) {
        ssb += n[i] * s.maturity[i] * s.stock_weight[i];
    }
    return ssb;
}

}  // namespace

Forecast short_term_forecast(const ForecastSetup& p, const std::vector<double>& multipliers,
                             const std::vector<NamedF>& named) {
    p.schedule.validate();
    std::size_t ages = p.schedule.size();
    if (p.start.size() != ages || p.selectivity.size() != ages) {
        throw InputError("the forecast's numbers and selectivity must cover the stock's " +
                         std::to_string(ages) + " ages");
    }
    if (p.fbar_from < p.schedule.first_age || p.fbar_to > p.schedule.last_age() ||
        p.fbar_from > p.fbar_to) {
        throw InputError("the F-bar ages lie outside the stock's ages");
    }
    if (!(p.f_status_quo >= 0) || !(p.recruits >= 0)) {
        throw InputError("status quo F and recruitment cannot be negative");
    }
    Forecast out;
    auto intermediate = fish(p, p.start, p.f_status_quo);
    out.intermediate_catch = intermediate.catch_weight;
    out.ssb_intermediate = intermediate.ssb;
    std::vector<NamedF> all;
    for (double m : multipliers) {
        if (m < 0) {
            throw InputError("an F multiplier cannot be negative");
        }
        all.push_back({"F status quo x " + text::format(m, 2), m * p.f_status_quo});
    }
    for (const auto& n : named) {
        all.push_back(n);
    }
    out.ssb_advice_year = fish(p, intermediate.next, 0).ssb;
    for (const auto& option : all) {
        auto advice = fish(p, intermediate.next, option.f);
        CatchOption c;
        c.basis = option.basis;
        c.f = option.f;
        c.catch_weight = advice.catch_weight;
        c.ssb_advice_year = advice.ssb;
        c.ssb_after = ssb_at_start(p, advice.next);
        c.ssb_change = out.ssb_advice_year > 0 ? c.ssb_after / out.ssb_advice_year - 1 : 0;
        out.options.push_back(c);
    }
    return out;
}

}  // namespace ow
