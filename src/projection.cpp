#include "otolithworks/projection.hpp"

#include <algorithm>
#include <cmath>
#include <string>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/stats.hpp"
#include "otolithworks/text.hpp"

namespace ow {

RuleKind parse_rule(std::string_view name) {
    auto n = text::lower(text::trim(name));
    for (char& c : n) {
        if (c == ' ' || c == '_') {
            c = '-';
        }
    }
    if (n == "constant-f" || n == "f") {
        return RuleKind::constant_f;
    }
    if (n == "constant-catch" || n == "catch" || n == "tac") {
        return RuleKind::constant_catch;
    }
    if (n == "ices" || n == "advice") {
        return RuleKind::ices;
    }
    if (n == "40-10" || n == "forty-ten") {
        return RuleKind::forty_ten;
    }
    throw InputError("unknown harvest rule: " + std::string(name) +
                     " (constant-f, constant-catch, ices or 40-10)");
}

std::string to_string(RuleKind r) {
    switch (r) {
        case RuleKind::constant_f:
            return "constant F";
        case RuleKind::constant_catch:
            return "constant catch";
        case RuleKind::ices:
            return "ICES advice rule";
        case RuleKind::forty_ten:
            return "40-10 rule";
    }
    return "";
}

double HarvestRule::f_for(double ssb) const {
    switch (kind) {
        case RuleKind::constant_f:
        case RuleKind::constant_catch:
            return f_target;
        case RuleKind::ices:
            if (!(b_trigger > 0)) {
                throw InputError("the ICES rule needs Btrigger");
            }
            return f_target * std::min(1.0, ssb / b_trigger);
        case RuleKind::forty_ten: {
            if (!(b0 > 0)) {
                throw InputError("the 40-10 rule needs B0");
            }
            double d = ssb / b0;
            if (d <= 0.1) {
                return 0;
            }
            if (d >= 0.4) {
                return f_target;
            }
            return f_target * (d - 0.1) / 0.3;
        }
    }
    return 0;
}

namespace {

struct YearCatch {
    double numbers = 0;
    double yield = 0;
};

YearCatch catch_at(const AgeSchedule& s, const std::vector<double>& n, double f) {
    YearCatch c;
    for (std::size_t i = 0; i < n.size(); ++i) {
        double ca = baranov::catch_from(n[i], f * s.selectivity[i], s.m[i]);
        c.numbers += ca;
        c.yield += ca * s.catch_weight[i];
    }
    return c;
}

double spawning(const AgeSchedule& s, const std::vector<double>& n, double f) {
    double ssb = 0;
    for (std::size_t i = 0; i < n.size(); ++i) {
        double z = s.f_before_spawning * f * s.selectivity[i] + s.m_before_spawning * s.m[i];
        ssb += n[i] * std::exp(-z) * s.maturity[i] * s.stock_weight[i];
    }
    return ssb;
}

/// The F whose yield is `target`, up to the cap.
double f_for_yield(const AgeSchedule& s, const std::vector<double>& n, double target, double cap) {
    if (target <= 0) {
        return 0;
    }
    if (catch_at(s, n, cap).yield <= target) {
        return cap;
    }
    return optimize::brent_root([&](double f) { return catch_at(s, n, f).yield - target; }, 0, cap,
                                1e-12);
}

}  // namespace

std::vector<ProjectedYear> project(const ProjectionSetup& p, const HarvestRule& rule,
                                   Random* random) {
    const auto& s = p.schedule;
    s.validate();
    if (p.start.size() != s.size()) {
        throw InputError("the starting numbers give " + std::to_string(p.start.size()) +
                         " ages where the stock has " + std::to_string(s.size()));
    }
    if (p.years < 1) {
        throw InputError("a projection needs at least one year");
    }
    if (!(p.recruitment_rho > -1 && p.recruitment_rho < 1)) {
        throw InputError("the autocorrelation of recruitment lies between -1 and 1");
    }
    if (p.recruitment_sigma > 0 && !random) {
        throw InputError("stochastic recruitment needs a random number generator");
    }
    std::vector<double> n = p.start;
    std::vector<double> ssb_history;
    std::optional<double> last = p.last_catch;
    std::vector<ProjectedYear> out;
    int lag = std::max(1, s.first_age);
    double deviation = 0;
    for (int t = 0; t < p.years; ++t) {
        ProjectedYear y;
        y.year = p.first_year + t;
        y.recruits = n.front();
        // The rule sees the spawning stock before this year's fishing.
        double ssb_start = spawning(s, n, 0);
        double f = 0;
        if (rule.kind == RuleKind::constant_catch) {
            f = f_for_yield(s, n, rule.catch_target, rule.f_cap);
        } else {
            f = std::min(rule.f_for(ssb_start), rule.f_cap);
        }
        auto c = catch_at(s, n, f);
        bool below = rule.b_trigger > 0 && ssb_start < rule.b_trigger;
        if (rule.max_change > 0 && last && !below && *last > 0) {
            double lo = *last * (1 - rule.max_change);
            double hi = *last * (1 + rule.max_change);
            double limited = std::clamp(c.yield, lo, hi);
            if (limited != c.yield) {
                f = f_for_yield(s, n, limited, rule.f_cap);
                c = catch_at(s, n, f);
            }
        }
        y.f = f;
        y.catch_numbers = c.numbers;
        y.yield = c.yield;
        y.ssb = spawning(s, n, f);
        for (std::size_t i = 0; i < n.size(); ++i) {
            y.biomass += n[i] * s.stock_weight[i];
        }
        ssb_history.push_back(y.ssb);
        last = c.yield;
        out.push_back(y);

        // Survivors age into next year, the plus group gathering its own survivors too.
        std::vector<double> next(n.size(), 0);
        for (std::size_t i = 0; i + 1 < n.size(); ++i) {
            next[i + 1] = baranov::survivors(n[i], f * s.selectivity[i], s.m[i]);
        }
        if (s.plus_group) {
            std::size_t last_age = n.size() - 1;
            next[last_age] +=
                baranov::survivors(n[last_age], f * s.selectivity[last_age], s.m[last_age]);
        }
        // Recruits at the first age next year were spawned `lag` years before it.
        std::size_t from = ssb_history.size() >= static_cast<std::size_t>(lag)
                               ? ssb_history.size() - static_cast<std::size_t>(lag)
                               : 0;
        double r = p.recruitment.recruits(ssb_history[from]);
        if (p.recruitment_sigma > 0) {
            // AR(1) deviations: each year carries rho of the last, with the innovation scaled
            // so the deviations' own spread stays sigma.
            double sg = p.recruitment_sigma;
            double rho = p.recruitment_rho;
            double innovation = random->normal(0, sg);
            deviation =
                t == 0 ? innovation : rho * deviation + std::sqrt(1 - rho * rho) * innovation;
            r *= std::exp(deviation - sg * sg / 2);
        }
        next[0] = r;
        n = std::move(next);
    }
    return out;
}

ProjectionSummary project_many(const ProjectionSetup& setup, const HarvestRule& rule,
                               int replicates, double b_lim, std::uint64_t seed) {
    if (replicates < 1) {
        throw InputError("a projection needs at least one replicate");
    }
    Random random(seed);
    std::size_t years = static_cast<std::size_t>(setup.years);
    std::vector<std::vector<double>> ssb(years);
    std::vector<std::vector<double>> yield(years);
    std::vector<std::vector<double>> f(years);
    ProjectionSummary out;
    out.replicates = replicates;
    out.risk.assign(years, 0);
    for (int r = 0; r < replicates; ++r) {
        auto run = project(setup, rule, &random);
        for (std::size_t t = 0; t < years; ++t) {
            ssb[t].push_back(run[t].ssb);
            yield[t].push_back(run[t].yield);
            f[t].push_back(run[t].f);
            if (run[t].ssb < b_lim) {
                out.risk[t] += 1.0 / replicates;
            }
            if (r == 0) {
                out.years.push_back(run[t].year);
            }
        }
    }
    auto percentiles = [](const std::vector<double>& v) {
        std::array<double, 5> p{};
        const double at[] = {0.05, 0.25, 0.5, 0.75, 0.95};
        for (std::size_t i = 0; i < 5; ++i) {
            p[i] = stats::quantile(v, at[i]);
        }
        return p;
    };
    for (std::size_t t = 0; t < years; ++t) {
        out.ssb.push_back(percentiles(ssb[t]));
        out.yield.push_back(percentiles(yield[t]));
        out.f.push_back(percentiles(f[t]));
        out.max_risk = std::max(out.max_risk, out.risk[t]);
    }
    return out;
}

}  // namespace ow
