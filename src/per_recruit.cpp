#include "otolithworks/per_recruit.hpp"

#include <algorithm>
#include <cmath>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/text.hpp"

namespace ow {

void AgeSchedule::validate() const {
    std::size_t n = m.size();
    if (n == 0) {
        throw InputError("an age schedule needs at least one age");
    }
    struct Named {
        const char* name;
        const std::vector<double>* values;
    };
    for (auto [name, values] :
         {Named{"catch weight", &catch_weight}, Named{"stock weight", &stock_weight},
          Named{"maturity", &maturity}, Named{"selectivity", &selectivity}, Named{"M", &m}}) {
        if (values->size() != n) {
            throw InputError(std::string(name) + " has " + std::to_string(values->size()) +
                             " ages where M has " + std::to_string(n));
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (!((*values)[i] >= 0)) {
                throw InputError(std::string(name) + " at age " +
                                 std::to_string(first_age + static_cast<int>(i)) + " is negative");
            }
        }
    }
    for (double p : maturity) {
        if (p > 1) {
            throw InputError("maturity cannot exceed one");
        }
    }
    if (f_before_spawning < 0 || f_before_spawning > 1 || m_before_spawning < 0 ||
        m_before_spawning > 1) {
        throw InputError("the shares of F and M before spawning lie between 0 and 1");
    }
}

AgeSchedule schedule(const Biology& b) {
    if (b.last_age < b.first_age) {
        throw InputError("the last age comes before the first");
    }
    AgeSchedule s;
    s.first_age = b.first_age;
    s.plus_group = b.plus_group;
    s.f_before_spawning = b.spawning;
    s.m_before_spawning = b.spawning;
    double peak = 0;
    for (int a = b.first_age; a <= b.last_age; ++a) {
        double mid = std::max(b.growth.length(a + 0.5), 0.0);
        double spawn = std::max(b.growth.length(a + b.spawning), 0.0);
        s.catch_weight.push_back(mid > 0 ? b.length_weight.weight(mid) : 0);
        s.stock_weight.push_back(spawn > 0 ? b.length_weight.weight(spawn) : 0);
        s.maturity.push_back(b.maturity.at(spawn));
        s.selectivity.push_back(b.selectivity.at(mid));
        s.m.push_back(b.m);
        peak = std::max(peak, s.selectivity.back());
    }
    if (peak > 0) {
        for (double& v : s.selectivity) {
            v /= peak;
        }
    }
    s.validate();
    return s;
}

PerRecruit per_recruit(const AgeSchedule& s, double f) {
    if (!(f >= 0)) {
        throw InputError("F cannot be negative");
    }
    PerRecruit r;
    r.f = f;
    double n = 1;
    double ssb0 = 0;
    double n0 = 1;
    for (std::size_t i = 0; i < s.size(); ++i) {
        double fa = f * s.selectivity[i];
        double z = fa + s.m[i];
        double z0 = s.m[i];
        bool plus = s.plus_group && i + 1 == s.size();
        // The plus group gathers this age and every older one: a geometric sum of survivors.
        double scale = plus ? (z > 0 ? 1 / (1 - std::exp(-z)) : 0) : 1;
        double scale0 = plus ? (z0 > 0 ? 1 / (1 - std::exp(-z0)) : 0) : 1;
        double na = n * scale;
        double na0 = n0 * scale0;
        double caught = z > 0 ? fa / z * na * (1 - std::exp(-z)) : 0;
        r.catch_numbers += caught;
        r.yield += caught * s.catch_weight[i];
        r.biomass += na * s.stock_weight[i];
        double spawning = std::exp(-(s.f_before_spawning * fa + s.m_before_spawning * s.m[i]));
        double spawning0 = std::exp(-s.m_before_spawning * s.m[i]);
        r.ssb += na * spawning * s.maturity[i] * s.stock_weight[i];
        ssb0 += na0 * spawning0 * s.maturity[i] * s.stock_weight[i];
        n *= std::exp(-z);
        n0 *= std::exp(-z0);
    }
    r.spr = ssb0 > 0 ? r.ssb / ssb0 : 0;
    return r;
}

std::vector<PerRecruit> per_recruit_curve(const AgeSchedule& s, std::span<const double> fs) {
    std::vector<PerRecruit> out;
    for (double f : fs) {
        out.push_back(per_recruit(s, f));
    }
    return out;
}

std::optional<double> f_max(const AgeSchedule& s, double f_cap) {
    auto [f, value] =
        optimize::brent_min([&](double x) { return -per_recruit(s, x).yield; }, 0, f_cap, 1e-9);
    (void)value;
    if (f > f_cap * 0.999) {
        return std::nullopt;
    }
    return f;
}

double f_01(const AgeSchedule& s, double f_cap) {
    auto slope = [&](double f) {
        double h = 1e-6;
        return (per_recruit(s, f + h).yield - per_recruit(s, std::max(f - h, 0.0)).yield) /
               (f + h - std::max(f - h, 0.0));
    };
    double origin = slope(0);
    if (!(origin > 0)) {
        throw EstimateError("yield per recruit does not rise with F, so F0.1 has no meaning");
    }
    auto gap = [&](double f) { return slope(f) - 0.1 * origin; };
    if (gap(f_cap) > 0) {
        throw EstimateError("the yield curve is still steep at F = " + text::format(f_cap, 2));
    }
    return optimize::brent_root(gap, 0, f_cap, 1e-10);
}

double f_spr(const AgeSchedule& s, double target, double f_cap) {
    if (!(target > 0 && target < 1)) {
        throw InputError("an SPR target lies between 0 and 1");
    }
    auto gap = [&](double f) { return per_recruit(s, f).spr - target; };
    if (gap(f_cap) > 0) {
        throw EstimateError("no F up to " + text::format(f_cap, 2) +
                            " brings spawning biomass per recruit down to " +
                            text::format(100 * target, 1) + "%");
    }
    return optimize::brent_root(gap, 0, f_cap, 1e-10);
}

std::pair<double, double> Isopleth::best() const {
    double top = -1;
    std::pair<double, double> at{0, 0};
    for (std::size_t i = 0; i < lengths.size(); ++i) {
        for (std::size_t j = 0; j < fs.size(); ++j) {
            if (yields[i][j] > top) {
                top = yields[i][j];
                at = {lengths[i], fs[j]};
            }
        }
    }
    return at;
}

Isopleth isopleth(const Biology& b, std::span<const double> lengths, std::span<const double> fs) {
    if (lengths.empty() || fs.empty()) {
        throw InputError("an isopleth needs lengths and Fs to range over");
    }
    double spread = b.selectivity.x95() - b.selectivity.x50();
    if (!(spread > 0)) {
        spread = 0.1 * b.growth.linf;
    }
    Isopleth out;
    out.lengths.assign(lengths.begin(), lengths.end());
    out.fs.assign(fs.begin(), fs.end());
    for (double l : lengths) {
        Biology shifted = b;
        shifted.selectivity = Ogive::from_points(l, l + spread);
        auto s = schedule(shifted);
        std::vector<double> row;
        for (double f : fs) {
            row.push_back(per_recruit(s, f).yield);
        }
        out.yields.push_back(std::move(row));
    }
    return out;
}

}  // namespace ow
