#include "otolithworks/survey.hpp"

#include <algorithm>
#include <cmath>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

std::pair<double, double> StratifiedMean::interval(double level) const {
    double h = stats::two_sided(level, df) * se;
    return {mean - h, mean + h};
}

double StratifiedMean::total(double catchability) const {
    if (!(catchability > 0)) {
        throw InputError("catchability must be positive");
    }
    double area = 0;
    for (const auto& s : strata) {
        area += s.area;
    }
    return mean * area / catchability;
}

namespace {

/// Pennington's G_m(t), a series that converges quickly for the t of real surveys.
double g_series(double m, double t) {
    if (m <= 1) {
        return 1;
    }
    double total = 1 + (m - 1) * t / m;
    double term = (m - 1) * t / m;
    for (int j = 2; j < 60; ++j) {
        double jj = j;
        // From term j - 1 to term j: times (m - 1)^2 t / (m (m + 2j - 3) j).
        term *= (m - 1) * (m - 1) * t / (m * (m + 2 * jj - 3) * jj);
        total += term;
        if (std::fabs(term) < 1e-15 * std::fabs(total)) {
            break;
        }
    }
    return total;
}

}  // namespace

DeltaMean pennington(std::span<const double> values) {
    if (values.empty()) {
        throw EstimateError("a delta mean needs tows");
    }
    std::vector<double> logs;
    for (double v : values) {
        if (v < 0) {
            throw InputError("a catch cannot be negative");
        }
        if (v > 0) {
            logs.push_back(std::log(v));
        }
    }
    double n = static_cast<double>(values.size());
    double m = static_cast<double>(logs.size());
    DeltaMean d;
    if (logs.empty()) {
        return d;
    }
    if (logs.size() == 1) {
        double x = std::exp(logs[0]);
        d.mean = x / n;
        d.variance = x * x / (n * n);
        return d;
    }
    double ybar = stats::mean(logs);
    double s2 = stats::variance(logs);
    d.mean = m / n * std::exp(ybar) * g_series(m, s2 / 2);
    double g1 = g_series(m, s2 / 2);
    double g2 = g_series(m, (m - 2) / (m - 1) * s2);
    double tail = n > 1 ? (m - 1) / (n - 1) * g2 : 0;
    d.variance = std::max(0.0, m / n * std::exp(2 * ybar) * (m / n * g1 * g1 - tail));
    return d;
}

StratifiedMean stratified_mean(std::span<const Tow> tows,
                               const std::map<std::string, double>& areas, bool delta) {
    if (tows.empty()) {
        throw EstimateError("a survey estimate needs tows");
    }
    bool swept = tows.front().swept.has_value();
    std::map<std::string, std::vector<double>> by;
    for (std::size_t i = 0; i < tows.size(); ++i) {
        const auto& t = tows[i];
        if (!areas.count(t.stratum)) {
            throw InputError("tow " + std::to_string(i + 1) + " is in stratum " + t.stratum +
                             ", which has no area");
        }
        if (t.swept.has_value() != swept) {
            throw InputError("give a swept area for every tow or for none");
        }
        if (t.catch_value < 0) {
            throw InputError("tow " + std::to_string(i + 1) + " has a negative catch");
        }
        double v = t.catch_value;
        if (swept) {
            if (!(*t.swept > 0)) {
                throw InputError("tow " + std::to_string(i + 1) + " swept no area");
            }
            v /= *t.swept;
        }
        by[t.stratum].push_back(v);
    }
    StratifiedMean out;
    double total_area = 0;
    for (const auto& [name, area] : areas) {
        if (!(area > 0)) {
            throw InputError("stratum " + name + " needs a positive area");
        }
        if (by.count(name)) {
            total_area += area;
        }
    }
    double var = 0;
    double num = 0;
    double den = 0;
    for (const auto& [name, values] : by) {
        if (values.size() < 2) {
            throw EstimateError("stratum " + name +
                                " has only one tow, so its variance is "
                                "unknown; merge it with a neighbour");
        }
        StratumResult s;
        s.name = name;
        s.area = areas.at(name);
        s.tows = values.size();
        if (delta) {
            auto d = pennington(values);
            s.mean = d.mean;
            // Pennington's is the variance of the mean; scale it to a per tow variance so
            // the stratified sums treat both estimators alike.
            s.variance = d.variance * static_cast<double>(values.size());
        } else {
            s.mean = stats::mean(values);
            s.variance = stats::variance(values);
        }
        double w = s.area / total_area;
        out.mean += w * s.mean;
        double g = w * w / static_cast<double>(s.tows);
        var += g * s.variance;
        num += g * s.variance;
        den += (g * s.variance) * (g * s.variance) / static_cast<double>(s.tows - 1);
        out.strata.push_back(s);
    }
    out.se = std::sqrt(var);
    out.df = den > 0 ? num * num / den : static_cast<double>(tows.size() - by.size());
    return out;
}

std::map<std::string, int> allocate(const StratifiedMean& last, int tows, bool neyman) {
    int strata = static_cast<int>(last.strata.size());
    if (tows < 2 * strata) {
        throw InputError("there must be at least two tows for each of the " +
                         std::to_string(strata) + " strata");
    }
    std::vector<double> weight;
    double sum = 0;
    for (const auto& s : last.strata) {
        double w = neyman ? s.area * std::sqrt(s.variance) : s.area;
        weight.push_back(w);
        sum += w;
    }
    if (sum <= 0) {
        // Every stratum was empty and alike: share by area instead.
        return allocate(last, tows, false);
    }
    // Two tows each first, then the rest by weight, rounding by largest remainder.
    std::map<std::string, int> out;
    int spare = tows - 2 * strata;
    std::vector<std::pair<double, std::size_t>> remainders;
    int given = 0;
    for (std::size_t i = 0; i < last.strata.size(); ++i) {
        double share = spare * weight[i] / sum;
        int whole = static_cast<int>(std::floor(share));
        out[last.strata[i].name] = 2 + whole;
        given += whole;
        remainders.emplace_back(share - whole, i);
    }
    std::sort(remainders.begin(), remainders.end(), [](const auto& a, const auto& b) {
        return a.first > b.first || (a.first == b.first && a.second < b.second);
    });
    for (int k = 0; k < spare - given; ++k) {
        out[last.strata[remainders[static_cast<std::size_t>(k)].second].name] += 1;
    }
    return out;
}

}  // namespace ow
