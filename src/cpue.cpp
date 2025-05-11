#include "otolithworks/cpue.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>

#include "otolithworks/error.hpp"
#include "otolithworks/matrix.hpp"

namespace ow {

namespace {

/// The levels of a factor in the order they were first seen, which makes the first record's
/// level the reference.
std::vector<std::string> levels_of(std::span<const CpueRecord> records, std::size_t f) {
    std::vector<std::string> out;
    for (const auto& r : records) {
        if (std::find(out.begin(), out.end(), r.levels[f]) == out.end()) {
            out.push_back(r.levels[f]);
        }
    }
    return out;
}

}  // namespace

CpueIndex standardise(std::span<const CpueRecord> records, const std::vector<std::string>& factors,
                      bool delta) {
    CpueIndex out;
    std::vector<CpueRecord> positive;
    std::map<int, std::pair<double, double>> raw;
    std::map<int, std::pair<double, double>> share;
    for (std::size_t i = 0; i < records.size(); ++i) {
        const auto& r = records[i];
        if (r.levels.size() != factors.size()) {
            throw InputError("record " + std::to_string(i + 1) + " has " +
                             std::to_string(r.levels.size()) + " factor levels for " +
                             std::to_string(factors.size()) + " factors");
        }
        if (!(r.effort > 0)) {
            throw InputError("record " + std::to_string(i + 1) + " has no positive effort");
        }
        if (r.catch_weight < 0) {
            throw InputError("record " + std::to_string(i + 1) + " has a negative catch");
        }
        raw[r.year].first += r.catch_weight / r.effort;
        raw[r.year].second += 1;
        share[r.year].second += 1;
        if (r.catch_weight > 0) {
            positive.push_back(r);
            share[r.year].first += 1;
        } else {
            ++out.zeros;
        }
    }
    std::vector<int> years;
    for (const auto& [y, v] : raw) {
        years.push_back(y);
    }
    if (years.size() < 2) {
        throw EstimateError("an index needs records from at least two years");
    }
    std::map<int, std::size_t> year_col;
    std::size_t col = 1;
    for (std::size_t i = 1; i < years.size(); ++i) {
        year_col[years[i]] = col++;
    }
    std::vector<std::vector<std::string>> levels;
    std::vector<std::map<std::string, std::size_t>> level_col;
    for (std::size_t f = 0; f < factors.size(); ++f) {
        levels.push_back(levels_of(positive, f));
        level_col.emplace_back();
        for (std::size_t l = 1; l < levels[f].size(); ++l) {
            level_col[f][levels[f][l]] = col++;
        }
    }
    std::size_t p = col;
    if (positive.size() <= p) {
        throw EstimateError("too few records with a catch for " + std::to_string(p) +
                            " coefficients");
    }
    Matrix x(positive.size(), p);
    std::vector<double> y;
    for (std::size_t i = 0; i < positive.size(); ++i) {
        const auto& r = positive[i];
        x(i, 0) = 1;
        if (year_col.count(r.year)) {
            x(i, year_col[r.year]) = 1;
        }
        for (std::size_t f = 0; f < factors.size(); ++f) {
            auto it = level_col[f].find(r.levels[f]);
            if (it != level_col[f].end()) {
                x(i, it->second) = 1;
            }
        }
        y.push_back(std::log(r.catch_weight / r.effort));
    }
    std::vector<double> b;
    try {
        b = least_squares(x, y);
    } catch (const EstimateError&) {
        throw EstimateError(
            "a factor is confounded with the years or another factor: some "
            "level never fished alongside the others");
    }
    auto fitted = x * b;
    double rss = 0;
    double mean = 0;
    for (double v : y) {
        mean += v / static_cast<double>(y.size());
    }
    double tss = 0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        rss += (y[i] - fitted[i]) * (y[i] - fitted[i]);
        tss += (y[i] - mean) * (y[i] - mean);
    }
    double df = static_cast<double>(y.size() - p);
    out.sigma = std::sqrt(rss / df);
    out.r_squared = tss > 0 ? 1 - rss / tss : 1;
    out.records = positive.size();
    Matrix cov = inverse_spd(x.transposed() * x);
    double s2 = out.sigma * out.sigma;

    double correction = std::exp(s2 / 2);
    double nominal_mean = 0;
    double standard_mean = 0;
    for (int yr : years) {
        double lp = b[0];
        double var = cov(0, 0);
        if (year_col.count(yr)) {
            std::size_t c = year_col[yr];
            lp += b[c];
            var += cov(c, c) + 2 * cov(0, c);
        }
        out.years.push_back(yr);
        out.nominal.push_back(raw[yr].first / raw[yr].second);
        // The chance of a catch by year is the share of records that had one, which is what
        // a binomial model on year alone estimates, and which a year of no empty hauls cannot
        // drive to infinity as a model on every factor would.
        double present = share[yr].first / share[yr].second;
        out.standardised.push_back(std::exp(lp) * correction * (delta ? present : 1));
        if (delta) {
            out.presence.push_back(present);
        }
        out.se_log.push_back(std::sqrt(var * s2));
        out.positive_share.push_back(share[yr].first / share[yr].second);
        nominal_mean += out.nominal.back() / static_cast<double>(years.size());
        standard_mean += out.standardised.back() / static_cast<double>(years.size());
    }
    for (std::size_t i = 0; i < years.size(); ++i) {
        out.nominal[i] /= nominal_mean;
        out.standardised[i] /= standard_mean;
        out.cv.push_back(std::sqrt(std::exp(out.se_log[i] * out.se_log[i]) - 1));
    }
    for (std::size_t f = 0; f < factors.size(); ++f) {
        out.effects.push_back({factors[f], levels[f][0], 0, 0});
        for (std::size_t l = 1; l < levels[f].size(); ++l) {
            std::size_t c = level_col[f][levels[f][l]];
            out.effects.push_back({factors[f], levels[f][l], b[c], std::sqrt(cov(c, c) * s2)});
        }
    }
    return out;
}

}  // namespace ow
