#include "otolithworks/depletion.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

void check(std::span<const double> catches, std::span<const double> effort) {
    if (catches.size() != effort.size()) {
        throw std::invalid_argument("catches and effort must be equally long");
    }
    if (catches.size() < 3) {
        throw EstimateError("a depletion estimate needs at least three periods of fishing");
    }
    for (std::size_t i = 0; i < catches.size(); ++i) {
        if (!(effort[i] > 0)) {
            throw InputError("period " + std::to_string(i + 1) + " has no positive effort");
        }
        if (catches[i] < 0) {
            throw InputError("period " + std::to_string(i + 1) + " has a negative catch");
        }
    }
}

}  // namespace

Depletion leslie(std::span<const double> catches, std::span<const double> effort, double level) {
    check(catches, effort);
    std::vector<double> cum;
    std::vector<double> cpue;
    double taken = 0;
    for (std::size_t i = 0; i < catches.size(); ++i) {
        cum.push_back(taken);
        cpue.push_back(catches[i] / effort[i]);
        taken += catches[i];
    }
    Depletion d;
    d.line = fit_line(cum, cpue);
    if (!(d.line.slope < 0)) {
        throw EstimateError(
            "catch rates do not fall as fish are removed, so the population "
            "is not being depleted");
    }
    d.q = -d.line.slope;
    d.n0.n = d.line.intercept / d.q;
    // The x-intercept's error by the delta method on the line's own fit.
    double t = stats::two_sided(level, d.line.df());
    double s = d.line.sigma / d.q;
    double mx = d.line.mean_x;
    double dx = d.n0.n - mx;
    d.n0.se = s * std::sqrt(1 / static_cast<double>(d.line.n) + dx * dx / d.line.sxx);
    d.n0.low = std::max(d.n0.n - t * d.n0.se, taken);
    d.n0.high = d.n0.n + t * d.n0.se;
    d.n0.interval = "normal";
    return d;
}

Depletion delury(std::span<const double> catches, std::span<const double> effort, double level) {
    check(catches, effort);
    std::vector<double> cum;
    std::vector<double> lcpue;
    double spent = 0;
    double taken = 0;
    for (std::size_t i = 0; i < catches.size(); ++i) {
        if (!(catches[i] > 0)) {
            throw InputError("DeLury's method needs a catch in every period");
        }
        // The effort to the middle of the period, as DeLury's modified form takes it.
        cum.push_back(spent + effort[i] / 2);
        lcpue.push_back(std::log(catches[i] / effort[i]));
        spent += effort[i];
        taken += catches[i];
    }
    Depletion d;
    d.line = fit_line(cum, lcpue);
    if (!(d.line.slope < 0)) {
        throw EstimateError(
            "catch rates do not fall with effort, so the population is not "
            "being depleted");
    }
    d.q = -d.line.slope;
    d.n0.n = std::exp(d.line.intercept) / d.q;
    // An interval from the intercept's limits, holding q at its estimate.
    double t = stats::two_sided(level, d.line.df());
    d.n0.se = d.n0.n * d.line.se_intercept;
    d.n0.low = std::max(std::exp(d.line.intercept - t * d.line.se_intercept) / d.q, taken);
    d.n0.high = std::exp(d.line.intercept + t * d.line.se_intercept) / d.q;
    d.n0.interval = "normal";
    return d;
}

Removal removal(std::span<const double> catches, double level) {
    std::size_t k = catches.size();
    if (k < 2) {
        throw EstimateError("a removal estimate needs at least two passes");
    }
    double total = 0;
    double weighted = 0;
    for (std::size_t i = 0; i < k; ++i) {
        if (catches[i] < 0) {
            throw InputError("pass " + std::to_string(i + 1) + " has a negative catch");
        }
        total += catches[i];
        weighted += static_cast<double>(i) * catches[i];
    }
    if (total <= 0) {
        throw EstimateError("no fish were caught");
    }
    double ratio = weighted / total;
    double kk = static_cast<double>(k);
    // Zippin: the p that solves (1 - p) / p - k (1 - p)^k / (1 - (1 - p)^k) = X / T. The left
    // falls from (k - 1) / 2 at p = 0 toward 0 at p = 1, so a ratio that large has no answer.
    if (ratio >= (kk - 1) / 2 - 1e-9) {
        throw EstimateError(
            "catches do not fall from pass to pass, so the population has no "
            "upper bound");
    }
    auto gap = [&](double p) {
        // 1 - (1 - p)^k by expm1 and log1p, which keeps its digits when p is small.
        double log_qk = kk * std::log1p(-p);
        double not_all = -std::expm1(log_qk);
        return (1 - p) / p - kk * std::exp(log_qk) / not_all - ratio;
    };
    Removal r;
    r.total = total;
    r.p = ratio <= 1e-12 ? 1 : optimize::brent_root(gap, 1e-6, 1 - 1e-12, 1e-14);
    double q = 1 - r.p;
    double qk = std::pow(q, kk);
    r.n.n = total / (1 - qk);
    double denom = (1 - qk) * (1 - qk) - kk * kk * r.p * r.p * std::pow(q, kk - 1);
    double var = denom > 0 ? r.n.n * (1 - qk) * qk / denom : 0;
    r.n.se = std::sqrt(std::max(var, 0.0));
    double h = stats::two_sided(level) * r.n.se;
    r.n.low = std::max(r.n.n - h, total);
    r.n.high = r.n.n + h;
    r.n.interval = "normal";
    return r;
}

}  // namespace ow
