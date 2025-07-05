#include "otolithworks/tuning.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"

namespace ow {

namespace {

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

/// The numbers at age part way through the year, which an index sees.
double at_timing(const Vpa& v, const AgeMatrix& m, int y, int a, double timing) {
    return v.n.at(y, a) * std::exp(-timing * (v.f.at(y, a) + m.at(y, a)));
}

/// The terminal F that makes the final year's numbers `n` take catch `c`.
double f_from_n(double c, double n, double m) {
    if (c <= 0) {
        return 1e-6;
    }
    if (n <= c) {
        // The indices imply fewer fish than were caught; fish as hard as the catch allows.
        return 5;
    }
    return baranov::f_for_catch(c, n, m);
}

/// The index F pulled toward the recent mean F at the same age, each weighted by the inverse
/// of its variance on the log scale.
double shrunk(double f, double index_weight, const Vpa& v, int age, const TuningOptions& o) {
    int last = v.f.last_year();
    int first = std::max(v.f.first_year(), last - o.shrink_years);
    double logs = 0;
    int n = 0;
    for (int y = first; y < last; ++y) {
        double fy = v.f.at(y, age);
        if (fy > 0) {
            logs += std::log(fy);
            ++n;
        }
    }
    if (n == 0) {
        return f;
    }
    double mean = logs / n;
    double w = 1 / (o.shrink_se * o.shrink_se);
    return std::exp((index_weight * std::log(f) + w * mean) / (index_weight + w));
}

}  // namespace

TunedVpa tune(const AgeMatrix& catches, const AgeMatrix& m,
              const std::vector<AbundanceIndex>& indices, const TuningOptions& o) {
    int yn = catches.last_year();
    int a0 = catches.first_age();
    int an = catches.last_age();
    std::vector<bool> covered(catches.ages(), false);
    for (const auto& idx : indices) {
        const auto& v = idx.values;
        if (v.first_year() < catches.first_year() || v.last_year() > yn || v.first_age() < a0 ||
            v.last_age() > an) {
            throw InputError("index " + idx.name + " covers years or ages the catch does not");
        }
        if (idx.timing < 0 || idx.timing > 1) {
            throw InputError("index " + idx.name + " must be timed within the year");
        }
        if (v.last_year() == yn) {
            for (int a = v.first_age(); a <= v.last_age(); ++a) {
                covered[static_cast<std::size_t>(a - a0)] = true;
            }
        }
    }
    bool any = false;
    for (bool c : covered) {
        any = any || c;
    }
    if (!any) {
        throw EstimateError("no index reaches the final year, so none can tune the analysis");
    }

    TunedVpa t;
    VpaOptions vo = o.vpa;
    if (vo.terminal_f.empty()) {
        vo.terminal_f.assign(catches.ages(), 0.3);
    }
    int plus_shift = catches.plus_group() ? 1 : 0;
    int oldest = an - plus_shift;
    for (t.iterations = 1; t.iterations <= o.max_iterations; ++t.iterations) {
        t.vpa = vpa(catches, m, vo);
        // Catchability and the spread of the log ratios, by index and age.
        std::vector<std::vector<double>> sigma;
        t.log_q.assign(indices.size(), std::vector<double>(catches.ages(), nan));
        sigma.assign(indices.size(), std::vector<double>(catches.ages(), nan));
        for (std::size_t i = 0; i < indices.size(); ++i) {
            const auto& idx = indices[i];
            for (int a = idx.values.first_age(); a <= idx.values.last_age(); ++a) {
                std::vector<double> logs;
                for (int y = idx.values.first_year(); y <= idx.values.last_year(); ++y) {
                    double value = idx.values.at(y, a);
                    if (value <= 0) {
                        if (o.skip_zeros) {
                            continue;
                        }
                        throw InputError("index " + idx.name + " is zero at age " +
                                         std::to_string(a) + " in " + std::to_string(y));
                    }
                    logs.push_back(std::log(value / at_timing(t.vpa, m, y, a, idx.timing)));
                }
                if (logs.empty()) {
                    continue;
                }
                double mean = 0;
                for (double l : logs) {
                    mean += l / static_cast<double>(logs.size());
                }
                double ss = 0;
                for (double l : logs) {
                    ss += (l - mean) * (l - mean);
                }
                auto k = static_cast<std::size_t>(a - a0);
                t.log_q[i][k] = mean;
                // A floor keeps a perfectly fitting index from taking all the weight.
                sigma[i][k] = std::max(
                    logs.size() > 1 ? std::sqrt(ss / static_cast<double>(logs.size() - 1)) : 0.5,
                    0.05);
            }
        }
        // The final year's numbers each index implies, pooled by inverse variance.
        std::vector<double> next = vo.terminal_f;
        for (int a = a0; a <= oldest; ++a) {
            auto k = static_cast<std::size_t>(a - a0);
            double sum = 0;
            double weights = 0;
            for (std::size_t i = 0; i < indices.size(); ++i) {
                const auto& idx = indices[i];
                if (!idx.values.has(yn, a) || std::isnan(t.log_q[i][k])) {
                    continue;
                }
                double value = idx.values.at(yn, a);
                if (value <= 0) {
                    continue;
                }
                // Back from the time of the survey to the start of the year.
                double z = t.vpa.f.at(yn, a) + m.at(yn, a);
                double log_n = std::log(value) - t.log_q[i][k] + idx.timing * z;
                double w = 1 / (sigma[i][k] * sigma[i][k]);
                sum += w * log_n;
                weights += w;
            }
            if (weights > 0) {
                double f = f_from_n(catches.at(yn, a), std::exp(sum / weights), m.at(yn, a));
                if (o.shrink_se > 0 && std::isfinite(f)) {
                    f = shrunk(f, weights, t.vpa, a, o);
                }
                // Damp the step by taking the geometric mean with the last F: the iteration can
                // otherwise swing back and forth on an age with few fish left in the catch.
                if (std::isfinite(f)) {
                    next[k] = std::clamp(std::sqrt(f * vo.terminal_f[k]), 1e-4, 5.0);
                }
            }
        }
        // Ages with no index follow the oldest age rule from the ages below them.
        for (int a = a0; a <= an; ++a) {
            auto k = static_cast<std::size_t>(a - a0);
            if (covered[k] && a <= oldest) {
                continue;
            }
            if (a > oldest) {
                // The plus group is fished as the oldest true age.
                next[k] = next[static_cast<std::size_t>(oldest - a0)];
                continue;
            }
            int from = std::max(a0, a - o.vpa.oldest_from);
            if (from >= a) {
                continue;
            }
            double s = 0;
            for (int b = from; b < a; ++b) {
                s += next[static_cast<std::size_t>(b - a0)];
            }
            next[k] = o.vpa.oldest_ratio * s / (a - from);
        }
        double change = 0;
        for (std::size_t k = 0; k < next.size(); ++k) {
            change = std::max(change, std::fabs(next[k] - vo.terminal_f[k]) / vo.terminal_f[k]);
        }
        vo.terminal_f = next;
        if (change < o.tolerance) {
            t.converged = true;
            break;
        }
    }
    t.vpa = vpa(catches, m, vo);
    t.terminal_f = vo.terminal_f;
    for (std::size_t i = 0; i < indices.size(); ++i) {
        const auto& idx = indices[i];
        AgeMatrix r = constant_like(idx.values, nan);
        for (int y = idx.values.first_year(); y <= idx.values.last_year(); ++y) {
            for (int a = idx.values.first_age(); a <= idx.values.last_age(); ++a) {
                double q = t.log_q[i][static_cast<std::size_t>(a - a0)];
                double value = idx.values.at(y, a);
                if (value > 0 && !std::isnan(q)) {
                    r.at(y, a) =
                        std::log(value) - q - std::log(at_timing(t.vpa, m, y, a, idx.timing));
                }
            }
        }
        t.residuals.push_back(std::move(r));
    }
    if (t.iterations > o.max_iterations) {
        t.iterations = o.max_iterations;
    }
    return t;
}

}  // namespace ow
