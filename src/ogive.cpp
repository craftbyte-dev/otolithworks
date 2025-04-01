#include "otolithworks/ogive.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

double logistic(double eta) {
    return eta >= 0 ? 1 / (1 + std::exp(-eta)) : std::exp(eta) / (1 + std::exp(eta));
}

/// The binomial deviance of one group, with 0 log 0 taken as 0.
double group_deviance(double y, double n, double p) {
    double d = 0;
    if (y > 0) {
        d += y * std::log(y / (n * p));
    }
    if (n - y > 0) {
        d += (n - y) * std::log((n - y) / (n * (1 - p)));
    }
    return 2 * d;
}

}  // namespace

BinomialFit fit_binomial(const Matrix& design, std::span<const double> successes,
                         std::span<const double> trials) {
    std::size_t m = design.rows();
    std::size_t k = design.cols();
    if (successes.size() != m || trials.size() != m) {
        throw std::invalid_argument("successes and trials must match the design");
    }
    double total_y = 0;
    double total_n = 0;
    for (std::size_t i = 0; i < m; ++i) {
        if (trials[i] < 0 || successes[i] < 0 || successes[i] > trials[i]) {
            throw InputError("row " + std::to_string(i + 1) +
                             " has successes outside zero to its trials");
        }
        total_y += successes[i];
        total_n += trials[i];
    }
    if (total_n <= 0) {
        throw EstimateError("a binomial fit needs at least one trial");
    }
    BinomialFit fit;
    fit.coefficients.assign(k, 0);
    std::vector<double> eta(m, 0);
    double previous = std::numeric_limits<double>::infinity();
    for (fit.iterations = 1; fit.iterations <= 50; ++fit.iterations) {
        Matrix xtwx(k, k);
        std::vector<double> xtwz(k, 0);
        for (std::size_t i = 0; i < m; ++i) {
            if (trials[i] == 0) {
                continue;
            }
            double p = logistic(eta[i]);
            double w = trials[i] * p * (1 - p);
            if (w < 1e-12) {
                w = 1e-12;
            }
            double z = eta[i] + (successes[i] - trials[i] * p) / w;
            for (std::size_t a = 0; a < k; ++a) {
                xtwz[a] += design(i, a) * w * z;
                for (std::size_t b = 0; b < k; ++b) {
                    xtwx(a, b) += design(i, a) * w * design(i, b);
                }
            }
        }
        fit.coefficients = solve_spd(xtwx, xtwz);
        fit.covariance = inverse_spd(xtwx);
        eta = design * fit.coefficients;
        double dev = 0;
        for (std::size_t i = 0; i < m; ++i) {
            if (trials[i] > 0) {
                dev += group_deviance(successes[i], trials[i], logistic(eta[i]));
            }
        }
        fit.deviance = dev;
        if (std::fabs(dev - previous) < 1e-10 * (std::fabs(dev) + 0.1)) {
            break;
        }
        previous = dev;
    }
    for (double c : fit.coefficients) {
        if (!std::isfinite(c) || std::fabs(c) > 1e6) {
            throw EstimateError(
                "the fit separates the data: every fish on one side of a "
                "length is mature and every fish on the other is not");
        }
    }
    if (fit.iterations > 50) {
        throw EstimateError("the binomial fit did not converge");
    }
    double p0 = total_y / total_n;
    for (std::size_t i = 0; i < m; ++i) {
        if (trials[i] > 0 && p0 > 0 && p0 < 1) {
            fit.null_deviance += group_deviance(successes[i], trials[i], p0);
        }
    }
    // Large standard errors give away a fit drifting off toward separation.
    for (std::size_t a = 0; a < k; ++a) {
        if (std::sqrt(fit.covariance(a, a)) > 1e3 * (std::fabs(fit.coefficients[a]) + 1)) {
            throw EstimateError(
                "the fit separates the data: every fish on one side of a "
                "length is mature and every fish on the other is not");
        }
    }
    return fit;
}

Ogive Ogive::from_points(double x50, double x95) {
    if (!(x95 > x50)) {
        throw InputError("the 95% point of an ogive must lie above its 50% point");
    }
    Ogive o;
    o.b = std::log(19.0) / (x95 - x50);
    o.a = -o.b * x50;
    o.covariance = Matrix(2, 2);
    return o;
}

double Ogive::at(double x) const {
    return logistic(a + b * x);
}

double Ogive::x_at(double p) const {
    if (!(p > 0 && p < 1)) {
        throw std::invalid_argument("an ogive's share lies between 0 and 1");
    }
    return (std::log(p / (1 - p)) - a) / b;
}

double Ogive::se_x50() const {
    // x50 = -a / b, so d/da = -1/b and d/db = a / b^2.
    double da = -1 / b;
    double db = a / (b * b);
    double v =
        da * da * covariance(0, 0) + 2 * da * db * covariance(0, 1) + db * db * covariance(1, 1);
    return std::sqrt(std::max(v, 0.0));
}

std::pair<double, double> Ogive::x50_interval(double level) const {
    double h = stats::two_sided(level) * se_x50();
    return {x50() - h, x50() + h};
}

Ogive fit_ogive(std::span<const double> x, std::span<const double> mature,
                std::span<const double> fish) {
    if (x.size() != mature.size() || x.size() != fish.size()) {
        throw std::invalid_argument("x, mature and fish must be equally long");
    }
    if (x.size() < 2) {
        throw EstimateError("an ogive needs fish at two or more lengths");
    }
    Matrix design(x.size(), 2);
    for (std::size_t i = 0; i < x.size(); ++i) {
        design(i, 0) = 1;
        design(i, 1) = x[i];
    }
    auto fit = fit_binomial(design, mature, fish);
    Ogive o;
    o.a = fit.coefficients[0];
    o.b = fit.coefficients[1];
    o.covariance = fit.covariance;
    o.deviance = fit.deviance;
    o.groups = x.size();
    return o;
}

Ogive fit_ogive(std::span<const double> x, std::span<const int> mature) {
    if (x.size() != mature.size()) {
        throw std::invalid_argument("x and mature must be equally long");
    }
    std::map<double, std::pair<double, double>> groups;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (mature[i] != 0 && mature[i] != 1) {
            throw InputError("fish " + std::to_string(i + 1) +
                             " is neither mature (1) nor not (0)");
        }
        groups[x[i]].first += mature[i];
        groups[x[i]].second += 1;
    }
    std::vector<double> gx;
    std::vector<double> gy;
    std::vector<double> gn;
    for (const auto& [value, counts] : groups) {
        gx.push_back(value);
        gy.push_back(counts.first);
        gn.push_back(counts.second);
    }
    return fit_ogive(gx, gy, gn);
}

}  // namespace ow
