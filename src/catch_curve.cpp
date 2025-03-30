#include "otolithworks/catch_curve.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

void check(std::span<const int> ages, std::span<const double> catches) {
    if (ages.size() != catches.size()) {
        throw std::invalid_argument("ages and catches must be equally long");
    }
    for (std::size_t i = 0; i < ages.size(); ++i) {
        if (catches[i] < 0) {
            throw InputError("the catch at age " + std::to_string(ages[i]) + " is negative");
        }
        if (i > 0 && ages[i] <= ages[i - 1]) {
            throw InputError("ages must rise from one row to the next");
        }
    }
}

}  // namespace

int peak_age(std::span<const int> ages, std::span<const double> catches) {
    check(ages, catches);
    auto it = std::max_element(catches.begin(), catches.end());
    if (it == catches.end() || *it <= 0) {
        throw EstimateError("there is no catch to find a peak in");
    }
    return ages[static_cast<std::size_t>(it - catches.begin())];
}

Limb descending_limb(std::span<const int> ages, std::span<const double> catches,
                     std::optional<int> first, std::optional<int> last) {
    Limb l;
    l.first = first ? *first : peak_age(ages, catches);
    if (last) {
        l.last = *last;
    } else {
        check(ages, catches);
        l.last = l.first;
        for (std::size_t i = 0; i < ages.size(); ++i) {
            if (catches[i] > 0) {
                l.last = std::max(l.last, ages[i]);
            }
        }
    }
    if (l.last < l.first) {
        throw InputError("the limb ends before it starts");
    }
    return l;
}

std::pair<double, double> CatchCurve::interval(double level) const {
    double h = stats::two_sided(level, line.df()) * se_z;
    return {z - h, z + h};
}

CatchCurve catch_curve(std::span<const int> ages, std::span<const double> catches, Limb limb,
                       bool weighted) {
    check(ages, catches);
    std::vector<double> x;
    std::vector<double> y;
    for (std::size_t i = 0; i < ages.size(); ++i) {
        if (ages[i] >= limb.first && ages[i] <= limb.last && catches[i] > 0) {
            x.push_back(ages[i]);
            y.push_back(std::log(catches[i]));
        }
    }
    if (x.size() < 3) {
        throw EstimateError("a catch curve needs at least three ages with fish on its limb");
    }
    CatchCurve c;
    c.limb = limb;
    c.line = fit_line(x, y);
    if (weighted) {
        std::vector<double> w;
        for (double a : x) {
            w.push_back(std::max(c.line.at(a), 0.0));
        }
        if (std::count_if(w.begin(), w.end(), [](double v) { return v > 0; }) >= 3) {
            c.line = fit_line(x, y, w);
        }
    }
    c.z = -c.line.slope;
    c.se_z = c.line.se_slope;
    return c;
}

ChapmanRobson chapman_robson(std::span<const int> ages, std::span<const double> catches,
                             Limb limb) {
    check(ages, catches);
    double n = 0;
    double t = 0;
    std::vector<double> counts;
    for (std::size_t i = 0; i < ages.size(); ++i) {
        if (ages[i] < limb.first || ages[i] > limb.last) {
            continue;
        }
        n += catches[i];
        t += (ages[i] - limb.first) * catches[i];
    }
    for (int a = limb.first; a <= limb.last; ++a) {
        double c = 0;
        for (std::size_t i = 0; i < ages.size(); ++i) {
            if (ages[i] == a) {
                c = catches[i];
            }
        }
        counts.push_back(c);
    }
    if (n < 2 || t <= 0 || counts.size() < 2) {
        throw EstimateError("Chapman-Robson needs fish at two or more ages of the limb");
    }
    ChapmanRobson cr;
    cr.limb = limb;
    cr.fish = n;
    cr.survival = t / (n + t - 1);
    // Smith et al. (2012) eq. 4: the bias corrected Z.
    cr.z = -std::log(cr.survival) - (n - 1) * (n - 2) / (n * (t + 1) * (n + t - 1));
    // Goodness of fit against the geometric frequencies the survival implies.
    double s = std::exp(-cr.z);
    double chi = 0;
    std::size_t cells = counts.size();
    for (std::size_t k = 0; k < cells; ++k) {
        double e = n * (1 - s) * std::pow(s, static_cast<double>(k));
        if (e > 0) {
            chi += (counts[k] - e) * (counts[k] - e) / e;
        }
    }
    double df = static_cast<double>(cells) - 1;
    cr.c_hat = df > 0 ? std::max(1.0, chi / df) : 1;
    cr.se_z = std::sqrt(cr.c_hat) * (1 - s) / std::sqrt(n * s);
    return cr;
}

}  // namespace ow
