#include "otolithworks/length_based.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "otolithworks/error.hpp"

namespace ow {

double optimum_length(double linf, double m_over_k) {
    if (!(linf > 0) || !(m_over_k > 0)) {
        throw InputError("Lopt needs a positive Linf and M/K");
    }
    return linf * 3 / (3 + m_over_k);
}

FroeseIndicators froese(const LengthFrequency& f, double linf, double m_over_k, double lmat) {
    FroeseIndicators out;
    out.lopt = optimum_length(linf, m_over_k);
    out.lmat = lmat;
    out.pmat = 100 * f.share_above(lmat);
    double low = 0.9 * out.lopt;
    double high = 1.1 * out.lopt;
    out.pmega = 100 * f.share_above(high);
    out.popt = 100 * f.share_above(low) - out.pmega;
    out.lmean = f.mean();
    // The mean of the top 5% by interpolating within the classes they fill.
    double cut = f.quantile(0.95);
    double weight = 0;
    double sum = 0;
    const auto& c = f.classes();
    for (int i = f.first(); i <= f.last(); ++i) {
        double lo = std::max(c.lower(i), cut);
        double hi = c.lower(i + 1);
        if (hi <= cut) {
            continue;
        }
        double n = f.at(i) * (hi - lo) / c.width;
        sum += n * (lo + hi) / 2;
        weight += n;
    }
    out.lmax5 = weight > 0 ? sum / weight : f.quantile(1);
    return out;
}

double beverton_holt_z(const LengthFrequency& f, const Growth& g, double lc) {
    if (g.model != GrowthModel::von_bertalanffy) {
        throw InputError(
            "Beverton and Holt's mean length estimator assumes von Bertalanffy growth");
    }
    double n = 0;
    double s = 0;
    const auto& c = f.classes();
    for (int i = f.first(); i <= f.last(); ++i) {
        if (c.lower(i) >= lc) {
            n += f.at(i);
            s += f.at(i) * c.mid(i);
        }
    }
    if (n <= 0) {
        throw EstimateError("no fish in the catch are above the length of full selection");
    }
    double mean = s / n;
    if (!(mean < g.linf)) {
        throw EstimateError("the mean length is not below Linf, so Z cannot be found");
    }
    // Lc is the lower edge of the first class counted, which keeps the estimator unbiased
    // for the classes taken.
    double edge = c.lower(c.index(lc));
    if (edge < lc) {
        edge += c.width;
    }
    return g.k * (g.linf - mean) / (mean - edge);
}

CatchCurve length_converted_catch_curve(const LengthFrequency& f, const Growth& g, double from,
                                        double to_share) {
    if (g.model != GrowthModel::von_bertalanffy) {
        throw InputError("the length-converted catch curve assumes von Bertalanffy growth");
    }
    const auto& c = f.classes();
    double top = to_share * g.linf;
    // The ages of the classes need only be right relative to one another: t0 shifts them all
    // alike and the slope does not move.
    std::vector<double> x;
    std::vector<double> y;
    for (int i = f.first(); i <= f.last(); ++i) {
        double lo = c.lower(i);
        double hi = c.lower(i + 1);
        if (lo < from || hi > top || f.at(i) <= 0) {
            continue;
        }
        double dt = g.age(hi) - g.age(lo);
        x.push_back(g.age(c.mid(i)));
        y.push_back(std::log(f.at(i) / dt));
    }
    if (x.size() < 3) {
        throw EstimateError(
            "the length-converted catch curve needs three or more classes with "
            "fish between its limits");
    }
    CatchCurve cc;
    cc.line = fit_line(x, y);
    cc.z = -cc.line.slope;
    cc.se_z = cc.line.se_slope;
    cc.limb = {static_cast<int>(std::floor(x.front())), static_cast<int>(std::ceil(x.back()))};
    return cc;
}

PowellWetherall powell_wetherall(const LengthFrequency& f, double from, double min_fish) {
    const auto& c = f.classes();
    std::vector<double> cut;
    std::vector<double> excess;
    for (int i = f.first(); i <= f.last(); ++i) {
        double lower = c.lower(i);
        if (lower < from) {
            continue;
        }
        double n = 0;
        double s = 0;
        for (int j = i; j <= f.last(); ++j) {
            n += f.at(j);
            s += f.at(j) * c.mid(j);
        }
        if (n < min_fish) {
            break;
        }
        cut.push_back(lower);
        excess.push_back(s / n - lower);
    }
    if (cut.size() < 3) {
        throw EstimateError(
            "the Powell-Wetherall plot needs three or more cut-off lengths with fish "
            "above them");
    }
    PowellWetherall p;
    p.line = fit_line(cut, excess);
    double a = p.line.intercept;
    double b = p.line.slope;
    if (!(b < 0 && b > -1)) {
        throw EstimateError(
            "the Powell-Wetherall slope is not between -1 and 0, so the lengths "
            "do not show growth slowing toward Linf");
    }
    p.linf = -a / b;
    p.z_over_k = -(1 + b) / b;
    return p;
}

}  // namespace ow
