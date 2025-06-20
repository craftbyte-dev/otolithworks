#include "otolithworks/stats.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "otolithworks/error.hpp"

namespace ow::stats {

double sum(std::span<const double> x) {
    // Kahan summation: catch numbers run to millions of fish and counts to single digits.
    double s = 0;
    double c = 0;
    for (double v : x) {
        double y = v - c;
        double t = s + y;
        c = (t - s) - y;
        s = t;
    }
    return s;
}

double mean(std::span<const double> x) {
    if (x.empty()) {
        throw EstimateError("a mean needs at least one value");
    }
    return sum(x) / static_cast<double>(x.size());
}

double variance(std::span<const double> x) {
    if (x.size() < 2) {
        throw EstimateError("a variance needs at least two values");
    }
    double m = mean(x);
    double ss = 0;
    for (double v : x) {
        ss += (v - m) * (v - m);
    }
    return ss / static_cast<double>(x.size() - 1);
}

double sd(std::span<const double> x) {
    return std::sqrt(variance(x));
}

double cv(std::span<const double> x) {
    return sd(x) / mean(x);
}

double quantile(std::span<const double> x, double p) {
    if (x.empty()) {
        throw EstimateError("a quantile needs at least one value");
    }
    if (!(p >= 0 && p <= 1)) {
        throw std::invalid_argument("a quantile's probability runs from 0 to 1");
    }
    std::vector<double> sorted(x.begin(), x.end());
    std::sort(sorted.begin(), sorted.end());
    double h = p * static_cast<double>(sorted.size() - 1);
    auto lo = static_cast<std::size_t>(std::floor(h));
    auto hi = std::min(lo + 1, sorted.size() - 1);
    return sorted[lo] + (h - static_cast<double>(lo)) * (sorted[hi] - sorted[lo]);
}

double median(std::span<const double> x) {
    return quantile(x, 0.5);
}

double normal_cdf(double z) {
    return 0.5 * std::erfc(-z / std::numbers::sqrt2);
}

double normal_quantile(double p) {
    if (!(p > 0 && p < 1)) {
        throw std::invalid_argument("a normal quantile needs 0 < p < 1");
    }
    static constexpr double a[] = {-3.969683028665376e+01, 2.209460984245205e+02,
                                   -2.759285104469687e+02, 1.383577518672690e+02,
                                   -3.066479806614716e+01, 2.506628277459239e+00};
    static constexpr double b[] = {-5.447609879822406e+01, 1.615858368580409e+02,
                                   -1.556989798598866e+02, 6.680131188771972e+01,
                                   -1.328068155288572e+01};
    static constexpr double c[] = {-7.784894002430293e-03, -3.223964580411365e-01,
                                   -2.400758277161838e+00, -2.549732539343734e+00,
                                   4.374664141464968e+00,  2.938163982698783e+00};
    static constexpr double d[] = {7.784695709041462e-03, 3.224671290700398e-01,
                                   2.445134137142996e+00, 3.754408661907416e+00};
    constexpr double low = 0.02425;
    double x;
    if (p < low) {
        double q = std::sqrt(-2 * std::log(p));
        x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= 1 - low) {
        double q = p - 0.5;
        double r = q * q;
        x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
        double q = std::sqrt(-2 * std::log(1 - p));
        x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    // One step of Halley's method brings the approximation to full double precision.
    double e = normal_cdf(x) - p;
    double u = e * std::sqrt(2 * std::numbers::pi) * std::exp(x * x / 2);
    return x - u / (1 + x * u / 2);
}

namespace {

/// The continued fraction for the incomplete beta function (Lentz's method).
double beta_fraction(double a, double b, double x) {
    constexpr double tiny = 1e-300;
    double qab = a + b;
    double qap = a + 1;
    double qam = a - 1;
    double c = 1;
    double d = 1 - qab * x / qap;
    if (std::fabs(d) < tiny) {
        d = tiny;
    }
    d = 1 / d;
    double h = d;
    for (int m = 1; m <= 300; ++m) {
        double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d;
        d = std::fabs(d) < tiny ? 1 / tiny : 1 / d;
        c = 1 + aa / c;
        if (std::fabs(c) < tiny) {
            c = tiny;
        }
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d;
        d = std::fabs(d) < tiny ? 1 / tiny : 1 / d;
        c = 1 + aa / c;
        if (std::fabs(c) < tiny) {
            c = tiny;
        }
        double del = d * c;
        h *= del;
        if (std::fabs(del - 1) < 1e-15) {
            break;
        }
    }
    return h;
}

}  // namespace

double incomplete_beta(double a, double b, double x) {
    if (x <= 0) {
        return 0;
    }
    if (x >= 1) {
        return 1;
    }
    double front = std::exp(std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + a * std::log(x) +
                            b * std::log1p(-x));
    if (x < (a + 1) / (a + b + 2)) {
        return front * beta_fraction(a, b, x) / a;
    }
    return 1 - front * beta_fraction(b, a, 1 - x) / b;
}

double incomplete_gamma(double a, double x) {
    if (x <= 0) {
        return 0;
    }
    double lead = std::exp(-x + a * std::log(x) - std::lgamma(a));
    if (x < a + 1) {
        // The series converges quickly below the mode.
        double term = 1 / a;
        double total = term;
        for (int n = 1; n < 1000; ++n) {
            term *= x / (a + n);
            total += term;
            if (std::fabs(term) < std::fabs(total) * 1e-16) {
                break;
            }
        }
        return total * lead;
    }
    // Above it, the continued fraction for the upper tail.
    constexpr double tiny = 1e-300;
    double b = x + 1 - a;
    double c = 1 / tiny;
    double d = 1 / b;
    double h = d;
    for (int i = 1; i < 1000; ++i) {
        double an = -i * (i - a);
        b += 2;
        d = an * d + b;
        d = std::fabs(d) < tiny ? 1 / tiny : 1 / d;
        c = b + an / c;
        if (std::fabs(c) < tiny) {
            c = tiny;
        }
        double del = d * c;
        h *= del;
        if (std::fabs(del - 1) < 1e-16) {
            break;
        }
    }
    return 1 - lead * h;
}

double t_cdf(double t, double df) {
    double x = df / (df + t * t);
    double tail = 0.5 * incomplete_beta(df / 2, 0.5, x);
    return t >= 0 ? 1 - tail : tail;
}

double t_quantile(double p, double df) {
    if (!(p > 0 && p < 1)) {
        throw std::invalid_argument("a t quantile needs 0 < p < 1");
    }
    if (!(df > 0)) {
        throw std::invalid_argument("a t quantile needs positive degrees of freedom");
    }
    // Start from the normal and polish by Newton steps on the cdf.
    double t = normal_quantile(p);
    for (int i = 0; i < 60; ++i) {
        double f = t_cdf(t, df) - p;
        double density = std::exp(std::lgamma((df + 1) / 2) - std::lgamma(df / 2)) /
                         std::sqrt(df * std::numbers::pi) * std::pow(1 + t * t / df, -(df + 1) / 2);
        double step = f / density;
        // Damp long steps in the heavy tails of small df.
        step = std::clamp(step, -2.0, 2.0);
        t -= step;
        if (std::fabs(step) < 1e-13 * std::max(1.0, std::fabs(t))) {
            break;
        }
    }
    return t;
}

double chi_square_sf(double x, double df) {
    if (x <= 0) {
        return 1;
    }
    return 1 - incomplete_gamma(df / 2, x / 2);
}

double f_sf(double f, double d1, double d2) {
    if (!(d1 > 0) || !(d2 > 0)) {
        throw std::invalid_argument("an F distribution needs positive degrees of freedom");
    }
    if (f <= 0) {
        return 1;
    }
    return incomplete_beta(d2 / 2, d1 / 2, d2 / (d2 + d1 * f));
}

double chi_square_quantile(double p, double df) {
    if (!(p > 0 && p < 1)) {
        throw std::invalid_argument("a chi-square quantile needs 0 < p < 1");
    }
    if (!(df > 0)) {
        throw std::invalid_argument("a chi-square quantile needs positive degrees of freedom");
    }
    double lo = 0;
    double hi = std::max(1.0, df);
    while (1 - chi_square_sf(hi, df) < p) {
        hi *= 2;
    }
    // The cdf rises steadily, so bisection is certain; sixty halvings reach full precision.
    for (int i = 0; i < 200 && hi - lo > 1e-12 * hi; ++i) {
        double mid = (lo + hi) / 2;
        if (1 - chi_square_sf(mid, df) < p) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return (lo + hi) / 2;
}

double two_sided(double level, double df) {
    if (!(level > 0 && level < 1)) {
        throw std::invalid_argument("a confidence level runs between 0 and 1");
    }
    double p = 1 - (1 - level) / 2;
    return df > 0 ? t_quantile(p, df) : normal_quantile(p);
}

}  // namespace ow::stats
