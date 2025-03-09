#include "otolithworks/optimize.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

#include "otolithworks/error.hpp"

namespace ow::optimize {

namespace {

double safe(const Function& f, std::span<const double> x) {
    double v = f(x);
    return std::isfinite(v) ? v : std::numeric_limits<double>::max();
}

/// One run of the simplex search; `evaluations` counts across runs.
Minimum simplex(const Function& f, std::vector<double> start, const std::vector<double>& step,
                const Options& o, int& evaluations) {
    std::size_t n = start.size();
    std::vector<std::vector<double>> p(n + 1, start);
    std::vector<double> v(n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        p[i + 1][i] += step[i];
    }
    for (std::size_t i = 0; i <= n; ++i) {
        v[i] = safe(f, p[i]);
        ++evaluations;
    }
    std::vector<std::size_t> order(n + 1);
    auto point = [&](const std::vector<double>& centre, const std::vector<double>& worst,
                     double t) {
        std::vector<double> x(n);
        for (std::size_t j = 0; j < n; ++j) {
            x[j] = centre[j] + t * (worst[j] - centre[j]);
        }
        return x;
    };
    while (true) {
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](auto a, auto b) { return v[a] < v[b]; });
        std::size_t best = order.front();
        std::size_t worst = order.back();
        std::size_t second = order[n - 1];
        double spread = std::fabs(v[worst] - v[best]);
        if (spread <= o.tolerance * (std::fabs(v[best]) + o.tolerance)) {
            return {p[best], v[best], evaluations, true};
        }
        if (evaluations >= o.max_evaluations) {
            return {p[best], v[best], evaluations, false};
        }
        std::vector<double> centre(n, 0);
        for (std::size_t i = 0; i <= n; ++i) {
            if (i == worst) {
                continue;
            }
            for (std::size_t j = 0; j < n; ++j) {
                centre[j] += p[i][j] / static_cast<double>(n);
            }
        }
        auto reflected = point(centre, p[worst], -1);
        double vr = safe(f, reflected);
        ++evaluations;
        if (vr < v[best]) {
            auto expanded = point(centre, p[worst], -2);
            double ve = safe(f, expanded);
            ++evaluations;
            if (ve < vr) {
                p[worst] = expanded;
                v[worst] = ve;
            } else {
                p[worst] = reflected;
                v[worst] = vr;
            }
            continue;
        }
        if (vr < v[second]) {
            p[worst] = reflected;
            v[worst] = vr;
            continue;
        }
        bool outside = vr < v[worst];
        auto contracted = point(centre, p[worst], outside ? -0.5 : 0.5);
        double vc = safe(f, contracted);
        ++evaluations;
        if (vc < (outside ? vr : v[worst])) {
            p[worst] = contracted;
            v[worst] = vc;
            continue;
        }
        // Shrink everything toward the best point.
        for (std::size_t i = 0; i <= n; ++i) {
            if (i == best) {
                continue;
            }
            for (std::size_t j = 0; j < n; ++j) {
                p[i][j] = p[best][j] + 0.5 * (p[i][j] - p[best][j]);
            }
            v[i] = safe(f, p[i]);
            ++evaluations;
        }
    }
}

}  // namespace

Minimum nelder_mead(const Function& f, std::vector<double> start, std::vector<double> step,
                    const Options& options) {
    if (start.empty() || step.size() != start.size()) {
        throw std::invalid_argument("a simplex needs a start and a step for each parameter");
    }
    int evaluations = 0;
    Minimum best = simplex(f, std::move(start), step, options, evaluations);
    for (int r = 0; r < options.restarts && evaluations < options.max_evaluations; ++r) {
        // Restart with steps scaled to where the search ended, so a collapsed simplex reopens.
        std::vector<double> s(step.size());
        for (std::size_t j = 0; j < s.size(); ++j) {
            s[j] = std::fabs(best.x[j]) > 1e-8 ? 0.05 * best.x[j] : step[j];
        }
        Minimum again = simplex(f, best.x, s, options, evaluations);
        bool improved = again.value < best.value - options.tolerance * std::fabs(best.value);
        if (again.value <= best.value) {
            best = again;
        }
        if (!improved) {
            break;
        }
    }
    best.evaluations = evaluations;
    return best;
}

double brent_root(const Scalar& f, double lo, double hi, double tolerance) {
    double a = lo;
    double b = hi;
    double fa = f(a);
    double fb = f(b);
    if (fa == 0) {
        return a;
    }
    if (fb == 0) {
        return b;
    }
    if ((fa > 0) == (fb > 0)) {
        throw EstimateError("no root lies between the two ends given");
    }
    double c = a;
    double fc = fa;
    double d = b - a;
    double e = d;
    for (int i = 0; i < 200; ++i) {
        if ((fb > 0) == (fc > 0)) {
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        double tol = 2 * std::numeric_limits<double>::epsilon() * std::fabs(b) + tolerance / 2;
        double m = (c - b) / 2;
        if (std::fabs(m) <= tol || fb == 0) {
            return b;
        }
        if (std::fabs(e) >= tol && std::fabs(fa) > std::fabs(fb)) {
            double s = fb / fa;
            double p;
            double q;
            if (a == c) {
                p = 2 * m * s;
                q = 1 - s;
            } else {
                double r = fb / fc;
                double t = fa / fc;
                p = s * (2 * m * t * (t - r) - (b - a) * (r - 1));
                q = (t - 1) * (r - 1) * (s - 1);
            }
            if (p > 0) {
                q = -q;
            } else {
                p = -p;
            }
            if (2 * p < std::min(3 * m * q - std::fabs(tol * q), std::fabs(e * q))) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = m;
            }
        } else {
            d = m;
            e = m;
        }
        a = b;
        fa = fb;
        b += std::fabs(d) > tol ? d : (m > 0 ? tol : -tol);
        fb = f(b);
    }
    return b;
}

std::optional<std::pair<double, double>> bracket(const Scalar& f, double lo, double hi,
                                                 int pieces) {
    double step = (hi - lo) / pieces;
    double x0 = lo;
    double f0 = f(x0);
    for (int i = 1; i <= pieces; ++i) {
        double x1 = lo + step * i;
        double f1 = f(x1);
        if (std::isfinite(f0) && std::isfinite(f1) && (f0 <= 0) != (f1 <= 0)) {
            return std::pair{x0, x1};
        }
        x0 = x1;
        f0 = f1;
    }
    return std::nullopt;
}

std::pair<double, double> brent_min(const Scalar& f, double lo, double hi, double tolerance) {
    const double golden = 0.3819660112501051;
    double a = lo;
    double b = hi;
    double x = a + golden * (b - a);
    double w = x;
    double v = x;
    double fx = f(x);
    double fw = fx;
    double fv = fx;
    double d = 0;
    double e = 0;
    for (int i = 0; i < 500; ++i) {
        double m = (a + b) / 2;
        double tol = tolerance * std::fabs(x) + 1e-12;
        if (std::fabs(x - m) <= 2 * tol - (b - a) / 2) {
            break;
        }
        bool golden_step = true;
        if (std::fabs(e) > tol) {
            double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2 * (q - r);
            if (q > 0) {
                p = -p;
            } else {
                q = -q;
            }
            if (std::fabs(p) < std::fabs(q * e / 2) && p > q * (a - x) && p < q * (b - x)) {
                e = d;
                d = p / q;
                golden_step = false;
            }
        }
        if (golden_step) {
            e = (x < m ? b : a) - x;
            d = golden * e;
        }
        double u = x + (std::fabs(d) >= tol ? d : (d > 0 ? tol : -tol));
        double fu = f(u);
        if (fu <= fx) {
            (u < x ? b : a) = x;
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            (u < x ? a : b) = u;
            if (fu <= fw || w == x) {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u;
                fv = fu;
            }
        }
    }
    return {x, fx};
}

Matrix hessian(const Function& f, std::span<const double> x) {
    std::size_t n = x.size();
    std::vector<double> h(n);
    for (std::size_t i = 0; i < n; ++i) {
        h[i] = 1e-4 * std::max(std::fabs(x[i]), 1e-2);
    }
    std::vector<double> p(x.begin(), x.end());
    auto at = [&](std::size_t i, double di, std::size_t j, double dj) {
        p.assign(x.begin(), x.end());
        p[i] += di;
        p[j] += dj;
        return f(p);
    };
    Matrix m(n, n);
    double f0 = f(x);
    for (std::size_t i = 0; i < n; ++i) {
        double fp = at(i, h[i], i, 0);
        double fm = at(i, -h[i], i, 0);
        m(i, i) = (fp - 2 * f0 + fm) / (h[i] * h[i]);
        for (std::size_t j = 0; j < i; ++j) {
            double v = (at(i, h[i], j, h[j]) - at(i, h[i], j, -h[j]) - at(i, -h[i], j, h[j]) +
                        at(i, -h[i], j, -h[j])) /
                       (4 * h[i] * h[j]);
            m(i, j) = v;
            m(j, i) = v;
        }
    }
    return m;
}

}  // namespace ow::optimize
