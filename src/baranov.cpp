#include "otolithworks/baranov.hpp"

#include <cmath>
#include <stdexcept>

#include "otolithworks/error.hpp"
#include "otolithworks/optimize.hpp"
#include "otolithworks/text.hpp"

namespace ow::baranov {

namespace {

void rates(double f, double m) {
    if (!(f >= 0) || !(m >= 0)) {
        throw std::invalid_argument("mortality rates cannot be negative");
    }
}

}  // namespace

double catch_from(double n, double f, double m) {
    rates(f, m);
    double z = f + m;
    if (z == 0) {
        return 0;
    }
    return f / z * n * (1 - std::exp(-z));
}

double survivors(double n, double f, double m) {
    rates(f, m);
    return n * std::exp(-(f + m));
}

double f_for_catch(double c, double n, double m) {
    rates(0, m);
    if (c < 0 || n <= 0) {
        throw InputError("a catch and a stock must be positive to solve for F");
    }
    if (c == 0) {
        return 0;
    }
    if (c >= n) {
        throw EstimateError("a catch of " + text::format(c, 1) + " is more than the " +
                            text::format(n, 1) + " fish there were");
    }
    double hi = 1;
    while (catch_from(n, hi, m) < c) {
        hi *= 2;
        if (hi > 1e4) {
            throw EstimateError("no F takes that catch");
        }
    }
    return optimize::brent_root([&](double f) { return catch_from(n, f, m) - c; }, 0, hi, 1e-14);
}

double f_backward(double c, double n_next, double m) {
    rates(0, m);
    if (c < 0 || n_next < 0) {
        throw InputError("catches and survivors cannot be negative");
    }
    if (c == 0) {
        return 0;
    }
    if (n_next == 0) {
        throw EstimateError("no fish survived, so the F that took the catch is unbounded");
    }
    auto gap = [&](double f) {
        double z = f + m;
        double taken = z > 0 ? f / z * n_next * std::expm1(z) : 0;
        return taken - c;
    };
    double hi = 1;
    while (gap(hi) < 0) {
        hi *= 2;
        if (hi > 1e4) {
            throw EstimateError("no F leaves those survivors after that catch");
        }
    }
    return optimize::brent_root(gap, 0, hi, 1e-14);
}

double n_backward(double c, double n_next, double m) {
    double f = f_backward(c, n_next, m);
    return n_next * std::exp(f + m);
}

double n_pope(double c, double n_next, double m) {
    rates(0, m);
    return n_next * std::exp(m) + c * std::exp(m / 2);
}

double plus_group_n(double c_plus, double f_plus, double m) {
    rates(f_plus, m);
    if (f_plus == 0) {
        throw EstimateError("a plus group with no fishing gives no numbers from its catch");
    }
    double z = f_plus + m;
    return c_plus * z / (f_plus * (1 - std::exp(-z)));
}

double mean_f(std::span<const double> f, int first_age, int from, int to) {
    if (from > to || from < first_age || to - first_age >= static_cast<int>(f.size())) {
        throw InputError("the mean F ages lie outside the ages given");
    }
    double s = 0;
    for (int a = from; a <= to; ++a) {
        s += f[static_cast<std::size_t>(a - first_age)];
    }
    return s / (to - from + 1);
}

}  // namespace ow::baranov
