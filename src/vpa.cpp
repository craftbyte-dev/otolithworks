#include "otolithworks/vpa.hpp"

#include <cmath>
#include <string>

#include "otolithworks/baranov.hpp"
#include "otolithworks/error.hpp"

namespace ow {

AgeMatrix constant_like(const AgeMatrix& shape, double value) {
    return AgeMatrix(shape.first_year(), shape.first_age(), shape.years(), shape.ages(),
                     shape.plus_group(), value);
}

std::vector<double> Vpa::fbar(int from, int to) const {
    if (from > to || !f.has(f.first_year(), from) || !f.has(f.first_year(), to)) {
        throw InputError("the F-bar ages lie outside the analysis");
    }
    std::vector<double> out;
    for (int y = f.first_year(); y <= f.last_year(); ++y) {
        double s = 0;
        for (int a = from; a <= to; ++a) {
            s += f.at(y, a);
        }
        out.push_back(s / (to - from + 1));
    }
    return out;
}

std::vector<double> Vpa::recruits() const {
    return n.age(n.first_age());
}

std::vector<double> Vpa::ssb(const AgeMatrix& weights, const AgeMatrix& maturity,
                             const AgeMatrix& m, double f_before, double m_before) const {
    if (!n.same_shape(weights) || !n.same_shape(maturity) || !n.same_shape(m)) {
        throw InputError("weights, maturity and M must cover the analysis's years and ages");
    }
    std::vector<double> out;
    for (int y = n.first_year(); y <= n.last_year(); ++y) {
        double s = 0;
        for (int a = n.first_age(); a <= n.last_age(); ++a) {
            double z = f_before * f.at(y, a) + m_before * m.at(y, a);
            s += n.at(y, a) * std::exp(-z) * maturity.at(y, a) * weights.at(y, a);
        }
        out.push_back(s);
    }
    return out;
}

std::vector<double> Vpa::biomass(const AgeMatrix& weights) const {
    return n.totals(weights);
}

namespace {

/// Numbers from a catch and the F that took it within the year.
double from_catch(double c, double f, double m) {
    if (c == 0) {
        return 0;
    }
    if (!(f > 0)) {
        throw EstimateError("a catch was taken from an age given no fishing mortality");
    }
    return c * (f + m) / (f * (1 - std::exp(-(f + m))));
}

}  // namespace

Vpa vpa(const AgeMatrix& catches, const AgeMatrix& m, const VpaOptions& o) {
    if (!catches.same_shape(m)) {
        throw InputError("natural mortality must cover the same years and ages as the catch");
    }
    if (o.terminal_f.size() != catches.ages()) {
        throw InputError("the terminal F gives " + std::to_string(o.terminal_f.size()) +
                         " ages where the catch has " + std::to_string(catches.ages()));
    }
    for (double f : o.terminal_f) {
        if (!(f > 0)) {
            throw InputError("every terminal F must be positive");
        }
    }
    if (o.oldest_from < 1 || !(o.oldest_ratio > 0)) {
        throw InputError("the oldest age needs a positive ratio over at least one younger age");
    }
    int y0 = catches.first_year();
    int yn = catches.last_year();
    int a0 = catches.first_age();
    int an = catches.last_age();
    bool plus = catches.plus_group();
    int oldest = plus ? an - 1 : an;
    if (oldest - o.oldest_from < a0) {
        throw InputError("too few ages below the oldest to set its F from them");
    }
    Vpa v{constant_like(catches, 0), constant_like(catches, 0)};

    for (int a = a0; a <= an; ++a) {
        double f = o.terminal_f[static_cast<std::size_t>(a - a0)];
        v.f.at(yn, a) = f;
        v.n.at(yn, a) = from_catch(catches.at(yn, a), f, m.at(yn, a));
    }
    for (int y = yn - 1; y >= y0; --y) {
        for (int a = a0; a < oldest; ++a) {
            double c = catches.at(y, a);
            double next = v.n.at(y + 1, a + 1);
            double mm = m.at(y, a);
            if (o.pope) {
                double n = baranov::n_pope(c, next, mm);
                v.n.at(y, a) = n;
                v.f.at(y, a) = n > 0 ? std::log(n / next) - mm : 0;
            } else {
                try {
                    v.f.at(y, a) = baranov::f_backward(c, next, mm);
                } catch (const EstimateError&) {
                    throw EstimateError("age " + std::to_string(a) + " in " + std::to_string(y) +
                                        ": the catch leaves no survivors for the next year");
                }
                v.n.at(y, a) = next * std::exp(v.f.at(y, a) + mm);
            }
        }
        double mean = 0;
        for (int a = oldest - o.oldest_from; a < oldest; ++a) {
            mean += v.f.at(y, a);
        }
        double f_old = o.oldest_ratio * mean / o.oldest_from;
        v.f.at(y, oldest) = f_old;
        v.n.at(y, oldest) = from_catch(catches.at(y, oldest), f_old, m.at(y, oldest));
        if (plus) {
            v.f.at(y, an) = f_old;
            v.n.at(y, an) = from_catch(catches.at(y, an), f_old, m.at(y, an));
        }
    }
    return v;
}

}  // namespace ow
