#include "otolithworks/natural_mortality.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

void positive(double v, const char* what) {
    if (!(v > 0)) {
        throw InputError(std::string(what) + " must be positive");
    }
}

}  // namespace

double hoenig(double max_age) {
    positive(max_age, "the maximum age");
    return std::exp(1.46 - 1.01 * std::log(max_age));
}

double then_max_age(double max_age) {
    positive(max_age, "the maximum age");
    return 4.899 * std::pow(max_age, -0.916);
}

double then_growth(double linf, double k) {
    positive(linf, "Linf");
    positive(k, "K");
    return 4.118 * std::pow(k, 0.73) * std::pow(linf, -0.33);
}

double pauly(double linf, double k, double temperature) {
    positive(linf, "Linf");
    positive(k, "K");
    positive(temperature, "the water temperature");
    double log_m = -0.0066 - 0.279 * std::log10(linf) + 0.6543 * std::log10(k) +
                   0.4634 * std::log10(temperature);
    return std::pow(10.0, log_m);
}

double jensen(double k) {
    positive(k, "K");
    return 1.5 * k;
}

double alverson_carney(double max_age, double k) {
    positive(max_age, "the maximum age");
    positive(k, "K");
    return 3 * k / (std::exp(0.38 * max_age * k) - 1);
}

double hewitt_hoenig(double max_age) {
    positive(max_age, "the maximum age");
    return 4.22 / max_age;
}

double rikhter_efanov(double age_at_maturity) {
    positive(age_at_maturity, "the age at maturity");
    return 1.521 / std::pow(age_at_maturity, 0.72) - 0.155;
}

std::vector<MortalityEstimate> estimate_natural_mortality(const LifeHistory& life) {
    std::vector<MortalityEstimate> out;
    if (life.max_age) {
        out.push_back({"Then tmax", then_max_age(*life.max_age)});
        out.push_back({"Hoenig", hoenig(*life.max_age)});
        out.push_back({"Hewitt and Hoenig", hewitt_hoenig(*life.max_age)});
    }
    if (life.linf && life.k) {
        out.push_back({"Then growth", then_growth(*life.linf, *life.k)});
        if (life.temperature) {
            out.push_back({"Pauly", pauly(*life.linf, *life.k, *life.temperature)});
        }
    }
    if (life.k) {
        out.push_back({"Jensen", jensen(*life.k)});
        if (life.max_age) {
            out.push_back({"Alverson and Carney", alverson_carney(*life.max_age, *life.k)});
        }
    }
    if (life.age_at_maturity) {
        out.push_back({"Rikhter and Efanov", rikhter_efanov(*life.age_at_maturity)});
    }
    return out;
}

double median_m(const std::vector<MortalityEstimate>& estimates) {
    if (estimates.empty()) {
        throw EstimateError(
            "no estimate of natural mortality could be made: give a maximum "
            "age, growth parameters or an age at maturity");
    }
    std::vector<double> m;
    for (const auto& e : estimates) {
        m.push_back(e.m);
    }
    return stats::median(m);
}

double gislason(double length, double linf, double k) {
    positive(length, "the length");
    positive(linf, "Linf");
    positive(k, "K");
    return std::exp(0.55 - 1.61 * std::log(length) + 1.44 * std::log(linf) + std::log(k));
}

double charnov(double length, double linf, double k) {
    positive(length, "the length");
    positive(linf, "Linf");
    positive(k, "K");
    return k * std::pow(length / linf, -1.5);
}

double lorenzen(double weight_g) {
    positive(weight_g, "the weight");
    return 3.00 * std::pow(weight_g, -0.288);
}

std::vector<double> m_at_age(const Growth& growth, int max_age, std::optional<double> stock_m,
                             int from) {
    if (max_age < 1) {
        throw std::invalid_argument("M at age needs at least one age");
    }
    std::vector<double> m;
    for (int a = 0; a <= max_age; ++a) {
        // A fish at age 0 may be shorter than the formula allows; hold its length above zero.
        double l = std::max(growth.length(a + 0.5), 0.05 * growth.linf);
        m.push_back(charnov(l, growth.linf, growth.k));
    }
    if (stock_m) {
        if (from < 0 || from > max_age) {
            throw std::invalid_argument("the ages to scale over lie outside the range");
        }
        double mean = 0;
        for (int a = from; a <= max_age; ++a) {
            mean += m[static_cast<std::size_t>(a)];
        }
        mean /= max_age - from + 1;
        for (double& v : m) {
            v *= *stock_m / mean;
        }
    }
    return m;
}

}  // namespace ow
