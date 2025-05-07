#include "otolithworks/production.hpp"

#include <algorithm>
#include <cmath>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

Production parse_production(std::string_view name) {
    auto n = text::lower(text::trim(name));
    for (char& c : n) {
        if (c == ' ' || c == '_') {
            c = '-';
        }
    }
    if (n == "schaefer" || n == "logistic") {
        return Production::schaefer;
    }
    if (n == "fox" || n == "gompertz-fox") {
        return Production::fox;
    }
    if (n == "pella-tomlinson" || n == "pt" || n == "generalised" || n == "generalized") {
        return Production::pella_tomlinson;
    }
    throw InputError("unknown production model: " + std::string(name) +
                     " (schaefer, fox or pella-tomlinson)");
}

std::string to_string(Production p) {
    switch (p) {
        case Production::schaefer:
            return "Schaefer";
        case Production::fox:
            return "Fox";
        case Production::pella_tomlinson:
            return "Pella-Tomlinson";
    }
    return "";
}

double ProductionModel::surplus(double b) const {
    if (b <= 0) {
        return 0;
    }
    switch (model) {
        case Production::schaefer:
            return r * b * (1 - b / k);
        case Production::fox:
            return r * b * std::log(k / b);
        case Production::pella_tomlinson:
            return r / p * b * (1 - std::pow(b / k, p));
    }
    return 0;
}

double ProductionModel::b_msy() const {
    switch (model) {
        case Production::schaefer:
            return k / 2;
        case Production::fox:
            return k / std::exp(1.0);
        case Production::pella_tomlinson:
            return k * std::pow(1 + p, -1 / p);
    }
    return 0;
}

double ProductionModel::f_msy() const {
    switch (model) {
        case Production::schaefer:
            return r / 2;
        case Production::fox:
            return r;
        case Production::pella_tomlinson:
            return r / (1 + p);
    }
    return 0;
}

double ProductionModel::msy() const {
    return f_msy() * b_msy();
}

std::vector<double> ProductionModel::project(double b1, std::span<const double> catches,
                                             int* crashed) const {
    if (!(r > 0) || !(k > 0) || (model == Production::pella_tomlinson && !(p > 0))) {
        throw InputError("a production model needs positive r and K, and a positive shape");
    }
    // A floor of a millionth of K keeps the logarithms of the fits finite.
    double floor = 1e-6 * k;
    std::vector<double> b{std::max(b1, floor)};
    int crashes = 0;
    for (double c : catches) {
        if (c < 0) {
            throw InputError("a catch cannot be negative");
        }
        double next = b.back() + surplus(b.back()) - c;
        if (next < floor) {
            next = floor;
            ++crashes;
        }
        b.push_back(next);
    }
    if (crashed) {
        *crashed = crashes;
    }
    return b;
}

}  // namespace ow
