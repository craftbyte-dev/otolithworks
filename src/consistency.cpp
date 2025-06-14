#include "otolithworks/consistency.hpp"

#include <cmath>

#include "otolithworks/error.hpp"
#include "otolithworks/regression.hpp"

namespace ow {

std::vector<AgePair> internal_consistency(const AgeMatrix& index) {
    std::vector<AgePair> out;
    // The plus group gathers several cohorts, so it pairs with nothing.
    int last = index.plus_group() ? index.last_age() - 1 : index.last_age();
    for (int a = index.first_age(); a < last; ++a) {
        std::vector<double> x;
        std::vector<double> y;
        for (int yr = index.first_year(); yr < index.last_year(); ++yr) {
            double now = index.at(yr, a);
            double next = index.at(yr + 1, a + 1);
            if (now > 0 && next > 0) {
                x.push_back(std::log(now));
                y.push_back(std::log(next));
            }
        }
        if (x.size() < 3) {
            continue;
        }
        AgePair p;
        p.age = a;
        p.cohorts = x.size();
        try {
            p.r = correlation(x, y);
            p.slope = fit_line(x, y).slope;
        } catch (const EstimateError&) {
            continue;
        }
        out.push_back(p);
    }
    if (out.empty()) {
        throw EstimateError("no pair of ages follows three cohorts with positive indices");
    }
    return out;
}

double mean_consistency(const std::vector<AgePair>& pairs, std::size_t min_cohorts) {
    double sum = 0;
    int n = 0;
    for (const auto& p : pairs) {
        if (p.cohorts >= min_cohorts) {
            sum += p.r;
            ++n;
        }
    }
    if (n == 0) {
        throw EstimateError("no pair of ages has enough cohorts to judge the survey by");
    }
    return sum / n;
}

}  // namespace ow
