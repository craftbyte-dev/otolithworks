// Fits a growth curve and a length weight relationship through the installed library and
// checks the answers, so a package that installs but cannot be used fails CI.

#include <cmath>
#include <cstdio>
#include <vector>

#include "otolithworks/growth_fit.hpp"
#include "otolithworks/length_weight.hpp"
#include "otolithworks/version.hpp"

int main() {
    ow::Growth truth{ow::GrowthModel::von_bertalanffy, 55, 0.3, -0.4};
    std::vector<double> ages;
    std::vector<double> lengths;
    std::vector<double> weights;
    for (int a = 1; a <= 10; ++a) {
        for (double e : {-1.0, 0.0, 1.0}) {
            ages.push_back(a);
            lengths.push_back(truth.length(a) + e);
            weights.push_back(0.007 * std::pow(lengths.back(), 3.05));
        }
    }
    auto fit = ow::fit_growth(ages, lengths);
    auto lw = ow::fit_length_weight(lengths, weights);
    std::printf("otolithworks %s: Linf %.2f, k %.3f, b %.3f\n", ow::version, fit.growth.linf,
                fit.growth.k, lw.b);
    bool ok = std::fabs(fit.growth.linf - 55) < 2 && std::fabs(lw.b - 3.05) < 1e-6;
    return ok ? 0 : 1;
}
