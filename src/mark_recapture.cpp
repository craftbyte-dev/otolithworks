#include "otolithworks/mark_recapture.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "otolithworks/error.hpp"
#include "otolithworks/stats.hpp"

namespace ow {

namespace {

void counts(double marked, double caught, double recaptured) {
    if (marked <= 0 || caught <= 0 || recaptured < 0) {
        throw InputError(
            "a mark-recapture estimate needs fish marked and caught, and no "
            "negative recaptures");
    }
    if (recaptured > caught || recaptured > marked) {
        throw InputError("more fish were recaptured than were marked or caught");
    }
}

/// The interval on the mean of a Poisson count, from the chi-square distribution.
std::pair<double, double> poisson_interval(double count, double level) {
    double alpha = 1 - level;
    double low = count > 0 ? stats::chi_square_quantile(alpha / 2, 2 * count) / 2 : 0;
    double high = stats::chi_square_quantile(1 - alpha / 2, 2 * count + 2) / 2;
    return {low, high};
}

}  // namespace

PopulationEstimate chapman(double m, double c, double r, double level) {
    counts(m, c, r);
    PopulationEstimate e;
    e.n = (m + 1) * (c + 1) / (r + 1) - 1;
    double var = (m + 1) * (c + 1) * (m - r) * (c - r) / ((r + 1) * (r + 1) * (r + 2));
    e.se = std::sqrt(var);
    if (r >= 50) {
        double h = stats::two_sided(level) * e.se;
        e.low = e.n - h;
        e.high = e.n + h;
        e.interval = "normal";
    } else {
        auto [rl, rh] = poisson_interval(r, level);
        // More recaptures mean fewer fish: the bounds on R swap ends for N.
        e.low = (m + 1) * (c + 1) / (rh + 1) - 1;
        e.high = (m + 1) * (c + 1) / (rl + 1) - 1;
        e.interval = "Poisson";
    }
    e.low = std::max(e.low, m + c - r);
    return e;
}

PopulationEstimate bailey(double m, double c, double r, double level) {
    counts(m, c, r);
    PopulationEstimate e;
    e.n = m * (c + 1) / (r + 1);
    double var = m * m * (c + 1) * (c - r) / ((r + 1) * (r + 1) * (r + 2));
    e.se = std::sqrt(var);
    double h = stats::two_sided(level) * e.se;
    e.low = std::max(e.n - h, m);
    e.high = e.n + h;
    e.interval = "normal";
    return e;
}

namespace {

void check_census(std::span<const CensusSample> samples) {
    if (samples.size() < 2) {
        throw EstimateError("a multiple census needs at least two samples");
    }
    double at_large = 0;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& s = samples[i];
        if (s.caught < 0 || s.recaptured < 0 || s.newly_marked < 0) {
            throw InputError("sample " + std::to_string(i + 1) + " has a negative count");
        }
        if (s.recaptured > s.caught || s.recaptured > at_large) {
            throw InputError("sample " + std::to_string(i + 1) +
                             " recaptured more fish than were caught or at large");
        }
        at_large += s.newly_marked;
    }
}

}  // namespace

PopulationEstimate schnabel(std::span<const CensusSample> samples, double level) {
    check_census(samples);
    double at_large = 0;
    double sum_cm = 0;
    double sum_r = 0;
    for (const auto& s : samples) {
        sum_cm += s.caught * at_large;
        sum_r += s.recaptured;
        at_large += s.newly_marked;
    }
    if (sum_cm <= 0) {
        throw EstimateError("no sample was taken with marks at large");
    }
    PopulationEstimate e;
    e.n = sum_cm / (sum_r + 1);
    e.se = e.n / std::sqrt(sum_r + 1);
    auto [rl, rh] = poisson_interval(sum_r, level);
    e.low = sum_cm / (rh + 1);
    e.high = sum_cm / (rl + 1);
    e.interval = "Poisson";
    return e;
}

PopulationEstimate schumacher_eschmeyer(std::span<const CensusSample> samples, double level) {
    check_census(samples);
    double at_large = 0;
    double sum_cm2 = 0;
    double sum_rm = 0;
    double sum_r2c = 0;
    int used = 0;
    for (const auto& s : samples) {
        if (s.caught > 0 && at_large > 0) {
            sum_cm2 += s.caught * at_large * at_large;
            sum_rm += s.recaptured * at_large;
            sum_r2c += s.recaptured * s.recaptured / s.caught;
            ++used;
        }
        at_large += s.newly_marked;
    }
    if (used < 2 || sum_rm <= 0) {
        throw EstimateError(
            "Schumacher and Eschmeyer's regression needs recaptures in at least "
            "two samples with marks at large");
    }
    PopulationEstimate e;
    double inverse = sum_rm / sum_cm2;
    e.n = 1 / inverse;
    // The regression of R / C on M through the origin, weighted by C.
    double var = (sum_r2c - sum_rm * sum_rm / sum_cm2) / (used - 1);
    double se_inverse = std::sqrt(std::max(var, 0.0) / sum_cm2);
    double h = stats::two_sided(level, used - 1) * se_inverse;
    e.se = se_inverse / (inverse * inverse);
    e.low = 1 / (inverse + h);
    e.high = inverse > h ? 1 / (inverse - h) : std::numeric_limits<double>::infinity();
    e.interval = "normal";
    return e;
}

double second_sample_needed(double n, double marked, double accuracy, double level) {
    if (!(n > 0) || !(marked > 0) || marked >= n) {
        throw InputError("plan for a positive population and fewer marks than fish");
    }
    if (!(accuracy > 0 && accuracy < 1)) {
        throw InputError("the accuracy is a share of the population between 0 and 1");
    }
    double z = stats::two_sided(level);
    double a = z * z * n / (accuracy * accuracy);
    double left = 1 - marked / n;
    double c = a * left / (marked + a * left / n);
    return std::min(std::ceil(c), n);
}

double expected_recaptures(double n, double marked, double caught) {
    if (!(n > 0)) {
        throw InputError("a population must be positive");
    }
    return marked * caught / n;
}

}  // namespace ow
