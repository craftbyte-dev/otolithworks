#pragma once

#include <span>
#include <string>

namespace ow {

/// A population estimate with its interval and how the interval was found.
struct PopulationEstimate {
    double n = 0;
    double se = 0;
    double low = 0;
    double high = 0;
    /// "normal" when there were enough recaptures for it, "Poisson" otherwise.
    std::string interval;
};

/// Chapman's form of the Petersen estimate from `marked` fish released, `caught` in the second
/// sample and `recaptured` of those bearing marks: N = (M + 1)(C + 1) / (R + 1) - 1, nearly
/// unbiased once R reaches about seven. The interval is normal from 50 recaptures and from the
/// Poisson distribution of R below that. Throws ow::InputError for counts that cannot be.
PopulationEstimate chapman(double marked, double caught, double recaptured, double level = 0.95);

/// Bailey's estimate for a second sample taken with replacement, as when fish are released
/// after they are checked.
PopulationEstimate bailey(double marked, double caught, double recaptured, double level = 0.95);

/// One sample of a multiple census: the fish caught, how many of them bore marks, and how many
/// new marks were put out after it.
struct CensusSample {
    double caught = 0;
    double recaptured = 0;
    double newly_marked = 0;
};

/// Schnabel's estimate over several samples, with Chapman's adjustment and a Poisson
/// interval on the total recaptures. The marks at large before each sample are the newly
/// marked fish of the samples before it.
PopulationEstimate schnabel(std::span<const CensusSample> samples, double level = 0.95);

/// Schumacher and Eschmeyer's regression estimate over the same samples, which is less
/// biased when catchability changes from sample to sample.
PopulationEstimate schumacher_eschmeyer(std::span<const CensusSample> samples, double level = 0.95);

/// How large the second sample of a Petersen study must be for the estimate to fall within
/// `accuracy` (a share, such as 0.25) of a population of about `n` with the given confidence,
/// when `marked` fish are released first: from the normal approximation to the estimate's
/// variance, C = a (1 - M/N) / (M + a (1 - M/N) / N) with a = z^2 N / accuracy^2. Throws
/// ow::InputError for a population, accuracy or marking that cannot be.
double second_sample_needed(double n, double marked, double accuracy, double level = 0.95);

/// The marked fish expected back in a second sample: R = M C / N.
double expected_recaptures(double n, double marked, double caught);

}  // namespace ow
