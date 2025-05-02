#include "otolithworks/retrospective.hpp"

#include <stdexcept>
#include <string>

#include "otolithworks/error.hpp"

namespace ow {

AgeMatrix through(const AgeMatrix& m, int last_year) {
    if (m.last_year() <= last_year) {
        return m;
    }
    if (m.first_year() > last_year) {
        throw InputError("the matrix starts after " + std::to_string(last_year));
    }
    return m.without_last(m.last_year() - last_year);
}

double mohns_rho(const std::vector<std::vector<double>>& series) {
    if (series.size() < 2) {
        return 0;
    }
    const auto& full = series.front();
    double total = 0;
    for (std::size_t p = 1; p < series.size(); ++p) {
        const auto& peel = series[p];
        if (peel.empty() || peel.size() > full.size()) {
            throw std::invalid_argument("each peel must be shorter than the full series");
        }
        double estimate = peel.back();
        double reference = full[peel.size() - 1];
        if (reference == 0) {
            throw EstimateError("Mohn's rho is undefined where the full run's estimate is zero");
        }
        total += (estimate - reference) / reference;
    }
    return total / static_cast<double>(series.size() - 1);
}

Retrospective retrospective(const AgeMatrix& catches, const AgeMatrix& m,
                            const std::vector<AbundanceIndex>& indices,
                            const TuningOptions& options, const Biomass& b, int peels) {
    if (peels < 0) {
        throw InputError("the number of peels cannot be negative");
    }
    if (static_cast<int>(catches.years()) - peels < 3) {
        throw InputError("a retrospective of " + std::to_string(peels) +
                         " peels leaves fewer than three years");
    }
    Retrospective r;
    std::vector<std::vector<double>> ssb;
    std::vector<std::vector<double>> fbar;
    std::vector<std::vector<double>> rec;
    for (int p = 0; p <= peels; ++p) {
        int last = catches.last_year() - p;
        std::vector<AbundanceIndex> cut;
        for (const auto& idx : indices) {
            if (idx.values.first_year() <= last) {
                cut.push_back({idx.name, through(idx.values, last), idx.timing});
            }
        }
        auto c = through(catches, last);
        auto mm = through(m, last);
        auto tuned = tune(c, mm, cut, options);
        Peel peel;
        peel.last_year = last;
        peel.ssb = tuned.vpa.ssb(through(b.stock_weights, last), through(b.maturity, last), mm,
                                 b.f_before_spawning, b.m_before_spawning);
        peel.fbar = tuned.vpa.fbar(b.fbar_from, b.fbar_to);
        peel.recruits = tuned.vpa.recruits();
        ssb.push_back(peel.ssb);
        fbar.push_back(peel.fbar);
        rec.push_back(peel.recruits);
        r.peels.push_back(std::move(peel));
    }
    r.rho_ssb = mohns_rho(ssb);
    r.rho_fbar = mohns_rho(fbar);
    r.rho_recruits = mohns_rho(rec);
    return r;
}

}  // namespace ow
