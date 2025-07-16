#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/age_matrix.hpp"
#include "otolithworks/consistency.hpp"
#include "otolithworks/cpue.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/json.hpp"
#include "otolithworks/survey.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

int cpue_command(Args& args, Streams& io) {
    auto factor_list = args.option("factors");
    bool delta = args.flag("delta");
    bool csv = args.flag("csv");
    bool json = args.flag("json");
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto yc = sheet.need({"year"}, "year");
    auto cc = sheet.need({"catch", "catch_kg", "landings"}, "catch");
    auto ec = sheet.need({"effort", "hours", "days", "hauls"}, "effort");
    std::vector<std::string> factors;
    std::vector<std::size_t> fc;
    if (factor_list) {
        for (auto f : text::split(*factor_list, ',')) {
            auto c = sheet.column({f});
            if (!c) {
                throw InputError("the sheet has no column called " + std::string(f));
            }
            factors.emplace_back(f);
            fc.push_back(*c);
        }
    }
    std::vector<CpueRecord> records;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        CpueRecord rec;
        rec.year = sheet.integer(r, yc);
        rec.catch_weight = sheet.number(r, cc);
        rec.effort = sheet.number(r, ec);
        for (auto c : fc) {
            rec.levels.emplace_back(sheet.cell(r, c));
        }
        records.push_back(std::move(rec));
    }
    auto idx = standardise(records, factors, delta);
    auto& out = io.out;
    if (json) {
        JsonWriter j(out);
        j.begin_object()
            .key("generator")
            .value(generator())
            .key("records")
            .value(static_cast<int>(idx.records));
        j.key("zeros").value(static_cast<int>(idx.zeros)).key("delta").value(delta);
        std::vector<double> yrs(idx.years.begin(), idx.years.end());
        j.key("years").numbers(yrs).key("nominal").numbers(idx.nominal);
        j.key("standardised").numbers(idx.standardised).key("cv").numbers(idx.cv);
        j.key("sigma").value(idx.sigma).key("r_squared").value(idx.r_squared);
        j.key("effects").begin_array();
        for (const auto& e : idx.effects) {
            j.begin_object().key("factor").value(e.factor).key("level").value(e.level);
            j.key("effect").value(e.coefficient).key("se").value(e.se).end_object();
        }
        j.end_array().end_object().finish();
        return 0;
    }
    Table t;
    t.column("year", Table::Align::left).column("nominal").column("standardised").column("cv");
    if (delta) {
        t.column("presence");
    }
    t.column("positive");
    for (std::size_t i = 0; i < idx.years.size(); ++i) {
        std::vector<std::string> row{std::to_string(idx.years[i]), text::fixed(idx.nominal[i], 3),
                                     text::fixed(idx.standardised[i], 3),
                                     text::fixed(idx.cv[i], 3)};
        if (delta) {
            row.push_back(text::fixed(idx.presence[i], 3));
        }
        row.push_back(text::fixed(idx.positive_share[i], 3));
        t.row(row);
    }
    if (csv) {
        t.print_csv(out);
        return 0;
    }
    out << "Catch rate standardised over " << idx.records << " records with a catch";
    if (!factors.empty()) {
        out << ", by year and " << *factor_list;
    }
    out << '\n';
    out << "  residual sd " << text::fixed(idx.sigma, 3) << ", r squared "
        << text::fixed(idx.r_squared, 3);
    if (idx.zeros > 0) {
        out << ", " << idx.zeros << " records caught nothing"
            << (delta ? " and are modelled by the delta model" : " and are left out");
    }
    out << "\n\n";
    t.print(out);
    if (!idx.effects.empty()) {
        out << "\neffects on log catch rate, against the first level of each factor\n";
        Table e;
        e.column("factor", Table::Align::left)
            .column("level", Table::Align::left)
            .column("effect")
            .column("se")
            .column("multiplier");
        for (const auto& f : idx.effects) {
            e.row({f.factor, f.level, text::fixed(f.coefficient, 3),
                   f.se > 0 ? text::fixed(f.se, 3) : "-", text::fixed(std::exp(f.coefficient), 3)});
        }
        e.print(out);
    }
    return 0;
}

int survey_command(Args& args, Streams& io) {
    auto strata_path = args.option("strata");
    if (!strata_path) {
        throw UsageError("give the strata and their areas with --strata");
    }
    double q = args.number("q").value_or(1);
    bool delta = args.flag("delta");
    bool csv = args.flag("csv");
    bool json = args.flag("json");
    auto allocation = args.number("allocate");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto strata = load_sheet(*strata_path, io);
    auto sn = strata.need({"stratum", "strata", "name"}, "stratum");
    auto sa = strata.need({"area", "area_km2", "km2"}, "area");
    std::map<std::string, double> areas;
    for (std::size_t r = 0; r < strata.rows(); ++r) {
        areas[std::string(strata.cell(r, sn))] = strata.number(r, sa);
    }
    auto sheet = load_sheet(files[0], io);
    auto tc = sheet.need({"stratum", "strata"}, "stratum");
    auto cc = sheet.need({"catch", "number", "numbers", "weight", "kg"}, "catch");
    auto wc = sheet.column({"swept", "swept_area", "swept_km2", "area_swept"});
    std::vector<Tow> tows;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        Tow t{std::string(sheet.cell(r, tc)), sheet.number(r, cc), std::nullopt};
        if (wc) {
            t.swept = sheet.number(r, *wc);
        }
        tows.push_back(std::move(t));
    }
    auto s = stratified_mean(tows, areas, delta);
    auto [lo, hi] = s.interval(level);
    auto& out = io.out;
    if (json) {
        JsonWriter j(out);
        j.begin_object()
            .key("generator")
            .value(generator())
            .key("tows")
            .value(static_cast<int>(tows.size()));
        j.key("delta").value(delta).key("mean").value(s.mean).key("se").value(s.se);
        j.key("df").value(s.df).key("low").value(lo).key("high").value(hi);
        if (wc) {
            j.key("total").value(s.total(q));
        }
        j.key("strata").begin_array();
        for (const auto& st : s.strata) {
            j.begin_object().key("name").value(st.name).key("area").value(st.area);
            j.key("tows").value(static_cast<int>(st.tows)).key("mean").value(st.mean);
            j.key("variance").value(st.variance).end_object();
        }
        j.end_array().end_object().finish();
        return 0;
    }
    if (csv) {
        Table c;
        c.column("stratum").column("area").column("tows").column("mean").column("variance");
        for (const auto& st : s.strata) {
            c.row({st.name, text::format(st.area, 3), std::to_string(st.tows),
                   text::fixed(st.mean, 4), text::fixed(st.variance, 4)});
        }
        c.row({"all", "", std::to_string(tows.size()), text::fixed(s.mean, 4),
               text::fixed(s.se * s.se, 4)});
        c.print_csv(out);
        return 0;
    }
    out << "Stratified survey estimate from " << tows.size() << " tows in " << s.strata.size()
        << " strata" << (delta ? ", by Pennington's delta distribution" : "") << "\n\n";
    Table t;
    t.column("stratum", Table::Align::left)
        .column("area")
        .column("tows")
        .column(wc ? "mean density" : "mean catch")
        .column("sd");
    for (const auto& st : s.strata) {
        t.row({st.name, text::format(st.area, 1), std::to_string(st.tows), text::fixed(st.mean, 3),
               text::fixed(std::sqrt(st.variance), 3)});
    }
    t.print(out);
    out << "\n  stratified mean " << text::fixed(s.mean, 3) << ", se " << text::fixed(s.se, 3)
        << ", cv " << text::fixed(100 * s.cv(), 1) << "%\n";
    out << "  " << percent(level) << " interval " << text::fixed(lo, 3) << " to "
        << text::fixed(hi, 3) << " on " << text::fixed(s.df, 1) << " effective df\n";
    if (wc) {
        out << "  swept area total " << text::fixed(s.total(q), 0);
        if (q != 1) {
            out << " at catchability " << text::format(q, 3);
        }
        out << '\n';
    }
    if (allocation) {
        int n = static_cast<int>(*allocation);
        if (n != *allocation) {
            throw UsageError("--allocate takes a whole number of tows");
        }
        auto neyman = allocate(s, n);
        auto proportional = allocate(s, n, false);
        out << "\nsharing " << n << " tows next time\n";
        Table a;
        a.column("stratum", Table::Align::left).column("by area").column("Neyman");
        for (const auto& st : s.strata) {
            a.row(
                {st.name, std::to_string(proportional[st.name]), std::to_string(neyman[st.name])});
        }
        a.print(out);
    }
    return 0;
}

int consistency_command(Args& args, Streams& io) {
    auto files = args.finish(1, 1);
    auto index = AgeMatrix::from_sheet(load_sheet(files[0], io));
    auto pairs = internal_consistency(index);
    auto& out = io.out;
    out << "Internal consistency of " << files[0] << ", " << index.first_year() << " to "
        << index.last_year() << "\n\n";
    Table t;
    t.column("ages", Table::Align::left).column("cohorts").column("r").column("slope");
    for (const auto& p : pairs) {
        t.row({std::to_string(p.age) + " to " + std::to_string(p.age + 1),
               std::to_string(p.cohorts), text::fixed(p.r, 3), text::fixed(p.slope, 3)});
    }
    t.print(out);
    try {
        double mean = mean_consistency(pairs);
        out << "\n  mean r over pairs with five or more cohorts " << text::fixed(mean, 3);
        out << (mean >= 0.7   ? ": the survey follows its cohorts well\n"
                : mean >= 0.4 ? ": the survey follows its cohorts loosely\n"
                              : ": the survey barely follows its cohorts\n");
    } catch (const EstimateError&) {
        out << "\n  too few cohorts to judge the survey as a whole\n";
    }
    return 0;
}

}  // namespace ow::cli
