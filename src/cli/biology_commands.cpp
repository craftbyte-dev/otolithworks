#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/catch_curve.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/growth.hpp"
#include "otolithworks/growth_compare.hpp"
#include "otolithworks/growth_fit.hpp"
#include "otolithworks/json.hpp"
#include "otolithworks/length_weight.hpp"
#include "otolithworks/natural_mortality.hpp"
#include "otolithworks/ogive.hpp"
#include "otolithworks/stats.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

GrowthFit fit_or_explain(std::span<const double> ages, std::span<const double> lengths,
                         GrowthModel model) {
    try {
        return fit_growth(ages, lengths, model);
    } catch (const EstimateError& e) {
        throw EstimateError(to_string(model) + ": " + e.what());
    }
}

/// Reads a maturity flag the way field sheets write it: 1 or 0, yes or no, mature or
/// immature, or a stage code where I is immature and anything else is mature.
int maturity_flag(std::string_view cell, int line) {
    auto c = text::lower(text::trim(cell));
    if (c == "1" || c == "yes" || c == "y" || c == "mature" || c == "m") {
        return 1;
    }
    if (c == "0" || c == "no" || c == "n" || c == "immature" || c == "i") {
        return 0;
    }
    throw InputError("cannot read '" + std::string(cell) + "' as mature or immature", line);
}

int compare_groups(const Sheet& sheet, const std::string& by, std::size_t ac, std::size_t lc,
                   std::ostream& out) {
    auto bc = sheet.column({by});
    if (!bc) {
        throw InputError("the sheet has no column called " + by);
    }
    std::vector<GrowthGroup> groups;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto a = sheet.maybe_number(r, ac);
        auto l = sheet.maybe_number(r, lc);
        std::string name(sheet.cell(r, *bc));
        if (!a || !l || name.empty()) {
            continue;
        }
        auto it = std::find_if(groups.begin(), groups.end(),
                               [&](const GrowthGroup& g) { return g.name == name; });
        if (it == groups.end()) {
            groups.push_back({name, {}, {}});
            it = groups.end() - 1;
        }
        it->ages.push_back(*a);
        it->lengths.push_back(*l);
    }
    auto c = compare_growth(groups);
    out << "von Bertalanffy growth of " << groups[0].name << " and " << groups[1].name
        << " compared by likelihood ratio tests\n\n";
    Table fits;
    fits.column(by, Table::Align::left).column("fish").column("Linf").column("k").column("t0");
    for (std::size_t g = 0; g < 2; ++g) {
        const auto& f = c.fits[g];
        fits.row({groups[g].name, std::to_string(f.n), text::fixed(f.growth.linf, 2),
                  text::fixed(f.growth.k, 4), text::fixed(f.growth.t0, 3)});
    }
    fits.print(out);
    out << '\n';
    Table t;
    t.column("hypothesis", Table::Align::left)
        .column("rss")
        .column("chi-square")
        .column("df")
        .column("p");
    for (const auto& h : c.hypotheses) {
        t.row({h.name, text::fixed(h.rss, 1), text::fixed(h.chi_square, 2), std::to_string(h.df),
               text::fixed(h.p, 4)});
    }
    t.print(out);
    out << "\n  separate curves leave a residual sum of squares of " << text::fixed(c.rss, 1)
        << '\n';
    return 0;
}

int compare_weights(const Sheet& sheet, const std::string& by, std::size_t lc, std::size_t wc,
                    std::ostream& out) {
    auto bc = sheet.column({by});
    if (!bc) {
        throw InputError("the sheet has no column called " + by);
    }
    std::vector<WeighedGroup> groups;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto l = sheet.maybe_number(r, lc);
        auto w = sheet.maybe_number(r, wc);
        std::string name(sheet.cell(r, *bc));
        if (!l || !w || name.empty()) {
            continue;
        }
        auto it = std::find_if(groups.begin(), groups.end(),
                               [&](const WeighedGroup& g) { return g.name == name; });
        if (it == groups.end()) {
            groups.push_back({name, {}, {}});
            it = groups.end() - 1;
        }
        it->lengths.push_back(*l);
        it->weights.push_back(*w);
    }
    auto c = compare_length_weight(groups);
    out << "Length-weight relationships of " << groups.size() << " groups by " << by << "\n\n";
    Table t;
    t.column(by, Table::Align::left).column("fish").column("a").column("b").column("r squared");
    for (std::size_t g = 0; g < groups.size(); ++g) {
        const auto& f = c.fits[g];
        t.row({groups[g].name, std::to_string(f.line.n), text::significant(f.a, 4),
               text::fixed(f.b, 4), text::fixed(f.line.r_squared, 4)});
    }
    t.print(out);
    out << "\n  exponents differ: F " << text::fixed(c.f_slopes, 2) << " on " << c.df_groups
        << " df, p = " << text::fixed(c.p_slopes, 4) << '\n';
    if (c.p_slopes >= 0.05) {
        out << "  with the common exponent " << text::fixed(c.common_b, 4)
            << ", the levels differ: F " << text::fixed(c.f_levels, 2)
            << ", p = " << text::fixed(c.p_levels, 4) << '\n';
    } else {
        out << "  the exponents differ, so the groups need relationships of their own\n";
    }
    return 0;
}

}  // namespace

int growth_command(Args& args, Streams& io) {
    auto age_col = args.option("age");
    auto length_col = args.option("length");
    auto model_name = args.option("model").value_or("von bertalanffy");
    auto replicates = args.number("bootstrap");
    auto seed = args.number("seed").value_or(1);
    bool json = args.flag("json");
    auto by = args.option("by");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto ac = pick(sheet, age_col, {"age", "age_years", "ring_count", "annuli"}, "age");
    auto lc = pick(sheet, length_col, {"length", "length_cm", "length_mm", "total_length", "tl"},
                   "length");
    std::vector<double> ages;
    std::vector<double> lengths;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto a = sheet.maybe_number(r, ac);
        auto l = sheet.maybe_number(r, lc);
        if (a && l) {
            ages.push_back(*a);
            lengths.push_back(*l);
        }
    }
    auto& out = io.out;
    if (by) {
        return compare_groups(sheet, *by, ac, lc, out);
    }
    if (text::iequals(model_name, "all")) {
        Table t;
        t.column("model", Table::Align::left)
            .column("Linf")
            .column("k")
            .column("t0")
            .column("residual sd")
            .column("AIC")
            .column("delta AIC");
        std::vector<GrowthFit> fits;
        for (auto m :
             {GrowthModel::von_bertalanffy, GrowthModel::gompertz, GrowthModel::logistic}) {
            fits.push_back(fit_or_explain(ages, lengths, m));
        }
        double best = fits[0].aic();
        for (const auto& f : fits) {
            best = std::min(best, f.aic());
        }
        for (const auto& f : fits) {
            t.row({to_string(f.growth.model), text::fixed(f.growth.linf, 2),
                   text::fixed(f.growth.k, 4), text::fixed(f.growth.t0, 3), text::fixed(f.sigma, 3),
                   text::fixed(f.aic(), 2), text::fixed(f.aic() - best, 2)});
        }
        out << "Growth curves fitted to " << ages.size() << " fish\n\n";
        t.print(out);
        return 0;
    }
    auto model = parse_growth_model(model_name);
    auto fit = fit_or_explain(ages, lengths, model);
    auto ci = fit.intervals(level);
    if (json) {
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator());
        j.key("model").value(to_string(model)).key("fish").value(static_cast<int>(fit.n));
        j.key("linf").value(fit.growth.linf).key("k").value(fit.growth.k);
        j.key("t0").value(fit.growth.t0);
        j.key("se").numbers(fit.se);
        j.key("residual_sd").value(fit.sigma).key("aic").value(fit.aic());
        j.key("mean_length_at_age").begin_array();
        for (const auto& row : mean_length_at_age(ages, lengths)) {
            j.begin_object().key("age").value(row.age).key("fish").value(static_cast<int>(row.n));
            j.key("mean").value(row.mean).key("fitted").value(fit.growth.length(row.mean_age));
            j.end_object();
        }
        j.end_array().end_object().finish();
        return 0;
    }
    out << to_string(model) << " growth from " << fit.n << " fish\n\n";
    Table t;
    t.column("", Table::Align::left)
        .column("estimate")
        .column("se")
        .column(percent(level) + " low")
        .column(percent(level) + " high");
    std::array<std::string, 3> names{"Linf", "k", "t0"};
    if (model != GrowthModel::von_bertalanffy) {
        names = {"Linf", "g", "ti"};
    }
    std::array<double, 3> est{fit.growth.linf, fit.growth.k, fit.growth.t0};
    std::array<int, 3> places{2, 4, 3};
    for (std::size_t i = 0; i < 3; ++i) {
        t.row({names[i], text::fixed(est[i], places[i]), text::fixed(fit.se[i], places[i]),
               text::fixed(ci[i].first, places[i]), text::fixed(ci[i].second, places[i])});
    }
    t.print(out);
    out << "\n  residual sd " << text::fixed(fit.sigma, 3) << ", AIC " << text::fixed(fit.aic(), 2)
        << ", correlation of Linf and k " << text::fixed(fit.correlation(0, 1), 2) << '\n';
    if (model == GrowthModel::von_bertalanffy) {
        out << "  growth performance phi' "
            << text::fixed(growth_performance(fit.growth.linf, fit.growth.k), 3) << '\n';
    }
    if (replicates) {
        if (*replicates != std::floor(*replicates) || seed < 0 || seed != std::floor(seed)) {
            throw UsageError("--bootstrap and --seed take whole numbers");
        }
        auto b = bootstrap_growth(ages, lengths, model, static_cast<int>(*replicates), level,
                                  static_cast<std::uint64_t>(seed));
        out << "\nbootstrap of " << b.replicates << " resamples";
        if (b.failed > 0) {
            out << ", " << b.failed << " of which could not be fitted";
        }
        out << '\n';
        Table bt;
        bt.column("", Table::Align::left)
            .column("median")
            .column(percent(level) + " low")
            .column(percent(level) + " high");
        for (std::size_t i = 0; i < 3; ++i) {
            bt.row({names[i], text::fixed(b.medians[i], places[i]),
                    text::fixed(b.intervals[i].first, places[i]),
                    text::fixed(b.intervals[i].second, places[i])});
        }
        bt.print(out);
    }
    out << "\nmean length at age\n";
    Table m;
    m.column("age").column("fish").column("mean").column("sd").column("fitted");
    for (const auto& row : mean_length_at_age(ages, lengths)) {
        m.row({std::to_string(row.age), std::to_string(row.n), text::fixed(row.mean, 1),
               row.n > 1 ? text::fixed(row.sd, 1) : "-",
               text::fixed(fit.growth.length(row.mean_age), 1)});
    }
    m.print(out);
    return 0;
}

int lw_command(Args& args, Streams& io) {
    auto length_col = args.option("length");
    auto weight_col = args.option("weight");
    double limit = args.number("outliers").value_or(3);
    auto by = args.option("by");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto lc = pick(sheet, length_col, {"length", "length_cm", "length_mm", "total_length", "tl"},
                   "length");
    auto wc = pick(sheet, weight_col, {"weight", "weight_g", "weight_kg", "wt"}, "weight");
    if (by) {
        return compare_weights(sheet, *by, lc, wc, io.out);
    }
    std::vector<double> l;
    std::vector<double> w;
    std::vector<int> lines;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto lv = sheet.maybe_number(r, lc);
        auto wv = sheet.maybe_number(r, wc);
        if (lv && wv) {
            l.push_back(*lv);
            w.push_back(*wv);
            lines.push_back(sheet.line(r));
        }
    }
    auto fit = fit_length_weight(l, w);
    auto [lo, hi] = fit.b_interval(level);
    auto [t, p] = fit.isometry_test();
    auto& out = io.out;
    out << "Length-weight relationship from " << fit.line.n << " fish\n";
    out << "  W = " << text::format(fit.a, 7) << " L^" << text::fixed(fit.b, 4) << "\n\n";
    Table table;
    table.column("", Table::Align::left)
        .column("value")
        .column(percent(level) + " low")
        .column(percent(level) + " high");
    table.row({"b", text::fixed(fit.b, 4), text::fixed(lo, 4), text::fixed(hi, 4)});
    table.row({"r squared", text::fixed(fit.line.r_squared, 4)});
    table.row({"log residual sd", text::fixed(fit.line.sigma, 4)});
    table.row({"bias correction", text::fixed(fit.correction(), 4)});
    table.print(out);
    out << "\n  growth is " << to_string(allometry(fit)) << " (t = " << text::fixed(t, 2)
        << ", p = " << text::fixed(p, 3) << " against b = 3)\n";
    auto bad = outliers(fit, l, w, limit);
    if (!bad.empty()) {
        out << "\nfish more than " << text::format(limit, 2) << " standard errors from the fit:\n";
        for (auto i : bad) {
            out << "  line " << lines[i] << ": length " << text::format(l[i], 2) << ", weight "
                << text::format(w[i], 3) << ", expected " << text::format(fit.weight(l[i]), 3)
                << '\n';
        }
    }
    return 0;
}

int maturity_command(Args& args, Streams& io) {
    bool by_age = args.flag("age");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto xc =
        by_age ? sheet.need({"age"}, "age")
               : sheet.need({"length", "length_cm", "length_mm", "total_length", "tl"}, "length");
    auto mc = sheet.need({"mature", "maturity", "mat"}, "maturity");
    auto total = sheet.column({"total", "examined", "fish_total"});
    Ogive o;
    double fish = 0;
    if (total) {
        std::vector<double> x;
        std::vector<double> y;
        std::vector<double> n;
        for (std::size_t r = 0; r < sheet.rows(); ++r) {
            x.push_back(sheet.number(r, xc));
            y.push_back(sheet.number(r, mc));
            n.push_back(sheet.number(r, *total));
            fish += n.back();
        }
        o = fit_ogive(x, y, n);
    } else {
        std::vector<double> x;
        std::vector<int> m;
        for (std::size_t r = 0; r < sheet.rows(); ++r) {
            if (sheet.cell(r, mc).empty()) {
                continue;
            }
            x.push_back(sheet.number(r, xc));
            m.push_back(maturity_flag(sheet.cell(r, mc), sheet.line(r)));
        }
        o = fit_ogive(x, m);
        fish = static_cast<double>(x.size());
    }
    auto [lo, hi] = o.x50_interval(level);
    std::string x = by_age ? "A" : "L";
    auto& out = io.out;
    out << "Maturity ogive from " << text::format(fish, 0) << " fish at " << o.groups << " "
        << (by_age ? "ages" : "lengths") << "\n\n";
    out << "  logit(p) = " << text::fixed(o.a, 4) << " + " << text::fixed(o.b, 4) << " "
        << (by_age ? "age" : "length") << '\n';
    out << "  " << x << "50 " << text::fixed(o.x50(), 2) << " (se " << text::fixed(o.se_x50(), 2)
        << ", " << percent(level) << " " << text::fixed(lo, 2) << " to " << text::fixed(hi, 2)
        << ")\n";
    out << "  " << x << "25 " << text::fixed(o.x_at(0.25), 2) << ", " << x << "75 "
        << text::fixed(o.x_at(0.75), 2) << ", " << x << "95 " << text::fixed(o.x95(), 2) << '\n';
    out << "  deviance " << text::fixed(o.deviance, 2) << " on " << o.groups - 2 << " df\n";
    return 0;
}

int mortality_command(Args& args, Streams& io) {
    LifeHistory life;
    if (auto path = args.option("stock")) {
        auto st = read_stock(*path);
        life.linf = st.linf_cm();
        life.k = st.biology.growth.k;
        life.max_age = st.max_age;
    }
    if (auto v = args.number("max-age")) {
        life.max_age = v;
    }
    if (auto v = args.number("linf")) {
        life.linf = v;
    }
    if (auto v = args.number("k")) {
        life.k = v;
    }
    life.temperature = args.number("temperature");
    life.age_at_maturity = args.number("maturity-age");
    args.finish(0, 0);
    auto estimates = estimate_natural_mortality(life);
    if (estimates.empty()) {
        throw UsageError("give --max-age, --linf and --k, --k or --maturity-age");
    }
    Table t;
    t.column("method", Table::Align::left).column("M a year").column("annual loss");
    for (const auto& e : estimates) {
        t.row({e.method, text::fixed(e.m, 3), text::fixed(100 * (1 - std::exp(-e.m)), 1) + "%"});
    }
    io.out << "Natural mortality from life history\n\n";
    t.print(io.out);
    io.out << "\n  median of " << estimates.size()
           << " estimates: M = " << text::fixed(median_m(estimates), 3) << '\n';
    return 0;
}

int catchcurve_command(Args& args, Streams& io) {
    auto first = args.number("first");
    auto last = args.number("last");
    auto m = args.number("m");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto ac = sheet.need({"age"}, "age");
    auto cc = sheet.need({"catch", "number", "numbers", "count", "n"}, "catch");
    std::vector<int> ages;
    std::vector<double> catches;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        ages.push_back(sheet.integer(r, ac));
        catches.push_back(sheet.maybe_number(r, cc).value_or(0));
    }
    auto whole = [](std::optional<double> v) -> std::optional<int> {
        if (!v) {
            return std::nullopt;
        }
        if (*v != std::floor(*v)) {
            throw UsageError("ages on the limb are whole years");
        }
        return static_cast<int>(*v);
    };
    auto limb = descending_limb(ages, catches, whole(first), whole(last));
    auto plain = catch_curve(ages, catches, limb);
    auto weighted = catch_curve(ages, catches, limb, true);
    auto cr = chapman_robson(ages, catches, limb);
    auto& out = io.out;
    out << "Catch curve over ages " << limb.first << " to " << limb.last << "\n\n";
    Table t;
    t.column("method", Table::Align::left)
        .column("Z")
        .column("se")
        .column(percent(level) + " low")
        .column(percent(level) + " high");
    if (m) {
        t.column("F");
    }
    auto row = [&](const std::string& name, double z, double se, double lo, double hi) {
        std::vector<std::string> cells{name, text::fixed(z, 3), text::fixed(se, 3),
                                       text::fixed(lo, 3), text::fixed(hi, 3)};
        if (m) {
            cells.push_back(text::fixed(z - *m, 3));
        }
        t.row(cells);
    };
    auto [plo, phi] = plain.interval(level);
    auto [wlo, whi] = weighted.interval(level);
    double h = stats::two_sided(level) * cr.se_z;
    row("regression", plain.z, plain.se_z, plo, phi);
    row("weighted regression", weighted.z, weighted.se_z, wlo, whi);
    row("Chapman-Robson", cr.z, cr.se_z, cr.z - h, cr.z + h);
    t.print(out);
    out << "\n  " << text::format(cr.fish, 1) << " fish on the limb; survival "
        << text::fixed(cr.survival, 3) << " a year";
    if (cr.c_hat > 1) {
        out << "; the catch is overdispersed, c-hat " << text::fixed(cr.c_hat, 2);
    }
    out << '\n';
    if (m) {
        out << "  F is Z less M = " << text::format(*m, 3) << '\n';
    }
    return 0;
}

}  // namespace ow::cli
