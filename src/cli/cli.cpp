#include "otolithworks/cli.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <string_view>

#include "args.hpp"
#include "otolithworks/age_length_key.hpp"
#include "otolithworks/age_matrix.hpp"
#include "otolithworks/age_reading.hpp"
#include "otolithworks/back_calculation.hpp"
#include "otolithworks/catch_curve.hpp"
#include "otolithworks/cpue.hpp"
#include "otolithworks/depletion.hpp"
#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/growth_fit.hpp"
#include "otolithworks/length_based.hpp"
#include "otolithworks/length_frequency.hpp"
#include "otolithworks/length_weight.hpp"
#include "otolithworks/mark_recapture.hpp"
#include "otolithworks/natural_mortality.hpp"
#include "otolithworks/ogive.hpp"
#include "otolithworks/per_recruit.hpp"
#include "otolithworks/production_fit.hpp"
#include "otolithworks/projection.hpp"
#include "otolithworks/recruitment.hpp"
#include "otolithworks/retrospective.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/simulate.hpp"
#include "otolithworks/stats.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/survey.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"
#include "otolithworks/tuning.hpp"
#include "otolithworks/units.hpp"
#include "otolithworks/version.hpp"
#include "otolithworks/vpa.hpp"

namespace ow::cli {

namespace {

struct Streams {
    std::istream& in;
    std::ostream& out;
};

struct Command {
    std::string_view name;
    std::string_view summary;
    std::string_view usage;
    std::string_view details;
    int (*run)(Args&, Streams&);
};

Sheet load_sheet(const std::string& path, Streams& io) {
    if (path == "-") {
        std::string s{std::istreambuf_iterator<char>(io.in), std::istreambuf_iterator<char>()};
        return Sheet::parse(s);
    }
    return Sheet::read(path);
}

/// The column a command reads: the one named on the command line, or the first of the usual
/// names the sheet has.
std::size_t pick(const Sheet& s, const std::optional<std::string>& named,
                 std::initializer_list<std::string_view> usual, std::string_view what) {
    if (named) {
        auto c = s.column({*named});
        if (!c) {
            throw InputError("the sheet has no column called " + *named);
        }
        return *c;
    }
    return s.need(usual, what);
}

double level_of(Args& args) {
    double level = args.number("level").value_or(0.95);
    if (!(level > 0 && level < 1)) {
        throw UsageError("--level is a confidence level between 0 and 1, such as 0.95");
    }
    return level;
}

std::string percent(double level) {
    return text::format(100 * level, 1) + "%";
}

int lw_command(Args& args, Streams& io) {
    auto length_col = args.option("length");
    auto weight_col = args.option("weight");
    double limit = args.number("outliers").value_or(3);
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto lc = pick(sheet, length_col, {"length", "length_cm", "length_mm", "total_length", "tl"},
                   "length");
    auto wc = pick(sheet, weight_col, {"weight", "weight_g", "weight_kg", "wt"}, "weight");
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

GrowthFit fit_or_explain(std::span<const double> ages, std::span<const double> lengths,
                         GrowthModel model) {
    try {
        return fit_growth(ages, lengths, model);
    } catch (const EstimateError& e) {
        throw EstimateError(to_string(model) + ": " + e.what());
    }
}

int growth_command(Args& args, Streams& io) {
    auto age_col = args.option("age");
    auto length_col = args.option("length");
    auto model_name = args.option("model").value_or("von bertalanffy");
    auto replicates = args.number("bootstrap");
    auto seed = args.number("seed").value_or(1);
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

LengthClasses classes_of(Args& args) {
    double width = args.number("width").value_or(1);
    double start = args.number("start").value_or(0);
    if (!(width > 0)) {
        throw UsageError("--width must be a positive class width");
    }
    return {start, width};
}

/// The lengths of a sample sheet and, when it has a column of numbers, how many fish each row
/// stands for.
void sample_lengths(const Sheet& sheet, const std::optional<std::string>& number_col,
                    std::vector<double>& lengths, std::vector<double>& numbers) {
    auto lc = sheet.need({"length", "length_cm", "length_mm", "total_length", "tl"}, "length");
    std::optional<std::size_t> nc;
    if (number_col) {
        nc = sheet.column({*number_col});
        if (!nc) {
            throw InputError("the sheet has no column called " + *number_col);
        }
    } else {
        nc = sheet.column({"number", "count", "numbers", "frequency", "n"});
    }
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto l = sheet.maybe_number(r, lc);
        if (!l) {
            continue;
        }
        double n = nc ? sheet.maybe_number(r, *nc).value_or(0) : 1;
        if (n < 0) {
            throw InputError("a number of fish cannot be negative", sheet.line(r));
        }
        lengths.push_back(*l);
        numbers.push_back(n);
    }
}

int alk_command(Args& args, Streams& io) {
    auto classes = classes_of(args);
    bool fill = args.flag("fill");
    bool show_key = args.flag("key");
    auto number_col = args.option("number");
    auto files = args.finish(2, 2);
    auto aged = load_sheet(files[0], io);
    auto ac = aged.need({"age", "age_years", "ring_count", "annuli"}, "age");
    auto lc = aged.need({"length", "length_cm", "length_mm", "total_length", "tl"}, "length");
    std::vector<double> al;
    std::vector<int> aa;
    for (std::size_t r = 0; r < aged.rows(); ++r) {
        auto l = aged.maybe_number(r, lc);
        if (!l || aged.cell(r, ac).empty()) {
            continue;
        }
        al.push_back(*l);
        aa.push_back(aged.integer(r, ac));
    }
    auto key = AgeLengthKey::build(al, aa, classes);
    auto sample = load_sheet(files[1], io);
    std::vector<double> lengths;
    std::vector<double> numbers;
    sample_lengths(sample, number_col, lengths, numbers);
    auto comp = key.apply(lengths, numbers, fill ? Gaps::nearest : Gaps::leave);
    auto& out = io.out;
    out << "Age-length key from " << al.size() << " aged fish in " << key.class_count()
        << " length classes of " << text::format(classes.width, 2) << "\n";
    if (show_key) {
        out << '\n';
        Table k;
        k.column("length", Table::Align::left).column("aged");
        for (int a = key.min_age(); a <= key.max_age(); ++a) {
            k.column(std::to_string(a));
        }
        for (int i = key.first_class(); i < key.first_class() + key.class_count(); ++i) {
            std::vector<std::string> row{text::format(classes.lower(i), 2),
                                         text::format(key.aged(i), 0)};
            for (int a = key.min_age(); a <= key.max_age(); ++a) {
                double p = key.proportion(i, a);
                row.push_back(p > 0 ? text::fixed(p, 2) : "");
            }
            k.row(row);
        }
        k.print(out);
    }
    out << "\nage composition of " << text::format(comp.total() + comp.unaged, 1) << " fish\n";
    Table t;
    t.column("age").column("numbers").column("proportion").column("se");
    for (std::size_t i = 0; i < comp.numbers.size(); ++i) {
        t.row({std::to_string(comp.min_age + static_cast<int>(i)), text::fixed(comp.numbers[i], 1),
               text::fixed(comp.proportions[i], 4), text::fixed(comp.se[i], 4)});
    }
    t.print(out);
    if (comp.unaged > 0) {
        out << "\n"
            << text::format(comp.unaged, 1) << " fish are in length classes with no aged fish:";
        for (double g : comp.gaps) {
            out << ' ' << text::format(g, 2);
        }
        out << "\nage more fish there, or use --fill to borrow the nearest class's ages\n";
    }
    return 0;
}

int lengths_command(Args& args, Streams& io) {
    auto classes = classes_of(args);
    auto number_col = args.option("number");
    auto mls = args.number("mls");
    auto window = args.number("smooth").value_or(3);
    auto files = args.finish(1, 1);
    if (window != std::floor(window) || window < 1 || static_cast<int>(window) % 2 == 0) {
        throw UsageError("--smooth takes an odd number of classes, such as 3");
    }
    auto sheet = load_sheet(files[0], io);
    std::vector<double> lengths;
    std::vector<double> numbers;
    sample_lengths(sheet, number_col, lengths, numbers);
    auto f = LengthFrequency::tally(lengths, classes, numbers);
    auto& out = io.out;
    out << "Length frequency of " << text::format(f.total(), 1) << " fish\n\n";
    Table t;
    t.column("length", Table::Align::left).column("fish").column("percent").column("cumulative");
    double running = 0;
    for (int i = f.first(); i <= f.last(); ++i) {
        running += f.at(i);
        t.row({text::format(classes.lower(i), 2), text::format(f.at(i), 1),
               text::fixed(100 * f.at(i) / f.total(), 1),
               text::fixed(100 * running / f.total(), 1)});
    }
    t.print(out);
    out << "\n  mean " << text::fixed(f.mean(), 2);
    if (f.total() > 1) {
        out << ", sd " << text::fixed(f.sd(), 2);
    }
    out << ", median " << text::fixed(f.quantile(0.5), 2) << ", 5% to 95% "
        << text::fixed(f.quantile(0.05), 2) << " to " << text::fixed(f.quantile(0.95), 2) << '\n';
    auto modes = f.modes(static_cast<int>(window));
    out << "  modes at";
    for (double m : modes) {
        out << ' ' << text::format(m, 2);
    }
    out << '\n';
    if (mls) {
        out << "  " << text::fixed(100 * f.share_above(*mls), 1) << "% at or above "
            << text::format(*mls, 2) << '\n';
    }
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

/// The columns of a sheet whose names start with `prefix`, in order, or those named in a
/// comma separated list.
std::vector<std::size_t> columns_like(const Sheet& sheet, const std::optional<std::string>& named,
                                      std::string_view prefix) {
    std::vector<std::size_t> out;
    if (named) {
        for (auto n : text::split(*named, ',')) {
            auto c = sheet.column({n});
            if (!c) {
                throw InputError("the sheet has no column called " + std::string(n));
            }
            out.push_back(*c);
        }
        return out;
    }
    for (std::size_t i = 0; i < sheet.header().size(); ++i) {
        if (text::istarts_with(column_key(sheet.header()[i]), prefix)) {
            out.push_back(i);
        }
    }
    return out;
}

int precision_command(Args& args, Streams& io) {
    auto named = args.option("readers");
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto cols = columns_like(sheet, named, "reader");
    if (cols.size() < 2) {
        throw InputError("the sheet needs two or more reader columns (reader_1, reader_2 ...)");
    }
    Readings readings;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        std::vector<int> fish;
        for (auto c : cols) {
            if (!sheet.cell(r, c).empty()) {
                fish.push_back(sheet.integer(r, c));
            }
        }
        // An otolith one reader could not age is left out rather than counted as a disagreement.
        if (fish.size() == cols.size()) {
            readings.push_back(fish);
        }
    }
    auto p = precision(readings);
    auto& out = io.out;
    out << "Age reading precision over " << p.fish << " otoliths read by " << cols.size()
        << " readers\n\n";
    out << "  exact agreement   " << text::fixed(100 * p.exact, 1) << "%\n";
    out << "  within one year   " << text::fixed(100 * p.within_one, 1) << "%\n";
    out << "  APE               " << text::fixed(p.ape, 2) << "%\n";
    out << "  CV                " << text::fixed(p.cv, 2) << "%\n";
    std::vector<int> one;
    std::vector<int> two;
    for (const auto& f : readings) {
        one.push_back(f[0]);
        two.push_back(f[1]);
    }
    const auto& h = sheet.header();
    out << "\nage bias of " << h[cols[1]] << " against " << h[cols[0]] << "\n";
    Table t;
    t.column(h[cols[0]]).column("otoliths").column("mean " + h[cols[1]]).column("se").column("p");
    for (const auto& row : bias_table(one, two)) {
        t.row({std::to_string(row.age), std::to_string(row.n), text::fixed(row.mean, 2),
               row.n > 1 ? text::fixed(row.se, 2) : "-", text::fixed(row.p, 3)});
    }
    t.print(out);
    auto b = bowker(one, two);
    auto e = evans_hoenig(one, two);
    out << "\n  Bowker's test        chi-square " << text::fixed(b.chi_square, 2) << " on " << b.df
        << " df, p = " << text::fixed(b.p, 4) << '\n';
    out << "  Evans and Hoenig's   chi-square " << text::fixed(e.chi_square, 2) << " on " << e.df
        << " df, p = " << text::fixed(e.p, 4) << '\n';
    return 0;
}

int backcalc_command(Args& args, Streams& io) {
    auto method = parse_back_calculation(args.option("method").value_or("fraser-lee"));
    Hatching hatching;
    hatching.length = args.number("hatch-length").value_or(0);
    hatching.radius = args.number("hatch-radius").value_or(0);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto lc = sheet.need({"length", "length_cm", "length_mm", "total_length", "tl"}, "length");
    auto rc = sheet.need({"radius", "otolith_radius", "edge"}, "otolith radius");
    auto annuli = columns_like(sheet, std::nullopt, "annulus");
    if (annuli.empty()) {
        // Columns named r1, r2 ... as many readers' software writes them.
        for (std::size_t i = 0; i < sheet.header().size(); ++i) {
            auto k = column_key(sheet.header()[i]);
            if (k.size() > 1 && k[0] == 'r' && text::integer(k.substr(1))) {
                annuli.push_back(i);
            }
        }
    }
    std::vector<OtolithFish> fish;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        OtolithFish f;
        f.length = sheet.number(r, lc);
        f.radius = sheet.number(r, rc);
        for (auto c : annuli) {
            if (auto v = sheet.maybe_number(r, c)) {
                f.annuli.push_back(*v);
            }
        }
        fish.push_back(std::move(f));
    }
    auto rel = relate(fish);
    auto table = back_calculation_table(fish, method, rel, hatching);
    auto& out = io.out;
    out << to_string(method) << " back-calculation of " << fish.size() << " fish\n";
    out << "  length = " << text::fixed(rel.length_on_radius.intercept, 3) << " + "
        << text::fixed(rel.length_on_radius.slope, 3) << " radius, r squared "
        << text::fixed(rel.length_on_radius.r_squared, 3) << "\n\n";
    std::size_t widest = 0;
    for (const auto& row : table) {
        widest = std::max(widest, row.means.size());
    }
    Table t;
    t.column("age").column("fish");
    for (std::size_t i = 1; i <= widest; ++i) {
        t.column("L" + std::to_string(i));
    }
    for (const auto& row : table) {
        std::vector<std::string> cells{std::to_string(row.age), std::to_string(row.fish)};
        for (double m : row.means) {
            cells.push_back(text::fixed(m, 1));
        }
        t.row(cells);
    }
    t.print(out);
    if (shows_lee(table)) {
        out << "\n  lengths at the first annulus fall with age at capture: Lee's phenomenon\n";
    }
    return 0;
}

void warn_unused(const Stock& st, std::ostream& out) {
    for (const auto& u : st.unused) {
        out << "warning: the stock file's " << u << " is not a setting otolithworks reads\n";
    }
}

void print_schedule(const AgeSchedule& s, std::ostream& out) {
    Table t;
    t.column("age")
        .column("catch wt")
        .column("stock wt")
        .column("maturity")
        .column("selectivity")
        .column("M");
    for (std::size_t i = 0; i < s.size(); ++i) {
        int age = s.first_age + static_cast<int>(i);
        bool plus = s.plus_group && i + 1 == s.size();
        t.row({std::to_string(age) + (plus ? "+" : ""), text::fixed(s.catch_weight[i], 1),
               text::fixed(s.stock_weight[i], 1), text::fixed(s.maturity[i], 3),
               text::fixed(s.selectivity[i], 3), text::fixed(s.m[i], 3)});
    }
    t.print(out);
}

int ypr_command(Args& args, Streams& io) {
    double top = args.number("fmax").value_or(2);
    double step = args.number("step").value_or(0.1);
    bool show = args.flag("schedule");
    auto files = args.finish(1, 1);
    if (!(top > 0) || !(step > 0)) {
        throw UsageError("--fmax and --step must be positive");
    }
    auto st = read_stock(files[0]);
    auto& out = io.out;
    warn_unused(st, out);
    const auto& s = st.schedule;
    out << "Per recruit analysis of " << st.name << "\n";
    if (show) {
        out << '\n';
        print_schedule(s, out);
    }
    out << '\n';
    Table t;
    t.column("F").column("yield/R").column("catch/R").column("SSB/R").column("SPR");
    int steps = static_cast<int>(std::floor(top / step + 1e-9));
    for (int i = 0; i <= steps; ++i) {
        auto r = per_recruit(s, step * i);
        t.row({text::fixed(r.f, 2), text::fixed(r.yield, 2), text::fixed(r.catch_numbers, 4),
               text::fixed(r.ssb, 1), text::fixed(r.spr, 3)});
    }
    t.print(out);
    out << "\nreference points\n";
    Table ref;
    ref.column("", Table::Align::left).column("F").column("yield/R").column("SPR");
    auto add = [&](const std::string& name, double f) {
        auto r = per_recruit(s, f);
        ref.row({name, text::fixed(f, 3), text::fixed(r.yield, 2), text::fixed(r.spr, 3)});
    };
    if (auto fmax = f_max(s)) {
        add("Fmax", *fmax);
    } else {
        ref.row({"Fmax", "none", "", ""});
    }
    try {
        add("F0.1", f_01(s));
    } catch (const EstimateError&) {
        ref.row({"F0.1", "none", "", ""});
    }
    for (double target : {0.40, 0.35, 0.30, 0.20}) {
        std::string name = "F" + text::format(100 * target, 0) + "%";
        try {
            add(name, f_spr(s, target));
        } catch (const EstimateError&) {
            ref.row({name, "none", "", ""});
        }
    }
    ref.print(out);
    return 0;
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

int maturity_command(Args& args, Streams& io) {
    bool by_age = args.flag("age");
    double level = level_of(args);
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto xc =
        by_age ? sheet.need({"age"}, "age")
               : sheet.need({"length", "length_cm", "length_mm", "total_length", "tl"}, "length");
    auto mc = sheet.need({"mature", "maturity", "mat"}, "maturity");
    auto total = sheet.column({"fish", "total", "n", "count"});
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

int sr_command(Args& args, Streams& io) {
    auto model_name = args.option("model").value_or("all");
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto sc = sheet.need({"ssb", "spawning_stock", "spawners"}, "spawning stock");
    auto rc = sheet.need({"recruits", "recruitment", "r"}, "recruitment");
    auto yc = sheet.column({"year"});
    std::vector<double> ssb;
    std::vector<double> rec;
    std::vector<std::string> years;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        auto s = sheet.maybe_number(r, sc);
        auto n = sheet.maybe_number(r, rc);
        if (s && n) {
            ssb.push_back(*s);
            rec.push_back(*n);
            years.push_back(yc ? std::string(sheet.cell(r, *yc)) : std::to_string(r + 1));
        }
    }
    std::vector<Recruitment> models;
    if (text::iequals(model_name, "all")) {
        models = {Recruitment::beverton_holt, Recruitment::ricker, Recruitment::hockey_stick};
    } else {
        models = {parse_recruitment(model_name)};
    }
    std::vector<RecruitmentFit> fits;
    for (auto m : models) {
        fits.push_back(fit_recruitment(ssb, rec, m));
    }
    auto& out = io.out;
    out << "Stock and recruitment over " << ssb.size() << " years\n\n";
    Table t;
    t.column("model", Table::Align::left)
        .column("a")
        .column("b")
        .column("sigma")
        .column("rho")
        .column("AIC");
    for (const auto& f : fits) {
        t.row({to_string(f.relation.model), text::format(f.relation.a, 6),
               text::format(f.relation.b, 8), text::fixed(f.sigma, 3), text::fixed(f.rho, 3),
               text::fixed(f.aic(), 2)});
    }
    t.print(out);
    const auto& best = *std::min_element(
        fits.begin(), fits.end(), [](const auto& x, const auto& y) { return x.aic() < y.aic(); });
    if (fits.size() > 1) {
        out << "\n  lowest AIC: " << to_string(best.relation.model) << '\n';
    }
    if (best.relation.model == Recruitment::hockey_stick) {
        out << "  break point " << text::format(best.relation.b, 1) << ", a candidate for Blim\n";
    }
    out << "\nresiduals of the " << to_string(best.relation.model) << " fit\n";
    Table r;
    r.column("year", Table::Align::left)
        .column("ssb")
        .column("recruits")
        .column("fitted")
        .column("log residual");
    for (std::size_t i = 0; i < ssb.size(); ++i) {
        r.row({years[i], text::format(ssb[i], 1), text::format(rec[i], 1),
               text::fixed(best.relation.recruits(ssb[i]), 1), text::fixed(best.residuals[i], 3)});
    }
    r.print(out);
    return 0;
}

int msy_command(Args& args, Streams& io) {
    double cap = args.number("fcap").value_or(3);
    auto files = args.finish(1, 1);
    auto st = read_stock(files[0]);
    auto& out = io.out;
    warn_unused(st, out);
    if (!st.recruitment) {
        throw InputError("the stock file has no [recruitment] section to find MSY with");
    }
    const auto& sr = *st.recruitment;
    auto m = msy(st.schedule, sr, cap);
    double phi0 = per_recruit(st.schedule, 0).ssb;
    out << "Equilibrium yield of " << st.name << " with " << to_string(sr.model)
        << " recruitment\n\n";
    Table t;
    t.column("", Table::Align::left).column("value");
    t.row({"Fmsy", text::fixed(m.f_msy, 3)});
    t.row({"MSY t", text::fixed(st.tonnes(m.msy), 0)});
    t.row({"Bmsy t (SSB)", text::fixed(st.tonnes(m.b_msy), 0)});
    t.row({"B0 t (SSB)", text::fixed(st.tonnes(m.b0), 0)});
    t.row({"Bmsy / B0", text::fixed(m.b_msy_over_b0(), 3)});
    t.row({"SPR at Fmsy", text::fixed(per_recruit(st.schedule, m.f_msy).spr, 3)});
    t.row({"Fcrash", m.f_crash ? text::fixed(*m.f_crash, 3) : "none"});
    if (sr.model == Recruitment::beverton_holt) {
        t.row({"steepness", text::fixed(sr.steepness(phi0), 3)});
    }
    t.print(out);
    out << "\nequilibrium by F\n";
    Table e;
    e.column("F").column("recruits").column("SSB t").column("yield t");
    for (double times : {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0}) {
        double x = times * m.f_msy;
        auto q = equilibrium(st.schedule, sr, x);
        e.row({text::fixed(x, 3), text::fixed(q.recruits, 0), text::fixed(st.tonnes(q.ssb), 0),
               text::fixed(st.tonnes(q.yield), 0)});
    }
    e.print(out);
    return 0;
}

/// A matrix shaped like `shape` holding the stock schedule's value at each age in every year.
AgeMatrix by_age(const AgeMatrix& shape, const std::vector<double>& values) {
    AgeMatrix out = constant_like(shape, 0);
    for (int y = shape.first_year(); y <= shape.last_year(); ++y) {
        for (int a = shape.first_age(); a <= shape.last_age(); ++a) {
            out.at(y, a) = values[static_cast<std::size_t>(a - shape.first_age())];
        }
    }
    return out;
}

void check_ages(const Stock& st, const AgeMatrix& catches) {
    const auto& s = st.schedule;
    if (s.first_age != catches.first_age() || s.last_age() != catches.last_age() ||
        s.plus_group != catches.plus_group()) {
        throw InputError("the stock file's ages (" + std::to_string(s.first_age) + " to " +
                         std::to_string(s.last_age()) + (s.plus_group ? "+" : "") +
                         ") do not match the catch's (" + std::to_string(catches.first_age()) +
                         " to " + std::to_string(catches.last_age()) +
                         (catches.plus_group() ? "+" : "") + ")");
    }
}

/// An index given on the command line as FILE or FILE@TIMING.
AbundanceIndex index_from(const std::string& spec) {
    AbundanceIndex idx;
    std::string path = spec;
    auto at = spec.rfind('@');
    if (at != std::string::npos) {
        auto t = text::number(spec.substr(at + 1));
        if (!t) {
            throw UsageError("--index takes FILE or FILE@TIMING, not " + spec);
        }
        idx.timing = *t;
        path = spec.substr(0, at);
    }
    idx.values = AgeMatrix::read(path);
    idx.name = std::filesystem::path(path).stem().string();
    return idx;
}

/// The matrix in a file when one is named, or the schedule's values by age.
AgeMatrix matrix_or(const std::optional<std::string>& path, const AgeMatrix& shape,
                    const std::vector<double>& schedule) {
    if (!path) {
        return by_age(shape, schedule);
    }
    auto m = AgeMatrix::read(*path);
    if (!m.same_shape(shape)) {
        throw InputError(*path + " does not cover the catch's years and ages");
    }
    return m;
}

void print_matrix(const AgeMatrix& m, int places, std::ostream& out) {
    Table t;
    t.column("year", Table::Align::left);
    for (int a = m.first_age(); a <= m.last_age(); ++a) {
        t.column(std::to_string(a) + (m.plus_group() && a == m.last_age() ? "+" : ""));
    }
    for (int y = m.first_year(); y <= m.last_year(); ++y) {
        std::vector<std::string> row{std::to_string(y)};
        for (double v : m.year(y)) {
            row.push_back(text::fixed(v, places));
        }
        t.row(row);
    }
    t.print(out);
}

int vpa_command(Args& args, Streams& io) {
    auto stock_path = args.option("stock");
    if (!stock_path) {
        throw UsageError("give the stock file with --stock");
    }
    std::vector<AbundanceIndex> indices;
    while (auto spec = args.option("index")) {
        indices.push_back(index_from(*spec));
    }
    auto m_path = args.option("m");
    auto weights_path = args.option("weights");
    auto maturity_path = args.option("maturity");
    auto terminal = args.number("terminal-f");
    int peels = static_cast<int>(args.number("retro").value_or(0));
    bool pope = args.flag("pope");
    bool matrices = args.flag("matrices");
    auto files = args.finish(1, 1);
    auto st = read_stock(*stock_path);
    auto catches = AgeMatrix::read(files[0]);
    check_ages(st, catches);
    auto& out = io.out;
    warn_unused(st, out);
    auto m = matrix_or(m_path, catches, st.schedule.m);
    auto weights = matrix_or(weights_path, catches, st.schedule.stock_weight);
    auto maturity = matrix_or(maturity_path, catches, st.schedule.maturity);

    TuningOptions o;
    o.vpa.pope = pope;
    if (terminal) {
        if (!(*terminal > 0)) {
            throw UsageError("--terminal-f must be positive");
        }
        for (double s : st.schedule.selectivity) {
            o.vpa.terminal_f.push_back(std::max(*terminal * s, 1e-4));
        }
    }
    Vpa v;
    std::optional<TunedVpa> tuned;
    if (indices.empty()) {
        if (!terminal) {
            throw UsageError("give --terminal-f, or one or more --index files to tune to");
        }
        v = vpa(catches, m, o.vpa);
    } else {
        tuned = tune(catches, m, indices, o);
        v = tuned->vpa;
    }
    double fb = st.schedule.f_before_spawning;
    double mb = st.schedule.m_before_spawning;
    auto ssb = v.ssb(weights, maturity, m, fb, mb);
    auto fbar = v.fbar(st.fbar_from, st.fbar_to);
    auto rec = v.recruits();
    auto landed = catches.totals();
    auto landed_weight = catches.totals(by_age(catches, st.schedule.catch_weight));
    out << "Virtual population analysis of " << st.name << ", " << catches.first_year() << " to "
        << catches.last_year() << (pope ? " by Pope's approximation" : "") << "\n";
    if (tuned) {
        out << "  tuned to " << indices.size() << (indices.size() == 1 ? " index" : " indices")
            << " in " << tuned->iterations << " iterations"
            << (tuned->converged ? "" : ", without converging") << '\n';
    }
    out << "  numbers in " << units::to_string(st.count) << ", biomass in tonnes\n\n";
    Table t;
    t.column("year", Table::Align::left)
        .column("recruits age " + std::to_string(catches.first_age()))
        .column("SSB t")
        .column("F" + std::to_string(st.fbar_from) + "-" + std::to_string(st.fbar_to))
        .column("catch")
        .column("catch t");
    for (std::size_t i = 0; i < ssb.size(); ++i) {
        t.row({std::to_string(catches.first_year() + static_cast<int>(i)), text::fixed(rec[i], 0),
               text::fixed(st.tonnes(ssb[i]), 0), text::fixed(fbar[i], 3),
               text::fixed(landed[i], 0), text::fixed(st.tonnes(landed_weight[i]), 0)});
    }
    t.print(out);
    if (tuned) {
        out << "\ncatchability by index and age (log q)\n";
        Table q;
        q.column("index", Table::Align::left);
        for (int a = catches.first_age(); a <= catches.last_age(); ++a) {
            q.column(std::to_string(a));
        }
        for (std::size_t i = 0; i < indices.size(); ++i) {
            std::vector<std::string> row{indices[i].name};
            for (double lq : tuned->log_q[i]) {
                row.push_back(std::isnan(lq) ? "" : text::fixed(lq, 2));
            }
            q.row(row);
        }
        q.print(out);
    }
    if (matrices) {
        out << "\nnumbers at age\n";
        print_matrix(v.n, 0, out);
        out << "\nfishing mortality at age\n";
        print_matrix(v.f, 3, out);
    }
    if (peels > 0) {
        if (!tuned) {
            throw UsageError("--retro needs an index to tune each peel to");
        }
        Biomass b{weights, maturity, fb, mb, st.fbar_from, st.fbar_to};
        auto r = retrospective(catches, m, indices, o, b, peels);
        out << "\nretrospective over " << peels << " peels, Mohn's rho\n";
        out << "  SSB " << text::fixed(r.rho_ssb, 3) << ", F-bar " << text::fixed(r.rho_fbar, 3)
            << ", recruits " << text::fixed(r.rho_recruits, 3) << '\n';
        if (std::fabs(r.rho_ssb) > 0.2 || std::fabs(r.rho_fbar) > 0.2) {
            out << "  a rho beyond 0.2 points to a retrospective pattern worth looking into\n";
        }
    }
    return 0;
}

int production_command(Args& args, Streams& io) {
    ProductionOptions o;
    o.model = parse_production(args.option("model").value_or("schaefer"));
    if (auto shape = args.number("shape")) {
        if (o.model != Production::pella_tomlinson) {
            throw UsageError("--shape belongs to the pella-tomlinson model");
        }
        if (!(*shape > 0)) {
            throw UsageError("--shape must be positive");
        }
        o.shape = *shape;
    }
    if (auto d = args.option("depletion")) {
        if (text::iequals(*d, "free")) {
            o.depletion = std::nullopt;
        } else if (auto v = text::number(*d)) {
            o.depletion = *v;
        } else {
            throw UsageError("--depletion takes a share of K or 'free'");
        }
    }
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto yc = sheet.need({"year"}, "year");
    auto cc = sheet.need({"catch", "landings", "catch_t"}, "catch");
    auto ic = sheet.need({"index", "cpue", "survey"}, "index");
    std::vector<int> years;
    std::vector<double> catches;
    std::vector<double> index;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        years.push_back(sheet.integer(r, yc));
        catches.push_back(sheet.number(r, cc));
        index.push_back(
            sheet.maybe_number(r, ic).value_or(std::numeric_limits<double>::quiet_NaN()));
    }
    auto fit = fit_production(catches, index, o);
    int parameters = 2 + (o.depletion ? 0 : 1);
    auto& out = io.out;
    out << to_string(o.model) << " production model fitted to " << fit.n << " years of index, "
        << years.front() << " to " << years.back() << "\n\n";
    Table t;
    t.column("", Table::Align::left).column("value");
    t.row({"r", text::fixed(fit.model.r, 4)});
    t.row({"K", text::fixed(fit.model.k, 0)});
    if (o.model == Production::pella_tomlinson) {
        t.row({"shape", text::fixed(fit.model.p, 3)});
    }
    t.row({"q", text::format(fit.q, 8)});
    t.row({"B1 / K" + std::string(o.depletion ? " (fixed)" : ""), text::fixed(fit.depletion, 3)});
    t.row({"MSY", text::fixed(fit.model.msy(), 0)});
    t.row({"Bmsy", text::fixed(fit.model.b_msy(), 0)});
    t.row({"Fmsy", text::fixed(fit.model.f_msy(), 4)});
    t.row({"log residual sd", text::fixed(fit.sigma, 3)});
    t.row({"AIC", text::fixed(fit.aic(parameters), 2)});
    t.print(out);
    if (fit.crashed > 0) {
        out << "\n  in " << fit.crashed
            << " years the catch was more than the fitted stock could yield\n";
    }
    out << "\nby year\n";
    Table y;
    y.column("year", Table::Align::left)
        .column("catch")
        .column("biomass")
        .column("B/Bmsy")
        .column("F/Fmsy")
        .column("index")
        .column("fitted")
        .column("residual");
    auto b = fit.b_ratio();
    auto f = fit.f_ratio(catches);
    for (std::size_t i = 0; i < years.size(); ++i) {
        bool seen = !std::isnan(index[i]);
        y.row({std::to_string(years[i]), text::format(catches[i], 1),
               text::fixed(fit.biomass[i], 0), text::fixed(b[i], 2), text::fixed(f[i], 2),
               seen ? text::format(index[i], 4) : "", text::format(fit.q * fit.biomass[i], 4),
               seen ? text::fixed(fit.residuals[i], 3) : ""});
    }
    y.print(out);
    out << "\n  next year's biomass " << text::fixed(fit.biomass.back(), 0)
        << ", replacement yield " << text::fixed(fit.model.replacement_yield(fit.biomass.back()), 0)
        << '\n';
    return 0;
}

int cpue_command(Args& args, Streams& io) {
    auto factor_list = args.option("factors");
    bool delta = args.flag("delta");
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
    auto s = stratified_mean(tows, areas);
    auto [lo, hi] = s.interval(level);
    auto& out = io.out;
    out << "Stratified survey estimate from " << tows.size() << " tows in " << s.strata.size()
        << " strata\n\n";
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

void print_estimate(const std::string& name, const PopulationEstimate& e, Table& t) {
    t.row({name, text::fixed(e.n, 0), text::fixed(e.se, 0), text::fixed(e.low, 0),
           std::isfinite(e.high) ? text::fixed(e.high, 0) : "unbounded", e.interval});
}

Table estimate_table(double level) {
    Table t;
    t.column("estimator", Table::Align::left)
        .column("N")
        .column("se")
        .column(percent(level) + " low")
        .column(percent(level) + " high")
        .column("interval", Table::Align::left);
    return t;
}

int mark_command(Args& args, Streams& io) {
    auto marked = args.number("marked");
    auto caught = args.number("caught");
    auto recaptured = args.number("recaptured");
    double level = level_of(args);
    auto files = args.finish(0, 1);
    auto& out = io.out;
    auto t = estimate_table(level);
    if (files.empty()) {
        if (!marked || !caught || !recaptured) {
            throw UsageError("give --marked, --caught and --recaptured, or a census sheet");
        }
        out << "Petersen estimate from " << text::format(*marked, 0) << " marked, "
            << text::format(*caught, 0) << " caught and " << text::format(*recaptured, 0)
            << " recaptured\n\n";
        print_estimate("Chapman", chapman(*marked, *caught, *recaptured, level), t);
        print_estimate("Bailey", bailey(*marked, *caught, *recaptured, level), t);
        t.print(out);
        if (*recaptured < 7) {
            out << "\n  fewer than 7 recaptures: the estimate is likely biased high\n";
        }
        return 0;
    }
    if (marked || caught || recaptured) {
        throw UsageError("give either the three counts or a census sheet, not both");
    }
    auto sheet = load_sheet(files[0], io);
    auto cc = sheet.need({"caught", "catch"}, "caught");
    auto rc = sheet.need({"recaptured", "recaptures", "marked_in_catch"}, "recaptured");
    auto mc = sheet.need({"newly_marked", "marked", "released"}, "newly marked");
    std::vector<CensusSample> samples;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        samples.push_back({sheet.number(r, cc), sheet.number(r, rc), sheet.number(r, mc)});
    }
    out << "Multiple census over " << samples.size() << " samples\n\n";
    print_estimate("Schnabel", schnabel(samples, level), t);
    print_estimate("Schumacher-Eschmeyer", schumacher_eschmeyer(samples, level), t);
    t.print(out);
    return 0;
}

int depletion_command(Args& args, Streams& io) {
    double level = level_of(args);
    bool passes = args.flag("removal");
    auto files = args.finish(1, 1);
    auto sheet = load_sheet(files[0], io);
    auto cc = sheet.need({"catch", "caught", "number"}, "catch");
    std::vector<double> catches;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        catches.push_back(sheet.number(r, cc));
    }
    auto& out = io.out;
    auto t = estimate_table(level);
    if (passes) {
        auto r = removal(catches, level);
        out << "Removal estimate from " << catches.size() << " passes catching "
            << text::format(r.total, 0) << " fish\n\n";
        print_estimate("Zippin", r.n, t);
        t.print(out);
        out << "\n  chance of capture on a pass " << text::fixed(r.p, 3) << '\n';
        if (r.p < 0.2) {
            out << "  below 0.2 the removal estimate is unreliable; add passes or effort\n";
        }
        return 0;
    }
    auto ec = sheet.need({"effort", "hours", "traps", "hauls"}, "effort");
    std::vector<double> effort;
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        effort.push_back(sheet.number(r, ec));
    }
    auto l = leslie(catches, effort, level);
    auto d = delury(catches, effort, level);
    out << "Depletion of a closed population over " << catches.size() << " periods\n\n";
    print_estimate("Leslie", l.n0, t);
    print_estimate("DeLury", d.n0, t);
    t.print(out);
    out << "\n  catchability per unit effort: Leslie " << text::format(l.q, 6) << ", DeLury "
        << text::format(d.q, 6) << '\n';
    return 0;
}

int lbi_command(Args& args, Streams& io) {
    auto stock_path = args.option("stock");
    auto linf = args.number("linf");
    auto k = args.number("k");
    auto m = args.number("m");
    auto lmat = args.number("lmat");
    auto lc = args.number("lc");
    auto classes = classes_of(args);
    auto number_col = args.option("number");
    auto files = args.finish(1, 1);
    if (stock_path) {
        auto st = read_stock(*stock_path);
        linf = linf.value_or(st.biology.growth.linf);
        k = k.value_or(st.biology.growth.k);
        m = m.value_or(st.biology.m);
        lmat = lmat.value_or(st.biology.maturity.x50());
    }
    if (!linf || !k || !m || !lmat) {
        throw UsageError("give --stock, or --linf, --k, --m and --lmat");
    }
    auto sheet = load_sheet(files[0], io);
    std::vector<double> lengths;
    std::vector<double> numbers;
    sample_lengths(sheet, number_col, lengths, numbers);
    auto f = LengthFrequency::tally(lengths, classes, numbers);
    double mk = *m / *k;
    auto i = froese(f, *linf, mk, *lmat);
    Growth g{GrowthModel::von_bertalanffy, *linf, *k, 0};
    auto& out = io.out;
    out << "Length based indicators from " << text::format(f.total(), 0) << " fish, Linf "
        << text::format(*linf, 2) << ", M/K " << text::fixed(mk, 2) << "\n\n";
    Table t;
    t.column("indicator", Table::Align::left).column("value").column("aim", Table::Align::left);
    t.row({"Lopt", text::fixed(i.lopt, 1), ""});
    t.row({"Lmat", text::fixed(i.lmat, 1), ""});
    t.row({"Lmean", text::fixed(i.lmean, 1), "near Lopt"});
    t.row({"Lmax5%", text::fixed(i.lmax5, 1), "near Linf"});
    t.row({"Pmat %", text::fixed(i.pmat, 1), "100"});
    t.row({"Popt %", text::fixed(i.popt, 1), "100"});
    t.row({"Pmega %", text::fixed(i.pmega, 1), "above 30 if fish are left to grow old"});
    t.print(out);
    // The length of full selection: given, or the peak of the catch's frequency.
    double full = lc ? *lc : f.classes().lower([&] {
        int best = f.first();
        for (int c = f.first(); c <= f.last(); ++c) {
            if (f.at(c) > f.at(best)) {
                best = c;
            }
        }
        return best;
    }());
    out << "\ntotal mortality from lengths above " << text::format(full, 2) << '\n';
    try {
        double z = beverton_holt_z(f, g, full);
        out << "  Beverton-Holt mean length   Z " << text::fixed(z, 3) << ", F "
            << text::fixed(z - *m, 3) << '\n';
    } catch (const EstimateError& e) {
        out << "  Beverton-Holt mean length   " << e.what() << '\n';
    }
    try {
        auto cc = length_converted_catch_curve(f, g, full);
        out << "  length-converted curve      Z " << text::fixed(cc.z, 3) << ", F "
            << text::fixed(cc.z - *m, 3) << " (se " << text::fixed(cc.se_z, 3) << ")\n";
    } catch (const EstimateError& e) {
        out << "  length-converted curve      " << e.what() << '\n';
    }
    return 0;
}

/// The numbers at age a stock settles to under a constant F.
std::vector<double> equilibrium_start(const AgeSchedule& s, const StockRecruit& sr, double f) {
    double r = equilibrium(s, sr, f).recruits;
    std::vector<double> n;
    double x = r;
    for (std::size_t i = 0; i < s.size(); ++i) {
        double z = f * s.selectivity[i] + s.m[i];
        bool plus = s.plus_group && i + 1 == s.size();
        n.push_back(plus ? x / (1 - std::exp(-z)) : x);
        x *= std::exp(-z);
    }
    return n;
}

std::vector<double> numbers_from(const Sheet& sheet, const AgeSchedule& s) {
    auto ac = sheet.need({"age"}, "age");
    auto nc = sheet.need({"number", "numbers", "n"}, "number");
    std::vector<double> n(s.size(), 0);
    std::vector<bool> seen(s.size(), false);
    for (std::size_t r = 0; r < sheet.rows(); ++r) {
        std::string age(sheet.cell(r, ac));
        if (!age.empty() && age.back() == '+') {
            age.pop_back();
        }
        auto a = text::integer(age);
        if (!a || *a < s.first_age || *a > s.last_age()) {
            throw InputError("age " + std::string(sheet.cell(r, ac)) + " is not one of the stock's",
                             sheet.line(r));
        }
        auto k = static_cast<std::size_t>(*a - s.first_age);
        n[k] = sheet.number(r, nc);
        seen[k] = true;
    }
    for (std::size_t k = 0; k < seen.size(); ++k) {
        if (!seen[k]) {
            throw InputError("the numbers at age have no age " +
                             std::to_string(s.first_age + static_cast<int>(k)));
        }
    }
    return n;
}

int project_command(Args& args, Streams& io) {
    auto stock_path = args.option("stock");
    auto numbers_path = args.option("numbers");
    auto from_f = args.number("from-f");
    auto rule_name = args.option("rule").value_or("constant-f");
    auto f = args.number("f");
    auto tonnes_catch = args.number("catch");
    auto btrigger = args.number("btrigger");
    auto blim = args.number("blim");
    double change = args.number("max-change").value_or(0);
    int years = static_cast<int>(args.number("years").value_or(10));
    int replicates = static_cast<int>(args.number("replicates").value_or(1));
    double seed = args.number("seed").value_or(1);
    int first_year = static_cast<int>(args.number("start-year").value_or(1));
    args.finish(0, 0);
    if (!stock_path) {
        throw UsageError("give the stock file with --stock");
    }
    if ((numbers_path.has_value()) == (from_f.has_value())) {
        throw UsageError("start from --numbers FILE or from the equilibrium of --from-f F");
    }
    if (years < 1 || replicates < 1 || seed < 0) {
        throw UsageError("--years and --replicates must be at least 1 and --seed not negative");
    }
    auto st = read_stock(*stock_path);
    auto& out = io.out;
    warn_unused(st, out);
    if (!st.recruitment) {
        throw InputError("the stock file has no [recruitment] section to project with");
    }
    // Biomass on the command line is in tonnes; the models work in numbers times weights.
    double per_tonne = 1 / st.tonnes(1);
    HarvestRule rule;
    rule.kind = parse_rule(rule_name);
    rule.max_change = change;
    if (rule.kind == RuleKind::constant_catch) {
        if (!tonnes_catch) {
            throw UsageError("the constant catch rule needs --catch in tonnes");
        }
        rule.catch_target = *tonnes_catch * per_tonne;
    } else {
        if (!f) {
            throw UsageError("the " + to_string(rule.kind) + " needs --f");
        }
        rule.f_target = *f;
    }
    if (btrigger) {
        rule.b_trigger = *btrigger * per_tonne;
    } else if (rule.kind == RuleKind::ices) {
        throw UsageError("the ICES rule needs --btrigger in tonnes");
    }
    rule.b0 = equilibrium(st.schedule, *st.recruitment, 0).ssb;
    ProjectionSetup setup;
    setup.schedule = st.schedule;
    setup.recruitment = *st.recruitment;
    setup.first_year = first_year;
    setup.years = years;
    setup.recruitment_sigma = replicates > 1 ? st.recruitment_sigma : 0;
    setup.start = numbers_path ? numbers_from(load_sheet(*numbers_path, io), st.schedule)
                               : equilibrium_start(st.schedule, *st.recruitment, *from_f);
    double b_lim = blim ? *blim * per_tonne : 0;
    auto summary = project_many(setup, rule, replicates, b_lim, static_cast<std::uint64_t>(seed));
    out << "Projection of " << st.name << " under the " << to_string(rule.kind) << " for " << years
        << " years";
    if (replicates > 1) {
        out << ", " << replicates << " runs with recruitment sigma "
            << text::format(st.recruitment_sigma, 2);
    }
    out << "\n  biomass and yield in tonnes\n\n";
    Table t;
    t.column("year", Table::Align::left);
    if (replicates > 1) {
        t.column("SSB 5%")
            .column("SSB median")
            .column("SSB 95%")
            .column("yield median")
            .column("F median");
        if (blim) {
            t.column("P(SSB<Blim)");
        }
    } else {
        t.column("SSB").column("yield").column("F");
    }
    for (std::size_t i = 0; i < summary.years.size(); ++i) {
        std::vector<std::string> row{std::to_string(summary.years[i])};
        if (replicates > 1) {
            row.push_back(text::fixed(st.tonnes(summary.ssb[i][0]), 0));
            row.push_back(text::fixed(st.tonnes(summary.ssb[i][2]), 0));
            row.push_back(text::fixed(st.tonnes(summary.ssb[i][4]), 0));
            row.push_back(text::fixed(st.tonnes(summary.yield[i][2]), 0));
            row.push_back(text::fixed(summary.f[i][2], 3));
            if (blim) {
                row.push_back(text::fixed(summary.risk[i], 3));
            }
        } else {
            row.push_back(text::fixed(st.tonnes(summary.ssb[i][2]), 0));
            row.push_back(text::fixed(st.tonnes(summary.yield[i][2]), 0));
            row.push_back(text::fixed(summary.f[i][2], 3));
        }
        t.row(row);
    }
    t.print(out);
    if (blim && replicates > 1) {
        out << "\n  largest yearly risk of SSB below Blim " << text::fixed(summary.max_risk, 3);
        out << (summary.max_risk > 0.05 ? ", above the 5% ICES accepts\n" : ", within 5%\n");
    }
    return 0;
}

/// F by year: a list given with --f, or a line from --f-start to --f-end.
std::vector<double> f_series(Args& args) {
    auto list = args.option("f");
    auto start = args.number("f-start");
    auto end = args.number("f-end");
    auto years = args.number("years");
    if (list) {
        if (start || end || years) {
            throw UsageError("give --f as a list, or --f-start, --f-end and --years, not both");
        }
        std::vector<double> f;
        for (auto v : text::split(*list, ',')) {
            auto x = text::number(v);
            if (!x) {
                throw UsageError("--f takes numbers separated by commas, not " + std::string(v));
            }
            f.push_back(*x);
        }
        return f;
    }
    if (!start || !end || !years || *years < 1 || *years != std::floor(*years)) {
        throw UsageError("give --f-start, --f-end and a whole number of --years, or --f");
    }
    int n = static_cast<int>(*years);
    std::vector<double> f;
    for (int i = 0; i < n; ++i) {
        f.push_back(n == 1 ? *start : *start + (*end - *start) * i / (n - 1));
    }
    return f;
}

void write_to(const std::filesystem::path& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw InputError("cannot write " + path.string());
    }
    out << text;
}

int simulate_command(Args& args, Streams& io) {
    auto stock_path = args.option("stock");
    auto dir = args.option("out");
    SimulationSetup setup;
    setup.f = f_series(args);
    setup.first_year = static_cast<int>(args.number("first-year").value_or(2000));
    setup.seed = static_cast<std::uint64_t>(args.number("seed").value_or(1));
    setup.survey_cv = args.number("survey-cv").value_or(0.25);
    setup.survey_q = args.number("survey-q").value_or(0.001);
    setup.catch_sample = static_cast<long>(args.number("sample").value_or(1000));
    setup.aged_fish = static_cast<long>(args.number("aged").value_or(400));
    args.finish(0, 0);
    if (!stock_path || !dir) {
        throw UsageError("give the stock file with --stock and a folder with --out");
    }
    auto st = read_stock(*stock_path);
    auto& out = io.out;
    warn_unused(st, out);
    auto sim = simulate(st, setup);
    std::filesystem::path folder(*dir);
    std::filesystem::create_directories(folder);
    std::ostringstream catches;
    sim.catches.write(catches, 1);
    write_to(folder / "catch.csv", catches.str());
    std::ostringstream survey;
    sim.survey.write(survey, 3);
    write_to(folder / "survey.csv", survey.str());
    std::string fish = "fish,age,length,weight,mature\n";
    for (std::size_t i = 0; i < sim.fish.size(); ++i) {
        const auto& f = sim.fish[i];
        fish += std::to_string(i + 1) + "," + std::to_string(f.age) + "," +
                text::fixed(f.length, 1) + "," + text::fixed(f.weight, 1) + "," +
                (f.mature ? "1" : "0") + "\n";
    }
    write_to(folder / "fish.csv", fish);
    std::string truth = "year,recruits,ssb_t,fbar\n";
    for (int y = sim.numbers.first_year(); y <= sim.numbers.last_year(); ++y) {
        double fbar = 0;
        for (int a = st.fbar_from; a <= st.fbar_to; ++a) {
            fbar += sim.f.at(y, a) / (st.fbar_to - st.fbar_from + 1);
        }
        auto t = static_cast<std::size_t>(y - sim.numbers.first_year());
        truth += std::to_string(y) + "," +
                 text::fixed(sim.numbers.at(y, sim.numbers.first_age()), 0) + "," +
                 text::fixed(st.tonnes(sim.ssb[t]), 0) + "," + text::fixed(fbar, 4) + "\n";
    }
    write_to(folder / "truth.csv", truth);
    out << "Simulated " << st.name << " for " << setup.f.size() << " years from "
        << setup.first_year << " with seed " << setup.seed << "\n";
    out << "  wrote catch.csv, survey.csv, fish.csv (" << sim.fish.size()
        << " aged fish) and truth.csv to " << folder.string() << '\n';
    return 0;
}

constexpr std::array<Command, 21> commands{{
    {"alk", "age a length sample with an age-length key",
     "otolithworks alk [--width W] [--start S] [--fill] [--key] [--number COL] AGED LENGTHS",
     "Builds an age-length key from the fish in AGED, which have a length and an age, and\n"
     "uses it to age the length sample in LENGTHS: one fish a row, or numbers at length when\n"
     "the sheet has a number or count column. Prints the numbers and proportion at each age\n"
     "with standard errors for the two stages of sampling, and the length classes the key\n"
     "could not age.\n\n"
     "  --width W      the width of the length classes; 1\n"
     "  --start S      where the classes start; 0\n"
     "  --fill         age fish in classes without aged fish by the nearest class that has some\n"
     "  --key          print the key itself, the share of each age in each class\n"
     "  --number COL   the column of numbers at length in LENGTHS\n",
     alk_command},
    {"backcalc", "back-calculate length at each annulus",
     "otolithworks backcalc [--method NAME] [--hatch-length L --hatch-radius R] SHEET",
     "Reads each fish's length at capture, its otolith radius and the radius to each annulus\n"
     "(columns annulus_1, annulus_2 ... or r1, r2 ...), fits the body to otolith relation of\n"
     "the sample, and prints the mean back-calculated length at each annulus for the fish of\n"
     "each age at capture, noting Lee's phenomenon where the first annulus falls with age.\n\n"
     "  --method NAME     fraser-lee (the default), dahl-lea, sph, bph or bi\n"
     "  --hatch-length L  the length at hatching, for the biological intercept\n"
     "  --hatch-radius R  the otolith radius at hatching, for the biological intercept\n",
     backcalc_command},
    {"catchcurve", "estimate total mortality from catch at age",
     "otolithworks catchcurve [--first AGE] [--last AGE] [--m M] [--level P] SHEET",
     "Fits the descending limb of a catch at age, from the age with the largest catch to the\n"
     "oldest age caught unless told otherwise, by regression of log catch on age, by the same\n"
     "regression weighted toward the well sampled ages, and by Chapman and Robson's estimator\n"
     "with Smith et al.'s bias correction and its error inflated for overdispersion.\n\n"
     "  --first AGE   the first age of the limb; the peak by default\n"
     "  --last AGE    the last age of the limb; the oldest with a catch by default\n"
     "  --m M         natural mortality, to print F = Z - M\n"
     "  --level P     the confidence level of the limits; 0.95\n",
     catchcurve_command},
    {"cpue", "standardise a catch rate index from logbooks",
     "otolithworks cpue [--factors COL,COL...] [--delta] SHEET",
     "Fits log(catch / effort) to year and the factors named, such as vessel, month and area,\n"
     "and prints the nominal and standardised indices by year, each scaled to a mean of one,\n"
     "with the CV of the standardised index and the effect of each factor level. A change in\n"
     "the fleet's make up that the raw catch rate hides shows as a gap between the two.\n\n"
     "  --factors COL,COL   the columns to standardise for\n"
     "  --delta             multiply in the chance of a catch in each year, so the records\n"
     "                      that caught nothing count (the delta-lognormal index)\n",
     cpue_command},
    {"depletion", "estimate a population fished down",
     "otolithworks depletion [--removal] [--level P] SHEET",
     "Estimates the size of a closed population from the catches of successive periods of\n"
     "fishing: by Leslie's and DeLury's methods from a sheet of catch and effort, or with\n"
     "--removal by Zippin's maximum likelihood from passes of equal effort, as an\n"
     "electrofishing survey of a stream reach takes them.\n\n"
     "  --removal   treat the rows as removal passes; no effort column is needed\n"
     "  --level P   the confidence level of the interval; 0.95\n",
     depletion_command},
    {"growth", "fit a growth curve to aged fish",
     "otolithworks growth [--model NAME|all] [--age COL] [--length COL] [--level P] "
     "[--bootstrap N [--seed S]] SHEET",
     "Fits a growth curve to the length and age of each fish by least squares and prints its\n"
     "parameters with standard errors and confidence limits, the residual spread, and the\n"
     "mean length at each age beside the curve at the mean age of those fish.\n\n"
     "  --model NAME   von bertalanffy (the default), gompertz or logistic; all fits the\n"
     "                 three and compares them by AIC\n"
     "  --age COL      the column of ages; age, ring_count or annuli by default\n"
     "  --length COL   the column of lengths; length, length_cm or tl by default\n"
     "  --level P      the confidence level of the limits; 0.95\n"
     "  --bootstrap N  also refit N resamples of the fish for percentile limits\n"
     "  --seed S       the seed of the resampling, so a run can be repeated; 1\n",
     growth_command},
    {"lbi", "judge a fishery from the lengths in its catch",
     "otolithworks lbi (--stock FILE | --linf L --k K --m M --lmat L) [--lc L] [--width W] "
     "SHEET",
     "Prints Froese's indicators of a catch's length composition, the shares of mature fish,\n"
     "of fish near the optimum length and of large old fish, with Lopt from Linf and M/K, then\n"
     "estimates Z from the mean length of the fish fully selected and from Pauly's\n"
     "length-converted catch curve. No ages are needed.\n\n"
     "  --stock FILE    take Linf, K, M and L50 from a stock file\n"
     "  --linf L --k K  von Bertalanffy growth\n"
     "  --m M           natural mortality\n"
     "  --lmat L        the length at 50% maturity\n"
     "  --lc L          the length of full selection; the peak of the catch by default\n"
     "  --width W       the width of the length classes; 1\n",
     lbi_command},
    {"lengths", "summarise a length sample",
     "otolithworks lengths [--width W] [--start S] [--number COL] [--mls L] [--smooth N] "
     "SHEET",
     "Tallies a length sample into classes and prints the frequency with its cumulative\n"
     "share, the mean, spread and quantiles, the modes that mark each cohort, and the share\n"
     "of fish above a minimum landing size.\n\n"
     "  --width W      the width of the length classes; 1\n"
     "  --start S      where the classes start; 0\n"
     "  --number COL   a column of numbers at length, when each row is not one fish\n"
     "  --mls L        a minimum landing size to report the share above\n"
     "  --smooth N     the classes of the running mean the modes are found on; 3\n",
     lengths_command},
    {"lw", "fit a length weight relationship",
     "otolithworks lw [--length COL] [--weight COL] [--outliers SD] [--level P] SHEET",
     "Fits W = a L^b on logarithms to every fish with both a length and a weight, prints the\n"
     "exponent with its confidence limits and the bias correction for predicting mean weights,\n"
     "tests the exponent against 3, and lists the fish far enough from the fit to be\n"
     "mistakes, with the sheet line each came from.\n\n"
     "  --length COL     the column of lengths; length, length_cm or tl by default\n"
     "  --weight COL     the column of weights; weight, weight_g or wt by default\n"
     "  --outliers SD    how many standard errors from the fit make a fish suspect; 3\n"
     "  --level P        the confidence level of the limits; 0.95\n",
     lw_command},
    {"mark", "estimate a population by mark and recapture",
     "otolithworks mark (--marked M --caught C --recaptured R | CENSUS) [--level P]",
     "From the three counts of a two sample experiment, prints Chapman's and Bailey's forms of\n"
     "the Petersen estimate with intervals from the Poisson distribution of the recaptures, or\n"
     "a normal one once there are 50. From a census sheet of samples (caught, recaptured,\n"
     "newly_marked) prints Schnabel's and Schumacher and Eschmeyer's estimates.\n\n"
     "  --marked M       fish marked and released\n"
     "  --caught C       fish caught in the second sample\n"
     "  --recaptured R   marked fish among them\n"
     "  --level P        the confidence level of the interval; 0.95\n",
     mark_command},
    {"maturity", "fit a maturity ogive", "otolithworks maturity [--age] [--level P] SHEET",
     "Fits a logistic maturity ogive by binomial regression to fish recorded one a row as\n"
     "mature or not (1 or 0, yes or no, M or I), or to rows of mature fish out of a total at\n"
     "each length when the sheet has a fish or total column, and prints L50 with its\n"
     "confidence limits, L25, L75 and L95.\n\n"
     "  --age       fit against age instead of length\n"
     "  --level P   the confidence level of the limits on L50; 0.95\n",
     maturity_command},
    {"mortality", "estimate natural mortality from life history",
     "otolithworks mortality [--stock FILE] [--max-age T] [--linf L --k K] [--temperature C] "
     "[--maturity-age A]",
     "Prints every empirical estimate of M that the life history allows, Then et al.'s\n"
     "recommended maximum age and growth estimators first, with their median.\n\n"
     "  --stock FILE        take Linf, K and the maximum age from a stock file\n"
     "  --max-age T         the oldest age seen, in years\n"
     "  --linf L --k K      von Bertalanffy Linf in centimetres and K a year\n"
     "  --temperature C     the mean water temperature, for Pauly's estimator\n"
     "  --maturity-age A    the age at 50% maturity, for Rikhter and Efanov's\n",
     mortality_command},
    {"msy", "find MSY and its reference points", "otolithworks msy [--fcap F] STOCK",
     "Combines the stock file's per recruit biology with its [recruitment] relation into\n"
     "equilibrium recruitment, spawning stock and yield at each F, and prints Fmsy, MSY,\n"
     "Bmsy, the unfished stock B0, Fcrash and a table of the equilibrium around Fmsy.\n\n"
     "  --fcap F   the highest F searched; 3\n",
     msy_command},
    {"precision", "compare the ages two or more readers gave",
     "otolithworks precision [--readers COL,COL...] SHEET",
     "Compares the ages each reader gave the same otoliths: the share they agree on exactly\n"
     "and to within a year, the average percent error and coefficient of variation, the age\n"
     "bias table of the second reader against the first, and Bowker's and Evans and Hoenig's\n"
     "tests of symmetry. Otoliths a reader left blank are left out.\n\n"
     "  --readers COL,COL   the reader columns; those starting with reader by default\n",
     precision_command},
    {"production", "fit a surplus production model to catch and an index",
     "otolithworks production [--model NAME] [--shape P] [--depletion D|free] SHEET",
     "Fits a biomass dynamic model to a catch series and an index of abundance (a survey or a\n"
     "standardised catch rate; years without one may be left blank) and prints r, K, MSY and\n"
     "the reference points, with biomass and exploitation against Bmsy and Fmsy by year and\n"
     "the yield that would hold next year's biomass steady.\n\n"
     "  --model NAME        schaefer (the default), fox or pella-tomlinson\n"
     "  --shape P           the pella-tomlinson shape; 1 is the Schaefer curve\n"
     "  --depletion D       the first year's biomass as a share of K; 1 by default, or free\n"
     "                      to estimate it\n",
     production_command},
    {"project", "project the stock under a harvest control rule",
     "otolithworks project --stock STOCK (--numbers FILE | --from-f F) --rule NAME [OPTIONS]",
     "Projects the stock a year at a time from numbers at age (a sheet of age and number, such\n"
     "as the last year of a VPA) or from the equilibrium of an F, fishing by the rule given and\n"
     "recruiting from the stock file's relation. With more than one run, recruitment varies by\n"
     "the stock file's sigma and the table gives percentiles and the risk of falling below\n"
     "Blim each year.\n\n"
     "  --rule NAME       constant-f, constant-catch, ices or 40-10\n"
     "  --f F             the rule's target F\n"
     "  --catch T         the constant catch in tonnes\n"
     "  --btrigger T      the ICES rule's trigger in tonnes of SSB\n"
     "  --blim T          the limit to measure risk against, in tonnes of SSB\n"
     "  --max-change P    the largest change in catch from a year to the next, as a share\n"
     "  --years N         how far to project; 10\n"
     "  --replicates N    runs with recruitment drawn afresh; 1\n"
     "  --seed S          the seed of those draws; 1\n"
     "  --start-year Y    the year the projection starts; 1\n",
     project_command},
    {"simulate", "simulate a fished stock and its data",
     "otolithworks simulate --stock STOCK --out DIR (--f LIST | --f-start F --f-end F --years N) "
     "[OPTIONS]",
     "Runs the stock forward as an operating model, fished at the F given for each year with\n"
     "recruitment from the stock file's relation and sigma, and writes the data its sampling\n"
     "would give: the catch at age from a market sample, a survey index at age with lognormal\n"
     "error, a sample of aged fish from the final year's catch with lengths, weights and\n"
     "maturity, and the truth those came from. Running an assessment on the files shows how\n"
     "close it gets.\n\n"
     "  --f LIST          F at full selection in each year, separated by commas\n"
     "  --f-start F       the first year's F, rising or falling in a line to --f-end\n"
     "  --years N         how many years, with --f-start and --f-end\n"
     "  --first-year Y    the first year; 2000\n"
     "  --survey-cv CV    the survey's error; 0.25\n"
     "  --survey-q Q      the survey's catchability; 0.001\n"
     "  --sample N        fish measured from each year's catch; 1000\n"
     "  --aged N          fish aged in the final year; 400\n"
     "  --seed S          the seed, so a run can be repeated; 1\n",
     simulate_command},
    {"sr", "fit stock-recruitment relations", "otolithworks sr [--model NAME|all] SHEET",
     "Fits Beverton-Holt, Ricker and hockey stick relations with lognormal errors to the\n"
     "spawning stock and recruitment of each year, compares them by AIC, and prints the log\n"
     "residuals of the best with their spread and lag one autocorrelation.\n\n"
     "  --model NAME   beverton-holt, ricker or hockey-stick; all by default\n",
     sr_command},
    {"survey", "estimate abundance from a stratified random survey",
     "otolithworks survey --strata FILE [--q Q] [--allocate N] [--level P] TOWS",
     "Works out the stratified mean catch per tow, or density where the sheet has each tow's\n"
     "swept area, with its standard error and an interval on Satterthwaite's effective degrees\n"
     "of freedom, and the swept area total over the survey. With --allocate, shares a number\n"
     "of tows among the strata by area and by Neyman's rule for the next survey.\n\n"
     "  --strata FILE   a sheet of stratum names and their areas\n"
     "  --q Q           the gear's catchability for the swept area total; 1\n"
     "  --allocate N    share N tows among the strata\n"
     "  --level P       the confidence level of the interval; 0.95\n",
     survey_command},
    {"vpa", "reconstruct the stock from its catch at age",
     "otolithworks vpa --stock STOCK (--terminal-f F | --index FILE[@TIMING] ...) [OPTIONS] "
     "CATCH",
     "Runs a virtual population analysis back through the catch at age in CATCH, a sheet of\n"
     "year by age. With one or more indices of abundance at age it chooses the final year's F\n"
     "so the analysis agrees with them; with --terminal-f alone it takes that F at full\n"
     "selection and the stock file's selectivity. M, stock weights and maturity come from the\n"
     "stock file unless given as matrices of their own. Prints recruitment, spawning stock,\n"
     "F-bar over the stock file's ages and the catch by year.\n\n"
     "  --stock FILE         the stock file, for ages, M, weights, maturity and F-bar ages\n"
     "  --index FILE@T       an index at age taken a share T through the year; 0.5 by default\n"
     "  --terminal-f F       the final year's F at full selection, without tuning\n"
     "  --m FILE             M by year and age\n"
     "  --weights FILE       stock weights by year and age\n"
     "  --maturity FILE      maturity by year and age\n"
     "  --pope               use Pope's approximation\n"
     "  --matrices           also print the numbers and F at age\n"
     "  --retro N            run a retrospective of N peels and print Mohn's rho\n",
     vpa_command},
    {"ypr", "work out yield and spawning stock per recruit",
     "otolithworks ypr [--fmax F] [--step S] [--schedule] STOCK",
     "Works out yield, catch numbers and spawning stock biomass per recruit over a range of\n"
     "F from the stock file's biology, then the reference points Fmax, F0.1 and the F that\n"
     "leaves 40, 35, 30 and 20 percent of the unfished spawning stock per recruit.\n\n"
     "  --fmax F      the highest F of the table; 2\n"
     "  --step S      the step between rows; 0.1\n"
     "  --schedule    also print the weights, maturity, selectivity and M at age\n",
     ypr_command},
}};

void print_usage(std::ostream& out) {
    out << "usage: otolithworks COMMAND [OPTIONS] FILE\n\ncommands:\n";
    for (const auto& c : commands) {
        out << std::format("  {:<12}{}\n", c.name, c.summary);
    }
    out << "\nRun 'otolithworks COMMAND --help' for the options of a command.\n";
}

}  // namespace

int run(const std::vector<std::string>& words, std::istream& in, std::ostream& out,
        std::ostream& err) {
    if (words.empty()) {
        print_usage(err);
        return 2;
    }
    const std::string& name = words[0];
    if (name == "help" || name == "--help" || name == "-h") {
        if (words.size() > 1) {
            for (const auto& c : commands) {
                if (c.name == words[1]) {
                    out << "usage: " << c.usage << "\n\n" << c.details;
                    return 0;
                }
            }
            err << "otolithworks: no help for '" << words[1] << "', which is not a command\n";
            print_usage(err);
            return 2;
        }
        print_usage(out);
        return 0;
    }
    if (name == "--version") {
        out << "otolithworks " << ow::version << '\n';
        return 0;
    }
    for (const auto& c : commands) {
        if (c.name != name) {
            continue;
        }
        Args args(std::vector<std::string>(words.begin() + 1, words.end()));
        Streams io{in, out};
        try {
            if (args.flag("help")) {
                out << "usage: " << c.usage << "\n\n" << c.details;
                return 0;
            }
            return c.run(args, io);
        } catch (const UsageError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << "\nusage: " << c.usage << '\n';
            return 2;
        } catch (const InputError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << '\n';
            return 1;
        } catch (const EstimateError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << '\n';
            return 1;
        }
    }
    err << "otolithworks: unknown command '" << name << "'\n";
    print_usage(err);
    return 2;
}

}  // namespace ow::cli
