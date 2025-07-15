#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/age_matrix.hpp"
#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/forecast.hpp"
#include "otolithworks/json.hpp"
#include "otolithworks/production_fit.hpp"
#include "otolithworks/recruitment.hpp"
#include "otolithworks/reference_points.hpp"
#include "otolithworks/retrospective.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"
#include "otolithworks/tuning.hpp"
#include "otolithworks/units.hpp"
#include "otolithworks/vpa.hpp"

namespace ow::cli {

namespace {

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

/// What the vpa and status commands read from the command line before the catch file.
struct VpaInputs {
    std::string stock;
    std::vector<AbundanceIndex> indices;
    std::optional<std::string> m;
    std::optional<std::string> weights;
    std::optional<std::string> maturity;
    std::optional<double> terminal;
    bool pope = false;
    std::optional<std::string> landings;
    bool sop_correct = false;
    double shrink = 0;
};

VpaInputs take_vpa_inputs(Args& args) {
    VpaInputs in;
    auto stock = args.option("stock");
    if (!stock) {
        throw UsageError("give the stock file with --stock");
    }
    in.stock = *stock;
    while (auto spec = args.option("index")) {
        in.indices.push_back(index_from(*spec));
    }
    in.m = args.option("m");
    in.weights = args.option("weights");
    in.maturity = args.option("maturity");
    in.terminal = args.number("terminal-f");
    in.pope = args.flag("pope");
    in.landings = args.option("landings");
    in.sop_correct = args.flag("sop-correct");
    in.shrink = args.number("shrink").value_or(0);
    if (in.shrink < 0) {
        throw UsageError("--shrink is a standard error and cannot be negative");
    }
    if (in.sop_correct && !in.landings) {
        throw UsageError("--sop-correct needs the reported --landings");
    }
    if (in.terminal && !(*in.terminal > 0)) {
        throw UsageError("--terminal-f must be positive");
    }
    if (in.indices.empty() && !in.terminal) {
        throw UsageError("give --terminal-f, or one or more --index files to tune to");
    }
    return in;
}

/// An analysis run and the series the commands print from it.
struct VpaRun {
    Stock stock;
    AgeMatrix catches;
    AgeMatrix m;
    AgeMatrix weights;
    AgeMatrix maturity;
    std::vector<AbundanceIndex> indices;
    TuningOptions options;
    Vpa vpa;
    std::optional<TunedVpa> tuned;
    std::vector<double> ssb;
    std::vector<double> fbar;
    std::vector<SopYear> sop;
};

VpaRun run_vpa(const VpaInputs& in, const std::string& catch_path, std::ostream& out) {
    VpaRun r;
    r.stock = read_stock(in.stock);
    r.catches = AgeMatrix::read(catch_path);
    check_ages(r.stock, r.catches);
    warn_unused(r.stock, out);
    const auto& s = r.stock.schedule;
    r.m = matrix_or(in.m, r.catches, s.m);
    r.weights = matrix_or(in.weights, r.catches, s.stock_weight);
    r.maturity = matrix_or(in.maturity, r.catches, s.maturity);
    if (in.landings) {
        auto sheet = Sheet::read(*in.landings);
        auto yc = sheet.need({"year"}, "year");
        auto lc = sheet.need({"landings", "landings_t", "tonnes"}, "landings");
        std::vector<std::pair<int, double>> landed;
        for (std::size_t row = 0; row < sheet.rows(); ++row) {
            landed.emplace_back(sheet.integer(row, yc), sheet.number(row, lc));
        }
        r.sop = sum_of_products(r.catches, by_age(r.catches, s.catch_weight), landed,
                                1 / r.stock.tonnes(1));
        if (in.sop_correct) {
            r.catches = sop_corrected(r.catches, r.sop);
        }
    }
    r.indices = in.indices;
    r.options.vpa.pope = in.pope;
    r.options.shrink_se = in.shrink;
    if (in.terminal) {
        for (double sel : s.selectivity) {
            r.options.vpa.terminal_f.push_back(std::max(*in.terminal * sel, 1e-4));
        }
    }
    if (r.indices.empty()) {
        r.vpa = vpa(r.catches, r.m, r.options.vpa);
    } else {
        r.tuned = tune(r.catches, r.m, r.indices, r.options);
        r.vpa = r.tuned->vpa;
    }
    r.ssb = r.vpa.ssb(r.weights, r.maturity, r.m, s.f_before_spawning, s.m_before_spawning);
    r.fbar = r.vpa.fbar(r.stock.fbar_from, r.stock.fbar_to);
    return r;
}

}  // namespace

int vpa_command(Args& args, Streams& io) {
    auto inputs = take_vpa_inputs(args);
    int peels = static_cast<int>(args.number("retro").value_or(0));
    bool matrices = args.flag("matrices");
    bool json = args.flag("json");
    bool csv = args.flag("csv");
    auto files = args.finish(1, 1);
    auto& out = io.out;
    auto run = run_vpa(inputs, files[0], out);
    const auto& st = run.stock;
    const auto& catches = run.catches;
    const auto& m = run.m;
    const auto& weights = run.weights;
    const auto& maturity = run.maturity;
    const auto& indices = run.indices;
    const auto& tuned = run.tuned;
    const auto& v = run.vpa;
    const auto& o = run.options;
    bool pope = inputs.pope;
    double fb = st.schedule.f_before_spawning;
    double mb = st.schedule.m_before_spawning;
    const auto& ssb = run.ssb;
    const auto& fbar = run.fbar;
    auto rec = v.recruits();
    auto landed = catches.totals();
    auto landed_weight = catches.totals(by_age(catches, st.schedule.catch_weight));
    if (json) {
        std::vector<double> ssb_t;
        for (double s : ssb) {
            ssb_t.push_back(st.tonnes(s));
        }
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator()).key("stock").value(st.name);
        j.key("first_year").value(catches.first_year()).key("last_year").value(catches.last_year());
        j.key("recruits").numbers(rec).key("ssb_tonnes").numbers(ssb_t);
        j.key("fbar").numbers(fbar).key("catch").numbers(landed);
        if (tuned) {
            j.key("iterations").value(tuned->iterations).key("converged").value(tuned->converged);
            j.key("shrinkage_se").value(inputs.shrink);
            j.key("log_q").begin_object();
            for (std::size_t i = 0; i < indices.size(); ++i) {
                j.key(indices[i].name).numbers(tuned->log_q[i]);
            }
            j.end_object();
        }
        j.key("terminal_f").numbers(v.f.year(catches.last_year()));
        j.end_object().finish();
        return 0;
    }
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
    if (csv) {
        t.print_csv(out);
        return 0;
    }
    out << "Virtual population analysis of " << st.name << ", " << catches.first_year() << " to "
        << catches.last_year() << (pope ? " by Pope's approximation" : "") << "\n";
    if (tuned) {
        out << "  tuned to " << indices.size() << (indices.size() == 1 ? " index" : " indices")
            << " in " << tuned->iterations << " iterations"
            << (tuned->converged ? "" : ", without converging") << '\n';
        if (inputs.shrink > 0) {
            out << "  final year's F shrunk toward its mean of the " << o.shrink_years
                << " years before, with a log standard error of " << text::format(inputs.shrink, 2)
                << '\n';
        }
    }
    out << "  numbers in " << units::to_string(st.count) << ", biomass in tonnes\n\n";
    t.print(out);
    if (!run.sop.empty()) {
        out << "\nsum of products against reported landings"
            << (inputs.sop_correct ? ", catches corrected to match" : "") << '\n';
        Table sop;
        sop.column("year", Table::Align::left)
            .column("reported t")
            .column("catch x weight t")
            .column("ratio");
        for (const auto& y : run.sop) {
            sop.row({std::to_string(y.year), text::fixed(y.reported, 0), text::fixed(y.computed, 0),
                     text::fixed(y.ratio, 3)});
        }
        sop.print(out);
    }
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
    bool json = args.flag("json");
    auto ahead = args.number("project");
    auto future_catch = args.number("catch");
    if (ahead && (*ahead < 1 || *ahead != std::floor(*ahead))) {
        throw UsageError("--project takes a whole number of years");
    }
    if (future_catch && !ahead) {
        throw UsageError("--catch is the catch of the years --project looks ahead");
    }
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
    auto b_ratio = fit.b_ratio();
    auto f_ratio = fit.f_ratio(catches);
    // The Kobe quadrant of the final year, against Bmsy and Fmsy.
    bool overfished = b_ratio.back() < 1;
    bool overfishing = f_ratio.back() > 1;
    std::string kobe = overfished ? (overfishing ? "overfished and overfishing" : "overfished")
                                  : (overfishing ? "overfishing" : "healthy");
    if (json) {
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator()).key("model").value(to_string(o.model));
        j.key("r").value(fit.model.r).key("k").value(fit.model.k).key("q").value(fit.q);
        j.key("depletion").value(fit.depletion).key("msy").value(fit.model.msy());
        j.key("bmsy").value(fit.model.b_msy()).key("fmsy").value(fit.model.f_msy());
        j.key("sigma").value(fit.sigma).key("aic").value(fit.aic(parameters));
        std::vector<double> yrs(years.begin(), years.end());
        j.key("years").numbers(yrs).key("biomass").numbers(fit.biomass);
        j.key("b_over_bmsy").numbers(b_ratio).key("f_over_fmsy").numbers(f_ratio);
        j.key("status").value(kobe).end_object().finish();
        return 0;
    }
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
    const auto& b = b_ratio;
    const auto& f = f_ratio;
    for (std::size_t i = 0; i < years.size(); ++i) {
        bool seen = !std::isnan(index[i]);
        y.row({std::to_string(years[i]), text::format(catches[i], 1),
               text::fixed(fit.biomass[i], 0), text::fixed(b[i], 2), text::fixed(f[i], 2),
               seen ? text::format(index[i], 4) : "", text::format(fit.q * fit.biomass[i], 4),
               seen ? text::fixed(fit.residuals[i], 3) : ""});
    }
    y.print(out);
    out << "\n  in " << years.back() << " B/Bmsy " << text::fixed(b.back(), 2) << " and F/Fmsy "
        << text::fixed(f.back(), 2) << ": the stock is " << kobe << '\n';
    out << "  next year's biomass " << text::fixed(fit.biomass.back(), 0) << ", replacement yield "
        << text::fixed(fit.model.replacement_yield(fit.biomass.back()), 0) << '\n';
    if (ahead) {
        int n = static_cast<int>(*ahead);
        double c = future_catch.value_or(catches.back());
        std::vector<double> plan(static_cast<std::size_t>(n), c);
        int crashed = 0;
        auto path = fit.model.project(fit.biomass.back(), plan, &crashed);
        out << "\nprojected at a catch of " << text::format(c, 1) << " a year\n";
        Table p;
        p.column("year", Table::Align::left).column("biomass").column("B/Bmsy").column("F/Fmsy");
        for (int i = 0; i < n; ++i) {
            double bi = path[static_cast<std::size_t>(i)];
            p.row({std::to_string(years.back() + 1 + i), text::fixed(bi, 0),
                   text::fixed(bi / fit.model.b_msy(), 2),
                   text::fixed(c / bi / fit.model.f_msy(), 2)});
        }
        p.print(out);
        if (crashed > 0) {
            out << "  the catch is more than the stock can yield in " << crashed
                << " of the years\n";
        }
    }
    return 0;
}

int status_command(Args& args, Streams& io) {
    auto inputs = take_vpa_inputs(args);
    auto blim_tonnes = args.number("blim");
    auto basis_name = args.option("blim-from").value_or("hockey-stick");
    double sigma_b = args.number("sigma-b").value_or(0.2);
    double sigma_f = args.number("sigma-f").value_or(0.2);
    bool json = args.flag("json");
    auto files = args.finish(1, 1);
    auto& out = io.out;
    auto run = run_vpa(inputs, files[0], out);
    const auto& st = run.stock;
    double per_tonne = 1 / st.tonnes(1);

    // Pairs of spawning stock and the recruits it gave first-age years later.
    int lag = std::max(1, run.catches.first_age());
    auto rec = run.vpa.recruits();
    std::vector<double> ssb_pairs;
    std::vector<double> rec_pairs;
    for (std::size_t y = 0; y + static_cast<std::size_t>(lag) < rec.size(); ++y) {
        ssb_pairs.push_back(run.ssb[y]);
        rec_pairs.push_back(rec[y + static_cast<std::size_t>(lag)]);
    }
    double b_lim = 0;
    std::string basis;
    if (blim_tonnes) {
        b_lim = *blim_tonnes * per_tonne;
        basis = "given";
    } else if (text::iequals(basis_name, "bloss")) {
        b_lim = blim(ssb_pairs, rec_pairs, BlimBasis::bloss);
        basis = "Bloss, the lowest SSB observed";
    } else if (text::iequals(basis_name, "hockey-stick") || text::iequals(basis_name, "hockey")) {
        b_lim = blim(ssb_pairs, rec_pairs, BlimBasis::hockey_stick);
        basis = "the hockey stick break point";
    } else {
        throw UsageError("--blim-from takes hockey-stick or bloss");
    }
    StockRecruit sr;
    std::string sr_basis;
    if (st.recruitment) {
        sr = *st.recruitment;
        sr_basis = "the stock file's";
    } else {
        auto bh = fit_recruitment(ssb_pairs, rec_pairs, Recruitment::beverton_holt);
        auto hs = fit_recruitment(ssb_pairs, rec_pairs, Recruitment::hockey_stick);
        sr = bh.flat || hs.aic() < bh.aic() ? hs.relation : bh.relation;
        sr_basis = "fitted " + to_string(sr.model);
    }
    auto rp = reference_points(st.schedule, sr, b_lim, basis, sigma_b, sigma_f);
    double ssb = run.ssb.back();
    double f = run.fbar.back();
    auto now = status(rp, ssb, f);
    int year = run.catches.last_year();
    double advice_f = rp.fmsy * std::min(1.0, ssb / rp.msy_btrigger);
    if (json) {
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator()).key("stock").value(st.name);
        j.key("year").value(year).key("recruitment").value(sr_basis);
        j.key("blim_tonnes").value(st.tonnes(rp.blim)).key("blim_basis").value(basis);
        j.key("bpa_tonnes").value(st.tonnes(rp.bpa));
        j.key("msy_btrigger_tonnes").value(st.tonnes(rp.msy_btrigger));
        j.key("flim").value(rp.flim).key("fpa").value(rp.fpa).key("fmsy").value(rp.fmsy);
        j.key("fmsy_capped").value(rp.fmsy_capped);
        j.key("ssb_tonnes").value(st.tonnes(ssb)).key("fbar").value(f);
        j.key("status").value(now.kobe).key("below_blim").value(now.below_blim);
        j.key("above_fpa").value(now.above_fpa).key("advice_f").value(advice_f);
        j.end_object().finish();
        return 0;
    }
    out << "Status of " << st.name << " in " << year << ", from the VPA and " << sr_basis
        << " recruitment\n\n";
    Table t;
    t.column("reference point", Table::Align::left)
        .column("value")
        .column("basis", Table::Align::left);
    t.row({"Blim t", text::fixed(st.tonnes(rp.blim), 0), basis});
    t.row({"Bpa t", text::fixed(st.tonnes(rp.bpa), 0),
           "Blim exp(1.645 x " + text::format(sigma_b, 2) + ")"});
    t.row({"MSY Btrigger t", text::fixed(st.tonnes(rp.msy_btrigger), 0), "Bpa"});
    t.row({"Flim", text::fixed(rp.flim, 3), "equilibrium SSB at Blim"});
    t.row({"Fpa", text::fixed(rp.fpa, 3), "Flim / exp(1.645 x " + text::format(sigma_f, 2) + ")"});
    t.row(
        {"Fmsy", text::fixed(rp.fmsy, 3), rp.fmsy_capped ? "capped at Fpa" : "equilibrium yield"});
    t.print(out);
    out << "\n  SSB " << text::fixed(st.tonnes(ssb), 0) << " t, "
        << text::fixed(now.ssb_over_bpa, 2) << " of Bpa" << (now.below_blim ? ", below Blim" : "")
        << '\n';
    out << "  F" << st.fbar_from << "-" << st.fbar_to << " " << text::fixed(f, 3) << ", "
        << text::fixed(now.f_over_fmsy, 2) << " of Fmsy" << (now.above_fpa ? ", above Fpa" : "")
        << '\n';
    out << "  the stock is " << now.kobe << '\n';
    out << "  the advice rule would set F at " << text::fixed(advice_f, 3) << '\n';
    return 0;
}

int forecast_command(Args& args, Streams& io) {
    auto inputs = take_vpa_inputs(args);
    int recent = static_cast<int>(args.number("recent").value_or(3));
    bool json = args.flag("json");
    auto files = args.finish(1, 1);
    auto& out = io.out;
    auto run = run_vpa(inputs, files[0], out);
    const auto& st = run.stock;
    const auto& v = run.vpa;
    int last = run.catches.last_year();
    int years = static_cast<int>(run.catches.years());
    if (recent < 1 || recent > years) {
        throw UsageError("--recent must be from 1 to the years of the catch");
    }
    ForecastSetup p;
    p.schedule = st.schedule;
    p.fbar_from = st.fbar_from;
    p.fbar_to = st.fbar_to;
    // Status quo: the mean F at age of the recent years and their mean F-bar.
    std::size_t ages = run.catches.ages();
    p.selectivity.assign(ages, 0);
    for (int y = last - recent + 1; y <= last; ++y) {
        auto f = v.f.year(y);
        for (std::size_t i = 0; i < ages; ++i) {
            p.selectivity[i] += f[i] / recent;
        }
        p.f_status_quo += run.fbar[static_cast<std::size_t>(y - run.catches.first_year())] / recent;
    }
    // Recruitment: the geometric mean leaving out the last two years, which the data barely see.
    auto rec = v.recruits();
    double logs = 0;
    int counted = 0;
    for (std::size_t i = 0; i + 2 < rec.size(); ++i) {
        if (rec[i] > 0) {
            logs += std::log(rec[i]);
            ++counted;
        }
    }
    p.recruits = counted > 0 ? std::exp(logs / counted) : rec.back();
    // Survivors of the final year into the intermediate one.
    auto n = v.n.year(last);
    auto f = v.f.year(last);
    p.start.assign(ages, 0);
    for (std::size_t i = 0; i < ages; ++i) {
        double left =
            n[i] *
            std::exp(-(f[i] + run.m.at(last, run.catches.first_age() + static_cast<int>(i))));
        if (i + 1 < ages) {
            p.start[i + 1] += left;
        } else if (run.catches.plus_group()) {
            p.start[i] += left;
        }
    }
    p.start[0] = p.recruits;
    std::vector<NamedF> named;
    AgeSchedule fished = st.schedule;
    double fbar_sel = 0;
    for (int a = st.fbar_from; a <= st.fbar_to; ++a) {
        fbar_sel += p.selectivity[static_cast<std::size_t>(a - st.schedule.first_age)];
    }
    fbar_sel /= st.fbar_to - st.fbar_from + 1;
    for (std::size_t i = 0; i < ages; ++i) {
        fished.selectivity[i] = fbar_sel > 0 ? p.selectivity[i] / fbar_sel : 0;
    }
    try {
        named.push_back({"F0.1", f_01(fished)});
    } catch (const EstimateError&) {
        // A flat yield curve has no F0.1; leave it out of the table.
    }
    if (st.recruitment) {
        named.push_back({"Fmsy", msy(fished, *st.recruitment).f_msy});
    }
    auto fc = short_term_forecast(p, {0, 0.5, 0.75, 1, 1.25, 1.5}, named);
    if (json) {
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator()).key("stock").value(st.name);
        j.key("assessment_year").value(last).key("f_status_quo").value(p.f_status_quo);
        j.key("recruits").value(p.recruits);
        j.key("intermediate_catch_tonnes").value(st.tonnes(fc.intermediate_catch));
        j.key("ssb_advice_year_tonnes").value(st.tonnes(fc.ssb_advice_year));
        j.key("options").begin_array();
        for (const auto& o : fc.options) {
            j.begin_object().key("basis").value(o.basis).key("f").value(o.f);
            j.key("catch_tonnes").value(st.tonnes(o.catch_weight));
            j.key("ssb_after_tonnes").value(st.tonnes(o.ssb_after));
            j.key("ssb_change").value(o.ssb_change).end_object();
        }
        j.end_array().end_object().finish();
        return 0;
    }
    out << "Short-term forecast of " << st.name << " from the VPA to " << last << "\n";
    out << "  intermediate year " << last + 1 << " at status quo F "
        << text::fixed(p.f_status_quo, 3) << " (mean of " << recent << " years): catch "
        << text::fixed(st.tonnes(fc.intermediate_catch), 0) << " t\n";
    out << "  recruitment assumed " << text::fixed(p.recruits, 0) << " "
        << units::to_string(st.count) << " a year, SSB in " << last + 2 << " "
        << text::fixed(st.tonnes(fc.ssb_advice_year), 0) << " t before fishing\n\n";
    Table t;
    t.column("basis", Table::Align::left)
        .column("F" + std::to_string(st.fbar_from) + "-" + std::to_string(st.fbar_to))
        .column("catch " + std::to_string(last + 2) + " t")
        .column("SSB " + std::to_string(last + 3) + " t")
        .column("SSB change");
    for (const auto& o : fc.options) {
        t.row({o.basis, text::fixed(o.f, 3), text::fixed(st.tonnes(o.catch_weight), 0),
               text::fixed(st.tonnes(o.ssb_after), 0), text::fixed(100 * o.ssb_change, 1) + "%"});
    }
    t.print(out);
    return 0;
}

}  // namespace ow::cli
