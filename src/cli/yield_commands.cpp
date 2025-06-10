#include <algorithm>
#include <cmath>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "commands.hpp"
#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/json.hpp"
#include "otolithworks/per_recruit.hpp"
#include "otolithworks/recruitment.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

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

}  // namespace

int ypr_command(Args& args, Streams& io) {
    double top = args.number("fmax").value_or(2);
    double step = args.number("step").value_or(0.1);
    bool show = args.flag("schedule");
    bool csv = args.flag("csv");
    bool json = args.flag("json");
    auto files = args.finish(1, 1);
    if (!(top > 0) || !(step > 0)) {
        throw UsageError("--fmax and --step must be positive");
    }
    auto st = read_stock(files[0]);
    auto& out = io.out;
    const auto& s = st.schedule;
    int steps = static_cast<int>(std::floor(top / step + 1e-9));
    std::vector<PerRecruit> curve;
    for (int i = 0; i <= steps; ++i) {
        curve.push_back(per_recruit(s, step * i));
    }
    std::vector<std::pair<std::string, std::optional<double>>> points;
    points.emplace_back("Fmax", f_max(s));
    try {
        points.emplace_back("F0.1", f_01(s));
    } catch (const EstimateError&) {
        points.emplace_back("F0.1", std::nullopt);
    }
    for (double target : {0.40, 0.35, 0.30, 0.20}) {
        std::string name = "F" + text::format(100 * target, 0) + "%";
        try {
            points.emplace_back(name, f_spr(s, target));
        } catch (const EstimateError&) {
            points.emplace_back(name, std::nullopt);
        }
    }
    if (json) {
        JsonWriter j(out);
        j.begin_object().key("generator").value(generator()).key("stock").value(st.name);
        j.key("curve").begin_array();
        for (const auto& r : curve) {
            j.begin_object().key("f").value(r.f).key("yield_per_recruit").value(r.yield);
            j.key("ssb_per_recruit").value(r.ssb).key("spr").value(r.spr).end_object();
        }
        j.end_array().key("reference_points").begin_object();
        for (const auto& [name, f] : points) {
            j.key(name);
            if (f) {
                j.value(*f);
            } else {
                j.null();
            }
        }
        j.end_object().end_object().finish();
        return 0;
    }
    Table t;
    t.column("F").column("yield/R").column("catch/R").column("SSB/R").column("SPR");
    for (const auto& r : curve) {
        t.row({text::fixed(r.f, 2), text::fixed(r.yield, 2), text::fixed(r.catch_numbers, 4),
               text::fixed(r.ssb, 1), text::fixed(r.spr, 3)});
    }
    if (csv) {
        t.print_csv(out);
        return 0;
    }
    warn_unused(st, out);
    out << "Per recruit analysis of " << st.name << "\n";
    if (show) {
        out << '\n';
        print_schedule(s, out);
    }
    out << '\n';
    t.print(out);
    out << "\nreference points\n";
    Table ref;
    ref.column("", Table::Align::left).column("F").column("yield/R").column("SPR");
    for (const auto& [name, f] : points) {
        if (!f) {
            ref.row({name, "none", "", ""});
            continue;
        }
        auto r = per_recruit(s, *f);
        ref.row({name, text::fixed(*f, 3), text::fixed(r.yield, 2), text::fixed(r.spr, 3)});
    }
    ref.print(out);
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
        t.row({to_string(f.relation.model), text::significant(f.relation.a, 4),
               text::significant(f.relation.b, 4), text::fixed(f.sigma, 3), text::fixed(f.rho, 3),
               text::fixed(f.aic(), 2)});
    }
    t.print(out);
    const auto& best = *std::min_element(
        fits.begin(), fits.end(), [](const auto& x, const auto& y) { return x.aic() < y.aic(); });
    if (fits.size() > 1) {
        out << "\n  lowest AIC: " << to_string(best.relation.model) << '\n';
    }
    for (const auto& f : fits) {
        if (f.flat) {
            out << "  Beverton-Holt has run to its ceiling of "
                << text::format(f.relation.a / f.relation.b, 0)
                << ": these years show no relation of recruitment to spawning stock\n";
        }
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

}  // namespace ow::cli
