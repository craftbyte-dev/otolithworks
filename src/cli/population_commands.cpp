#include <cmath>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/depletion.hpp"
#include "otolithworks/mark_recapture.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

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

}  // namespace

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

}  // namespace ow::cli
