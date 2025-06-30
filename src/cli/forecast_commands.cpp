#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/equilibrium.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/per_recruit.hpp"
#include "otolithworks/projection.hpp"
#include "otolithworks/recruitment.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/simulate.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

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

}  // namespace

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
    setup.recruitment_rho = st.recruitment_rho;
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

}  // namespace ow::cli
