#include <algorithm>
#include <optional>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/age_reading.hpp"
#include "otolithworks/back_calculation.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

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

}  // namespace

int precision_command(Args& args, Streams& io) {
    auto named = args.option("readers");
    bool matrix = args.flag("error-matrix");
    bool by_age = args.flag("by-age");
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
    out << "  Chang's D         " << text::fixed(chang_d(p, cols.size()), 2) << "%\n";
    if (by_age) {
        out << "\nprecision by mean age\n";
        Table a;
        a.column("age").column("otoliths").column("exact").column("CV");
        for (const auto& row : precision_by_age(readings)) {
            a.row({std::to_string(row.age), std::to_string(row.fish),
                   text::fixed(100 * row.exact, 1) + "%", text::fixed(row.cv, 1) + "%"});
        }
        a.print(out);
    }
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
    if (matrix) {
        auto err = ageing_error(one, two);
        out << "\nageing error of " << h[cols[1]] << " with " << h[cols[0]]
            << " as the reference: the share of each age read as each age\n";
        Table m;
        m.column("true");
        for (int a = err.first; a <= err.last(); ++a) {
            m.column(std::to_string(a));
        }
        for (std::size_t i = 0; i < err.p.size(); ++i) {
            std::vector<std::string> row{std::to_string(err.first + static_cast<int>(i))};
            for (double v : err.p[i]) {
                row.push_back(v > 0 ? text::fixed(v, 2) : "");
            }
            m.row(row);
        }
        m.print(out);
    }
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

}  // namespace ow::cli
