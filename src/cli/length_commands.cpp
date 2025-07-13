#include <cmath>
#include <optional>
#include <string>
#include <vector>

#include "commands.hpp"
#include "otolithworks/age_length_key.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/growth.hpp"
#include "otolithworks/length_based.hpp"
#include "otolithworks/length_frequency.hpp"
#include "otolithworks/sheet.hpp"
#include "otolithworks/stock.hpp"
#include "otolithworks/table.hpp"
#include "otolithworks/text.hpp"

namespace ow::cli {

namespace {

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

}  // namespace

int alk_command(Args& args, Streams& io) {
    auto classes = classes_of(args);
    bool fill = args.flag("fill");
    bool show_key = args.flag("key");
    bool csv = args.flag("csv");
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
    if (csv) {
        Table c;
        c.column("age").column("numbers").column("proportion").column("se");
        for (std::size_t i = 0; i < comp.numbers.size(); ++i) {
            c.row({std::to_string(comp.min_age + static_cast<int>(i)),
                   text::fixed(comp.numbers[i], 3), text::fixed(comp.proportions[i], 5),
                   text::fixed(comp.se[i], 5)});
        }
        c.print_csv(out);
        return 0;
    }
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
    bool csv = args.flag("csv");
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
    Table t;
    t.column("length", Table::Align::left).column("fish").column("percent").column("cumulative");
    double running = 0;
    for (int i = f.first(); i <= f.last(); ++i) {
        running += f.at(i);
        t.row({text::format(classes.lower(i), 2), text::format(f.at(i), 1),
               text::fixed(100 * f.at(i) / f.total(), 1),
               text::fixed(100 * running / f.total(), 1)});
    }
    if (csv) {
        t.print_csv(out);
        return 0;
    }
    out << "Length frequency of " << text::format(f.total(), 1) << " fish\n\n";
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
        auto pw = powell_wetherall(f, full);
        out << "  Powell-Wetherall            Linf " << text::fixed(pw.linf, 1) << ", Z/K "
            << text::fixed(pw.z_over_k, 2) << ", Z " << text::fixed(pw.z_over_k * *k, 3)
            << " at the stock's K\n";
    } catch (const EstimateError& e) {
        out << "  Powell-Wetherall            " << e.what() << '\n';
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

}  // namespace ow::cli
