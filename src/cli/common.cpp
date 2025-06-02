#include "common.hpp"

#include <iterator>
#include <optional>
#include <string>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"
#include "otolithworks/version.hpp"

namespace ow::cli {

std::string generator() {
    return std::string("otolithworks ") + ow::version;
}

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

void warn_unused(const Stock& st, std::ostream& out) {
    for (const auto& u : st.unused) {
        out << "warning: the stock file's " << u << " is not a setting otolithworks reads\n";
    }
}

}  // namespace ow::cli
