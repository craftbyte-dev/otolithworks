#include "otolithworks/sheet.hpp"

#include <fstream>
#include <iterator>
#include <sstream>

#include "otolithworks/error.hpp"
#include "otolithworks/text.hpp"

namespace ow {

namespace {

constexpr std::string_view bom = "\xEF\xBB\xBF";

/// The fields of one row. A quoted field keeps its commas and reads "" as one quote.
std::vector<std::string> split_row(std::string_view line, int number) {
    std::vector<std::string> out;
    std::string field;
    bool quoted = false;
    bool was_quoted = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        char c = line[i];
        if (quoted) {
            if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') {
                field += '"';
                ++i;
            } else if (c == '"') {
                quoted = false;
            } else {
                field += c;
            }
        } else if (c == '"') {
            quoted = true;
            was_quoted = true;
        } else if (c == ',') {
            out.push_back(was_quoted ? field : std::string(text::trim(field)));
            field.clear();
            was_quoted = false;
        } else {
            field += c;
        }
    }
    if (quoted) {
        throw InputError("a quote is never closed", number);
    }
    out.push_back(was_quoted ? field : std::string(text::trim(field)));
    return out;
}

}  // namespace

std::string read_file(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw InputError("cannot open " + path.string());
    }
    std::string s{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    return s;
}

std::string column_key(std::string_view name) {
    std::string out = text::lower(text::trim(name));
    for (char& c : out) {
        if (c == ' ' || c == '-') {
            c = '_';
        }
    }
    return out;
}

Sheet Sheet::parse(std::string_view input) {
    if (input.substr(0, bom.size()) == bom) {
        input.remove_prefix(bom.size());
    }
    Sheet s;
    bool have_header = false;
    int number = 0;
    std::size_t start = 0;
    while (start <= input.size()) {
        auto end = input.find('\n', start);
        if (end == std::string_view::npos) {
            end = input.size();
        }
        std::string_view line = text::trim(input.substr(start, end - start));
        ++number;
        start = end + 1;
        if (line.empty() || line.front() == '#') {
            continue;
        }
        auto fields = split_row(line, number);
        if (!have_header) {
            for (std::size_t i = 0; i < fields.size(); ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    if (column_key(fields[i]) == column_key(fields[j])) {
                        throw InputError("the header names " + fields[i] + " twice", number);
                    }
                }
            }
            s.header_ = std::move(fields);
            have_header = true;
            continue;
        }
        while (fields.size() > s.header_.size() && fields.back().empty()) {
            fields.pop_back();
        }
        if (fields.size() > s.header_.size()) {
            throw InputError("the row has " + std::to_string(fields.size()) +
                                 " fields but the header names " + std::to_string(s.header_.size()),
                             number);
        }
        s.rows_.push_back(std::move(fields));
        s.lines_.push_back(number);
    }
    if (!have_header) {
        throw InputError("the sheet has no header row");
    }
    return s;
}

Sheet Sheet::read(const std::filesystem::path& path) {
    auto name = path.filename().string();
    try {
        Sheet s = parse(read_file(path));
        s.source_ = name;
        return s;
    } catch (const InputError& e) {
        throw e.from(name);
    }
}

std::optional<std::size_t> Sheet::column(std::initializer_list<std::string_view> names) const {
    for (auto name : names) {
        auto key = column_key(name);
        for (std::size_t i = 0; i < header_.size(); ++i) {
            if (column_key(header_[i]) == key) {
                return i;
            }
        }
    }
    return std::nullopt;
}

std::size_t Sheet::need(std::initializer_list<std::string_view> names,
                        std::string_view what) const {
    if (auto c = column(names)) {
        return *c;
    }
    std::string message = "the sheet has no " + std::string(what) + " column (";
    bool first = true;
    for (auto name : names) {
        message += (first ? "" : ", ") + std::string(name);
        first = false;
    }
    throw InputError(message + ")", 0, source_);
}

std::string_view Sheet::cell(std::size_t row, std::size_t column) const {
    const auto& r = rows_.at(row);
    return column < r.size() ? std::string_view(r[column]) : std::string_view();
}

double Sheet::number(std::size_t row, std::size_t column) const {
    auto value = maybe_number(row, column);
    if (!value) {
        throw InputError(header_.at(column) + " is blank", line(row), source_);
    }
    return *value;
}

std::optional<double> Sheet::maybe_number(std::size_t row, std::size_t column) const {
    auto c = cell(row, column);
    if (c.empty()) {
        return std::nullopt;
    }
    auto value = text::number(c);
    if (!value) {
        throw InputError(header_.at(column) + " is not a number: " + std::string(c), line(row),
                         source_);
    }
    return value;
}

int Sheet::integer(std::size_t row, std::size_t column) const {
    auto c = cell(row, column);
    auto value = text::integer(c);
    if (!value) {
        throw InputError(header_.at(column) + " is not a whole number: " + std::string(c),
                         line(row), source_);
    }
    return *value;
}

}  // namespace ow
