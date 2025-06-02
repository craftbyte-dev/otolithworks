#include "otolithworks/json.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace ow {

std::string json_quote(std::string_view s) {
    std::string out = "\"";
    for (char c : s) {
        switch (c) {
            case '"':
                out += "\\\"";
                break;
            case '\\':
                out += "\\\\";
                break;
            case '\n':
                out += "\\n";
                break;
            case '\t':
                out += "\\t";
                break;
            case '\r':
                out += "\\r";
                break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buffer[8];
                    std::snprintf(buffer, sizeof buffer, "\\u%04x", static_cast<unsigned>(c));
                    out += buffer;
                } else {
                    out += c;
                }
        }
    }
    return out + "\"";
}

void JsonWriter::newline() {
    out_ << '\n' << std::string(2 * stack_.size(), ' ');
}

void JsonWriter::before_value() {
    if (done_) {
        throw std::logic_error("the JSON document is already finished");
    }
    if (stack_.empty()) {
        return;
    }
    auto& top = stack_.back();
    if (top.scope == Scope::object) {
        if (!top.want_value) {
            throw std::logic_error("a JSON object needs a key before each value");
        }
        top.want_value = false;
        return;
    }
    if (!top.empty) {
        out_ << ',';
    }
    top.empty = false;
    newline();
}

JsonWriter& JsonWriter::begin_object() {
    before_value();
    out_ << '{';
    stack_.push_back({Scope::object});
    return *this;
}

JsonWriter& JsonWriter::end_object() {
    if (stack_.empty() || stack_.back().scope != Scope::object || stack_.back().want_value) {
        throw std::logic_error("no JSON object to close here");
    }
    bool empty = stack_.back().empty;
    stack_.pop_back();
    if (!empty) {
        newline();
    }
    out_ << '}';
    return *this;
}

JsonWriter& JsonWriter::begin_array() {
    before_value();
    out_ << '[';
    stack_.push_back({Scope::array});
    return *this;
}

JsonWriter& JsonWriter::end_array() {
    if (stack_.empty() || stack_.back().scope != Scope::array) {
        throw std::logic_error("no JSON array to close here");
    }
    bool empty = stack_.back().empty;
    stack_.pop_back();
    if (!empty) {
        newline();
    }
    out_ << ']';
    return *this;
}

JsonWriter& JsonWriter::key(std::string_view k) {
    if (stack_.empty() || stack_.back().scope != Scope::object || stack_.back().want_value) {
        throw std::logic_error("a JSON key belongs inside an object, before a value");
    }
    auto& top = stack_.back();
    if (!top.empty) {
        out_ << ',';
    }
    top.empty = false;
    newline();
    out_ << json_quote(k) << ": ";
    top.want_value = true;
    return *this;
}

JsonWriter& JsonWriter::value(std::string_view s) {
    before_value();
    out_ << json_quote(s);
    return *this;
}

JsonWriter& JsonWriter::value(double v) {
    before_value();
    if (!std::isfinite(v)) {
        out_ << "null";
        return *this;
    }
    char buffer[32];
    std::snprintf(buffer, sizeof buffer, "%.10g", v);
    out_ << buffer;
    return *this;
}

JsonWriter& JsonWriter::value(int v) {
    before_value();
    out_ << v;
    return *this;
}

JsonWriter& JsonWriter::value(bool v) {
    before_value();
    out_ << (v ? "true" : "false");
    return *this;
}

JsonWriter& JsonWriter::null() {
    before_value();
    out_ << "null";
    return *this;
}

JsonWriter& JsonWriter::numbers(std::span<const double> values) {
    before_value();
    out_ << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i > 0) {
            out_ << ", ";
        }
        if (std::isfinite(values[i])) {
            char buffer[32];
            std::snprintf(buffer, sizeof buffer, "%.10g", values[i]);
            out_ << buffer;
        } else {
            out_ << "null";
        }
    }
    out_ << ']';
    return *this;
}

void JsonWriter::finish() {
    if (!stack_.empty()) {
        throw std::logic_error("the JSON document has something still open");
    }
    out_ << '\n';
    done_ = true;
}

}  // namespace ow
