#include "io/json.hpp"

#include <charconv>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <system_error>

namespace mnemo::io {
namespace {

void escape_to(std::string& out, std::string_view text) {
    out += '"';
    for (const char c : text) {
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
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (static_cast<unsigned char>(c) < 0x20) {
                out += std::format("\\u{:04x}", static_cast<unsigned>(static_cast<unsigned char>(c)));
            } else {
                out += c;
            }
        }
    }
    out += '"';
}

class Parser {
public:
    explicit Parser(std::string_view text) : text_(text) {}

    Json document() {
        Json value = parse_value(0);
        skip_space();
        if (pos_ != text_.size()) {
            fail("text after the value");
        }
        return value;
    }

private:
    [[noreturn]] void fail(std::string_view what) const {
        throw std::invalid_argument(std::format("JSON: {} at byte {}", what, pos_));
    }

    void skip_space() {
        while (pos_ < text_.size() &&
               (text_[pos_] == ' ' || text_[pos_] == '\t' || text_[pos_] == '\n' || text_[pos_] == '\r')) {
            ++pos_;
        }
    }

    bool take(std::string_view word) {
        if (text_.substr(pos_, word.size()) == word) {
            pos_ += word.size();
            return true;
        }
        return false;
    }

    Json parse_value(int depth) {
        if (depth > 256) {
            fail("nesting too deep");
        }
        skip_space();
        if (pos_ >= text_.size()) {
            fail("unexpected end");
        }
        const char c = text_[pos_];
        if (c == '{') {
            ++pos_;
            Json out = Json::object();
            skip_space();
            if (take("}")) {
                return out;
            }
            while (true) {
                skip_space();
                if (pos_ >= text_.size() || text_[pos_] != '"') {
                    fail("expected a key");
                }
                std::string key = parse_string();
                skip_space();
                if (!take(":")) {
                    fail("expected ':'");
                }
                out.set(std::move(key), parse_value(depth + 1));
                skip_space();
                if (take("}")) {
                    return out;
                }
                if (!take(",")) {
                    fail("expected ',' or '}'");
                }
            }
        }
        if (c == '[') {
            ++pos_;
            Json out = Json::array();
            skip_space();
            if (take("]")) {
                return out;
            }
            while (true) {
                out.push(parse_value(depth + 1));
                skip_space();
                if (take("]")) {
                    return out;
                }
                if (!take(",")) {
                    fail("expected ',' or ']'");
                }
            }
        }
        if (c == '"') {
            return Json(parse_string());
        }
        if (take("true")) {
            return Json(true);
        }
        if (take("false")) {
            return Json(false);
        }
        if (take("null")) {
            return Json(nullptr);
        }
        if (take("NaN")) {
            return Json(std::numeric_limits<double>::quiet_NaN());
        }
        if (take("Infinity")) {
            return Json(std::numeric_limits<double>::infinity());
        }
        if (take("-Infinity")) {
            return Json(-std::numeric_limits<double>::infinity());
        }
        return Json(parse_number());
    }

    double parse_number() {
        const std::size_t start = pos_;
        while (pos_ < text_.size()) {
            const char c = text_[pos_];
            if ((c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.' || c == 'e' || c == 'E') {
                ++pos_;
            } else {
                break;
            }
        }
        double value = 0.0;
        const char* first = text_.data() + start;
        const char* last = text_.data() + pos_;
        const auto [end, error] = std::from_chars(first, last, value);
        if (start == pos_ || error != std::errc{} || end != last) {
            pos_ = start;
            fail("bad number");
        }
        return value;
    }

    std::string parse_string() {
        ++pos_;  // the opening quote
        std::string out;
        while (true) {
            if (pos_ >= text_.size()) {
                fail("unterminated string");
            }
            const char c = text_[pos_++];
            if (c == '"') {
                return out;
            }
            if (c != '\\') {
                out += c;
                continue;
            }
            if (pos_ >= text_.size()) {
                fail("unterminated escape");
            }
            const char e = text_[pos_++];
            switch (e) {
            case '"':
            case '\\':
            case '/':
                out += e;
                break;
            case 'b':
                out += '\b';
                break;
            case 'f':
                out += '\f';
                break;
            case 'n':
                out += '\n';
                break;
            case 'r':
                out += '\r';
                break;
            case 't':
                out += '\t';
                break;
            case 'u': {
                if (pos_ + 4 > text_.size()) {
                    fail("short \\u escape");
                }
                unsigned code = 0;
                const auto [end, error] = std::from_chars(text_.data() + pos_, text_.data() + pos_ + 4, code, 16);
                if (error != std::errc{} || end != text_.data() + pos_ + 4) {
                    fail("bad \\u escape");
                }
                pos_ += 4;
                // UTF-8 of a code unit of the BMP; a surrogate pair is kept as two 3-byte units.
                if (code < 0x80) {
                    out += static_cast<char>(code);
                } else if (code < 0x800) {
                    out += static_cast<char>(0xC0 | (code >> 6U));
                    out += static_cast<char>(0x80 | (code & 0x3FU));
                } else {
                    out += static_cast<char>(0xE0 | (code >> 12U));
                    out += static_cast<char>(0x80 | ((code >> 6U) & 0x3FU));
                    out += static_cast<char>(0x80 | (code & 0x3FU));
                }
                break;
            }
            default:
                fail("bad escape");
            }
        }
    }

    std::string_view text_;
    std::size_t pos_ = 0;
};

}  // namespace

std::string json_number(double value) {
    if (!std::isfinite(value)) {
        return "null";
    }
    if (value == 0.0 && std::signbit(value)) {
        return "-0.0";
    }
    if (value == std::trunc(value) && std::abs(value) < 9007199254740992.0) {
        return std::format("{}", static_cast<std::int64_t>(value));
    }
    char buffer[64];
    const auto [end, error] = std::to_chars(buffer, buffer + sizeof(buffer), value);
    (void)error;
    return std::string(buffer, end);
}

double Json::number() const {
    if (const double* v = std::get_if<double>(&value_)) {
        return *v;
    }
    throw std::invalid_argument("JSON: a number was expected");
}

bool Json::boolean() const {
    if (const bool* v = std::get_if<bool>(&value_)) {
        return *v;
    }
    throw std::invalid_argument("JSON: true or false was expected");
}

const std::string& Json::string() const {
    if (const std::string* v = std::get_if<std::string>(&value_)) {
        return *v;
    }
    throw std::invalid_argument("JSON: a string was expected");
}

const Json::Array& Json::items() const {
    if (const Array* v = std::get_if<Array>(&value_)) {
        return *v;
    }
    throw std::invalid_argument("JSON: an array was expected");
}

const Json::Object& Json::members() const {
    if (const Object* v = std::get_if<Object>(&value_)) {
        return *v;
    }
    throw std::invalid_argument("JSON: an object was expected");
}

const Json* Json::find(std::string_view key) const noexcept {
    if (const Object* v = std::get_if<Object>(&value_)) {
        for (const auto& [name, value] : *v) {
            if (name == key) {
                return &value;
            }
        }
    }
    return nullptr;
}

const Json& Json::at(std::string_view key) const {
    if (const Json* value = find(key)) {
        return *value;
    }
    throw std::invalid_argument(std::format("JSON: no key \"{}\"", key));
}

double Json::number_or_nan() const {
    return is_null() ? std::numeric_limits<double>::quiet_NaN() : number();
}

std::vector<double> Json::numbers() const {
    std::vector<double> out;
    for (const Json& item : items()) {
        out.push_back(item.number_or_nan());
    }
    return out;
}

Json& Json::push(Json value) {
    if (is_null()) {
        value_ = Array{};
    }
    Array* array = std::get_if<Array>(&value_);
    if (array == nullptr) {
        throw std::invalid_argument("JSON: push on a value that is not an array");
    }
    array->push_back(std::move(value));
    return array->back();
}

Json& Json::set(std::string key, Json value) {
    if (is_null()) {
        value_ = Object{};
    }
    Object* object = std::get_if<Object>(&value_);
    if (object == nullptr) {
        throw std::invalid_argument("JSON: set on a value that is not an object");
    }
    for (auto& [name, existing] : *object) {
        if (name == key) {
            existing = std::move(value);
            return existing;
        }
    }
    object->emplace_back(std::move(key), std::move(value));
    return object->back().second;
}

void Json::dump_to(std::string& out, int depth) const {
    const auto indent = [&](int d) {
        out += '\n';
        out.append(static_cast<std::size_t>(2 * d), ' ');
    };
    if (is_null()) {
        out += "null";
    } else if (const bool* b = std::get_if<bool>(&value_)) {
        out += *b ? "true" : "false";
    } else if (const double* d = std::get_if<double>(&value_)) {
        out += json_number(*d);
    } else if (const std::string* s = std::get_if<std::string>(&value_)) {
        escape_to(out, *s);
    } else if (const Array* a = std::get_if<Array>(&value_)) {
        bool flat = true;
        for (const Json& item : *a) {
            flat = flat && (item.is_number() || item.is_null());
        }
        out += '[';
        for (std::size_t i = 0; i < a->size(); ++i) {
            if (i > 0) {
                out += flat ? ", " : ",";
            }
            if (!flat) {
                indent(depth + 1);
            }
            (*a)[i].dump_to(out, depth + 1);
        }
        if (!flat && !a->empty()) {
            indent(depth);
        }
        out += ']';
    } else if (const Object* o = std::get_if<Object>(&value_)) {
        out += '{';
        for (std::size_t i = 0; i < o->size(); ++i) {
            if (i > 0) {
                out += ',';
            }
            indent(depth + 1);
            escape_to(out, (*o)[i].first);
            out += ": ";
            (*o)[i].second.dump_to(out, depth + 1);
        }
        if (!o->empty()) {
            indent(depth);
        }
        out += '}';
    }
}

std::string Json::dump() const {
    std::string out;
    dump_to(out, 0);
    out += '\n';
    return out;
}

Json parse_json(std::string_view text) { return Parser(text).document(); }

}  // namespace mnemo::io
