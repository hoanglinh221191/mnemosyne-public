#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace mnemo::io {

// A small JSON value for the coefficient and result files of the analyses: objects keep their keys in the order
// they were added (or read). Numbers are doubles; whole numbers up to 2^53 are written without a fraction. A
// double is written as the shortest text that reads back to the same bits (std::to_chars), so a file written and
// read again gives the same numbers. A NaN or an infinity, which JSON lacks, is written as null.
class Json {
public:
    using Array = std::vector<Json>;
    using Object = std::vector<std::pair<std::string, Json>>;

    Json() = default;  // null
    Json(std::nullptr_t) {}
    Json(bool value) : value_(value) {}
    Json(double value) : value_(value) {}
    Json(int value) : value_(static_cast<double>(value)) {}
    Json(std::int64_t value) : value_(static_cast<double>(value)) {}
    Json(std::uint64_t value) : value_(static_cast<double>(value)) {}
    Json(std::uint32_t value) : value_(static_cast<double>(value)) {}
    Json(const char* value) : value_(std::string(value)) {}
    Json(std::string value) : value_(std::move(value)) {}
    Json(Array value) : value_(std::move(value)) {}
    Json(Object value) : value_(std::move(value)) {}

    [[nodiscard]] static Json array() { return Json(Array{}); }
    [[nodiscard]] static Json object() { return Json(Object{}); }
    template <typename T>
    [[nodiscard]] static Json array_of(const std::vector<T>& values) {
        Array out;
        out.reserve(values.size());
        for (const T& v : values) {
            out.emplace_back(v);
        }
        return Json(std::move(out));
    }

    [[nodiscard]] bool is_null() const noexcept { return std::holds_alternative<std::monostate>(value_); }
    [[nodiscard]] bool is_number() const noexcept { return std::holds_alternative<double>(value_); }
    [[nodiscard]] bool is_string() const noexcept { return std::holds_alternative<std::string>(value_); }
    [[nodiscard]] bool is_array() const noexcept { return std::holds_alternative<Array>(value_); }
    [[nodiscard]] bool is_object() const noexcept { return std::holds_alternative<Object>(value_); }

    // Accessors throw std::invalid_argument naming the expected type when the value is of another type.
    [[nodiscard]] double number() const;
    [[nodiscard]] bool boolean() const;
    [[nodiscard]] const std::string& string() const;
    [[nodiscard]] const Array& items() const;
    [[nodiscard]] const Object& members() const;
    // A member of an object; throws std::invalid_argument when the key is absent.
    [[nodiscard]] const Json& at(std::string_view key) const;
    [[nodiscard]] const Json* find(std::string_view key) const noexcept;
    // A number, or NaN for null (how the writer stores a NaN or an infinity).
    [[nodiscard]] double number_or_nan() const;
    [[nodiscard]] std::vector<double> numbers() const;  // an array of numbers (null read as NaN)

    // Appends to an array, or sets a key of an object (replacing an existing one in place).
    Json& push(Json value);
    Json& set(std::string key, Json value);

    // Indented text, two spaces per level, arrays of numbers on one line.
    [[nodiscard]] std::string dump() const;

private:
    void dump_to(std::string& out, int depth) const;

    std::variant<std::monostate, bool, double, std::string, Array, Object> value_;
};

// Parses JSON text (RFC 8259; also NaN, Infinity and -Infinity as Python's json module writes them). Throws
// std::invalid_argument with the byte offset of the first error.
[[nodiscard]] Json parse_json(std::string_view text);

// The shortest round-trip text of a double, "null" for a NaN or an infinity.
[[nodiscard]] std::string json_number(double value);

}  // namespace mnemo::io
