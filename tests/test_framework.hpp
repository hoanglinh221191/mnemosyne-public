#pragma once

// A minimal test registry: MNEMO_TEST(name) { ... } registers a test, CHECK* report a failure by
// throwing, and note() attaches a line printed under the test's result.
#include <cmath>
#include <format>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mnemo::test {

struct Case {
    const char* name;
    void (*body)();
};

std::vector<Case>& registry();
std::vector<std::string>& notes();

struct Registrar {
    Registrar(const char* name, void (*body)()) { registry().push_back({name, body}); }
};

struct Failure : std::runtime_error {
    using std::runtime_error::runtime_error;
};

[[noreturn]] inline void fail(const char* file, int line, const std::string& what) {
    throw Failure(std::format("{}:{}: {}", file, line, what));
}

inline void note(std::string message) { notes().push_back(std::move(message)); }

}  // namespace mnemo::test

#define MNEMO_TEST(name)                                                       \
    static void name();                                                        \
    static const ::mnemo::test::Registrar name##_registrar{#name, &name};      \
    static void name()

#define CHECK(condition)                                                                   \
    do {                                                                                   \
        if (!(condition)) {                                                                \
            ::mnemo::test::fail(__FILE__, __LINE__, "CHECK(" #condition ") failed");       \
        }                                                                                  \
    } while (false)

#define CHECK_NEAR(actual, expected, tolerance)                                                          \
    do {                                                                                                 \
        const double mnemo_actual = (actual);                                                            \
        const double mnemo_expected = (expected);                                                        \
        const double mnemo_tolerance = (tolerance);                                                      \
        if (!(std::abs(mnemo_actual - mnemo_expected) <= mnemo_tolerance)) {                             \
            ::mnemo::test::fail(__FILE__, __LINE__,                                                      \
                                std::format("{} = {:.17g}, expected {:.17g} within {:.3g}", #actual,     \
                                            mnemo_actual, mnemo_expected, mnemo_tolerance));             \
        }                                                                                                \
    } while (false)

#define CHECK_THROWS(statement, exception_type)                                                    \
    do {                                                                                           \
        bool mnemo_thrown = false;                                                                 \
        try {                                                                                      \
            statement;                                                                             \
        } catch (const exception_type&) {                                                          \
            mnemo_thrown = true;                                                                   \
        }                                                                                          \
        if (!mnemo_thrown) {                                                                       \
            ::mnemo::test::fail(__FILE__, __LINE__, "expected " #exception_type " from " #statement); \
        }                                                                                          \
    } while (false)
