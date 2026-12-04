// mnemo_tests [filter]: runs every registered test whose name contains `filter`.
#include <chrono>
#include <exception>
#include <string>
#include <string_view>

#include "core/output.hpp"
#include "test_framework.hpp"

namespace mnemo::test {

std::vector<Case>& registry() {
    static std::vector<Case> cases;
    return cases;
}

std::vector<std::string>& notes() {
    static std::vector<std::string> lines;
    return lines;
}

}  // namespace mnemo::test

int main(int argc, char** argv) {
    const std::string_view filter = argc > 1 ? std::string_view(argv[1]) : std::string_view{};
    std::size_t passed = 0;
    std::size_t failed = 0;
    for (const mnemo::test::Case& test_case : mnemo::test::registry()) {
        if (!filter.empty() && std::string_view(test_case.name).find(filter) == std::string_view::npos) {
            continue;
        }
        mnemo::test::notes().clear();
        std::string failure;
        const auto begin = std::chrono::steady_clock::now();
        try {
            test_case.body();
        } catch (const std::exception& error) {
            failure = error.what();
        } catch (...) {
            failure = "unknown exception";
        }
        const double milliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin).count();
        if (failure.empty()) {
            ++passed;
            mnemo::print_line("ok    {} ({:.0f} ms)", test_case.name, milliseconds);
        } else {
            ++failed;
            mnemo::print_line("FAIL  {}\n      {}", test_case.name, failure);
        }
        for (const std::string& line : mnemo::test::notes()) {
            mnemo::print_line("      note: {}", line);
        }
    }
    mnemo::print_line("{} passed, {} failed", passed, failed);
    return failed == 0 ? 0 : 1;
}
