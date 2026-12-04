#include "io/lock.hpp"

#include <chrono>
#include <format>
#include <fstream>
#include <stdexcept>
#include <system_error>

namespace mnemo::io {

DirectoryLock::DirectoryLock(const std::filesystem::path& dir) : path_(dir / "mnemo.lock") {
    std::error_code error;
    if (!std::filesystem::create_directory(path_, error)) {
        if (error) {
            throw std::runtime_error(std::format("cannot create {}: {}", path_.string(), error.message()));
        }
        throw std::runtime_error(std::format(
            "{} exists: another run writes into {}, or one stopped there without cleaning up; remove the lock by "
            "hand once no run uses the directory",
            path_.string(), dir.string()));
    }
    std::ofstream(path_ / "owner.txt") << std::format(
        "locked by mnemo at {:%Y-%m-%d %H:%M:%S} UTC\n",
        std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now()));
}

DirectoryLock::~DirectoryLock() {
    std::error_code ignored;
    std::filesystem::remove_all(path_, ignored);
}

}  // namespace mnemo::io
