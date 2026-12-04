#pragma once

#include <filesystem>

namespace mnemo::io {

// Holds dir/mnemo.lock, a directory (creating one is atomic on every file system), while a run writes into
// dir. A second run aimed at the same directory stops with a message. A lock that a crash left behind
// has to be removed by hand once no run uses the directory: the standard library has no advisory locks
// that would let a stale one be told apart.
class DirectoryLock {
public:
    explicit DirectoryLock(const std::filesystem::path& dir);
    ~DirectoryLock();
    DirectoryLock(const DirectoryLock&) = delete;
    DirectoryLock& operator=(const DirectoryLock&) = delete;

private:
    std::filesystem::path path_;
};

}  // namespace mnemo::io
