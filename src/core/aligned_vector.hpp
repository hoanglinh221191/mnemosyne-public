#pragma once

#include <cstddef>
#include <limits>
#include <new>
#include <vector>

namespace mnemo::core {

// Alignment of every SIMD array: one AVX-512 register, one cache line.
inline constexpr std::size_t kSimdAlignment = 64;

// std::allocator replacement whose blocks start on a kSimdAlignment boundary.
template <class T>
struct AlignedAllocator {
    using value_type = T;

    AlignedAllocator() noexcept = default;

    template <class U>
    AlignedAllocator(const AlignedAllocator<U>&) noexcept {}

    [[nodiscard]] T* allocate(std::size_t count) {
        if (count > std::numeric_limits<std::size_t>::max() / sizeof(T)) {
            throw std::bad_array_new_length();
        }
        return static_cast<T*>(::operator new(count * sizeof(T), std::align_val_t{kSimdAlignment}));
    }

    void deallocate(T* pointer, std::size_t) noexcept {
        ::operator delete(pointer, std::align_val_t{kSimdAlignment});
    }

    template <class U>
    [[nodiscard]] bool operator==(const AlignedAllocator<U>&) const noexcept {
        return true;
    }
};

template <class T>
using AlignedVector = std::vector<T, AlignedAllocator<T>>;

}  // namespace mnemo::core
