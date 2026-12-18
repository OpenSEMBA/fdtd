#ifndef SEMBA_INTEROP_ARRAY_VIEW_HPP
#define SEMBA_INTEROP_ARRAY_VIEW_HPP

#include "semba/interop/array_view.h"
#include "semba/interop/error.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>

namespace semba::interop {

template <typename T>
struct ElementKind;

template <> struct ElementKind<float> { static constexpr int32_t value = SEMBA_ELEMENT_FLOAT32; };
template <> struct ElementKind<double> { static constexpr int32_t value = SEMBA_ELEMENT_FLOAT64; };
template <> struct ElementKind<std::int16_t> { static constexpr int32_t value = SEMBA_ELEMENT_INT16; };
template <> struct ElementKind<std::int32_t> { static constexpr int32_t value = SEMBA_ELEMENT_INT32; };
template <> struct ElementKind<std::int64_t> { static constexpr int32_t value = SEMBA_ELEMENT_INT64; };

// Non-owning view of a contiguous Fortran array. Indices are Fortran
// indices: they start at the array's lower bound in each dimension, and the
// first index varies fastest (column-major). The view never copies: writes
// through it are seen by Fortran, and it must not outlive the array.
template <typename T, int Rank>
class ArrayView {
    static_assert(Rank >= 1 && Rank <= SEMBA_MAX_VIEW_RANK, "unsupported rank");

public:
    using value_type = T;

    // Checks that raw describes an array of element type T and rank Rank.
    static ArrayView from(const semba_array_view_t& raw)
    {
        using Element = std::remove_const_t<T>;
        if (raw.element_kind == SEMBA_ELEMENT_NONE) {
            throw InteropError(SEMBA_ERR_INVALID_ARGUMENT,
                "array view describes no array (unassociated pointer)");
        }
        if (raw.element_kind != ElementKind<Element>::value) {
            throw InteropError(SEMBA_ERR_INVALID_ARGUMENT,
                "array view element kind " + std::to_string(raw.element_kind) +
                " does not match the expected kind " +
                std::to_string(ElementKind<Element>::value));
        }
        if (raw.rank != Rank) {
            throw InteropError(SEMBA_ERR_INVALID_ARGUMENT,
                "array view rank " + std::to_string(raw.rank) +
                " does not match the expected rank " + std::to_string(Rank));
        }
        ArrayView view;
        view.data_ = static_cast<T*>(raw.data);
        std::int64_t stride = 1;
        for (int d = 0; d < Rank; ++d) {
            if (raw.extent[d] < 0) {
                throw InteropError(SEMBA_ERR_INVALID_ARGUMENT, "array view has a negative extent");
            }
            view.lower_[d] = raw.lower[d];
            view.extent_[d] = raw.extent[d];
            view.stride_[d] = stride;
            stride *= raw.extent[d];
        }
        view.size_ = stride;
        if (view.data_ == nullptr && view.size_ > 0) {
            throw InteropError(SEMBA_ERR_INVALID_ARGUMENT,
                "array view has no data (array is not contiguous)");
        }
        return view;
    }

    T* data() const noexcept { return data_; }
    std::int64_t size() const noexcept { return size_; }
    std::int64_t lower(int dim) const noexcept { return lower_[dim]; }
    std::int64_t upper(int dim) const noexcept { return lower_[dim] + extent_[dim] - 1; }
    std::int64_t extent(int dim) const noexcept { return extent_[dim]; }

    T* begin() const noexcept { return data_; }
    T* end() const noexcept { return data_ + size_; }

    // Unchecked element access with Fortran indices, for hot loops.
    template <typename... Index>
    T& operator()(Index... index) const noexcept
    {
        static_assert(sizeof...(Index) == Rank, "wrong number of indices");
        return data_[offset({static_cast<std::int64_t>(index)...})];
    }

    // Element access with Fortran indices that throws on an out-of-bounds index.
    template <typename... Index>
    T& at(Index... index) const
    {
        static_assert(sizeof...(Index) == Rank, "wrong number of indices");
        const std::array<std::int64_t, Rank> indices{static_cast<std::int64_t>(index)...};
        for (int d = 0; d < Rank; ++d) {
            if (indices[d] < lower(d) || indices[d] > upper(d)) {
                throw InteropError(SEMBA_ERR_OUT_OF_RANGE,
                    "index " + std::to_string(indices[d]) + " of dimension " +
                    std::to_string(d + 1) + " is outside [" + std::to_string(lower(d)) +
                    ", " + std::to_string(upper(d)) + "]");
            }
        }
        return data_[offset(indices)];
    }

private:
    std::int64_t offset(const std::array<std::int64_t, Rank>& indices) const noexcept
    {
        std::int64_t result = 0;
        for (int d = 0; d < Rank; ++d) {
            result += (indices[d] - lower_[d]) * stride_[d];
        }
        return result;
    }

    T* data_ = nullptr;
    std::int64_t size_ = 0;
    std::array<std::int64_t, Rank> lower_{};
    std::array<std::int64_t, Rank> extent_{};
    std::array<std::int64_t, Rank> stride_{};
};

} // namespace semba::interop

#endif // SEMBA_INTEROP_ARRAY_VIEW_HPP
