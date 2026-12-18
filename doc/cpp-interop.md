# Fortran and C++ interop

semba-fdtd is moving from Fortran to C++ one module at a time (issue #550).
During the migration Fortran and C++ are linked into the same executable.
This page describes the rules for the boundary between the two languages
and the helpers in `src_cpp/` that implement them.

## Layout

| Path | Content |
| --- | --- |
| `src_cpp/include/semba/interop/*.h` | C ABI: status codes, array view struct |
| `src_cpp/include/semba/interop/*.hpp` | C++ helpers: `ArrayView`, `guard`, string conversion, `real_t`, MPI communicators |
| `src_cpp/interop/interop.cpp` | Implementation of the helpers |
| `src_cpp/interop/cpp_interop.F90` | `cpp_interop_m`: Fortran mirror of the status codes and array views |
| `test/unit/interop/` | C++ unit tests and Fortran → C++ → Fortran round trips |

All of it is built into the `semba-cpp` library. Later phases add their
C++ code to `src_cpp/<component>/` in the same library.

## Components in C++

| Component | C++ | Fortran interface |
| --- | --- | --- |
| Solver log, report and warnings files | `src_cpp/report` (`semba::report::Logger`) | `Report_m`, `logUtils_m` |
| Filesystem operations | `src_cpp/utils/filesystem.cpp` (`std::filesystem`) | `directoryUtils_m` |
| Operating-system memory probe | `src_cpp/utils/system_memory.cpp` | `systemMemory_m` |
| Memory budget check | `src_cpp/memory` (`semba::memory`) | `memoryBudget_m` |

C++ components call these directly; for example, a C++ warning is
`semba::report::log(semba::report::Level::warn, "ORIGIN", message)`.

## Rules

- **C ABI only.** C++ exposes `extern "C"` functions and Fortran calls them
  through `bind(c)` interfaces. C++ never sees Fortran derived types.
- **No exception crosses the boundary.** Every `extern "C"` function returns
  `guard([&] { ... })`, which turns any exception into a `semba_status`
  code and keeps the message. Fortran reads it with `cpp_last_error()`.
- **Fortran owns the arrays.** C++ receives an `array_view_t` built with
  `array_view(array)` and wraps it with `ArrayView<T, Rank>::from(view)`.
  No data is copied. `ArrayView` uses Fortran indices: the same lower
  bounds as the Fortran array, first index fastest.
- **Pass views by value.** Declare view arguments as
  `type(array_view_t), value :: view` in Fortran and as
  `semba_array_view_t view` in C++. With `intent(in)` instead, gfortran
  `-O3` assumes the viewed array is not changed by the call, so Fortran keeps
  stale values after C++ writes to it. `interop.fortran_array_view_round_trip`
  checks this.
- **Arrays given to `array_view` must be pointers or have the `target`
  attribute, and be contiguous.** A non-contiguous array produces a view
  that C++ rejects with `SEMBA_ERR_INVALID_ARGUMENT`.
- **Strings.** Fortran passes `(text, int(len(text), c_size_t))`, and C++
  reads it with `from_fortran`, which drops trailing blanks. C++ writes into
  a Fortran `character` buffer with `to_fortran`, which pads with blanks.
- **Precision.** `semba::real_t` follows `SEMBA_FDTD_ENABLE_DOUBLE_PRECISION`
  like `RKIND`. `semba_init` stops with a fatal error if the sizes differ.
- **MPI.** Fortran passes communicators as integer handles (`MPI_Fint`);
  C++ converts them with `comm_from_fortran`.

## Linking

Executables whose main program is Fortran must set
`LINKER_LANGUAGE Fortran`. Otherwise CMake links them with the C++ driver
once they depend on `semba-cpp`, and ifx then misses the Fortran `main`.
CMake adds the C++ runtime libraries by itself.

## Example

```cpp
// C++
#include "semba/interop/array_view.hpp"

extern "C" int scale_field(semba_array_view_t raw, semba::real_t factor)
{
    return semba::interop::guard([&] {
        const auto field = semba::interop::ArrayView<semba::real_t, 3>::from(raw);
        for (auto& value : field) {
            value *= factor;
        }
    });
}
```

```fortran
! Fortran
interface
   integer(c_int) function scale_field(view, factor) bind(c, name="scale_field")
      import :: c_int, array_view_t, RKIND
      type(array_view_t), value :: view
      real(RKIND), value :: factor
   end function scale_field
end interface

if (scale_field(array_view(Ex), 2.0_RKIND) /= SEMBA_OK) then
   call log_msg(LOG_FATAL, 'EXAMPLE', cpp_last_error())
end if
```
