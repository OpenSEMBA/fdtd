#ifndef SEMBA_INTEROP_FORTRAN_STRING_HPP
#define SEMBA_INTEROP_FORTRAN_STRING_HPP

#include <cstddef>
#include <string_view>

namespace semba::interop {

// Fortran passes a character variable as (chars, len(variable)), blank padded
// and without a terminating NUL. Returns the text without trailing blanks.
std::string_view from_fortran(const char* chars, std::size_t length) noexcept;

// Copies text into a Fortran character buffer of the given length, padding
// with blanks. Returns false when text did not fit and was truncated.
bool to_fortran(std::string_view text, char* buffer, std::size_t length) noexcept;

} // namespace semba::interop

#endif // SEMBA_INTEROP_FORTRAN_STRING_HPP
