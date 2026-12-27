#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"
#include "semba/interop/real.hpp"
#include "semba/interop/status.h"

#include <algorithm>
#include <cstring>
#include <string>

namespace semba::interop {

namespace {
thread_local std::string lastError;
}

void set_last_error(const std::string& message) noexcept
{
    try {
        lastError = message;
    } catch (...) {
        lastError.clear();
    }
}

const std::string& last_error() noexcept
{
    return lastError;
}

void clear_last_error() noexcept
{
    lastError.clear();
}

std::string_view from_fortran(const char* chars, std::size_t length) noexcept
{
    if (chars == nullptr) {
        return {};
    }
    while (length > 0 && (chars[length - 1] == ' ' || chars[length - 1] == '\0')) {
        --length;
    }
    return {chars, length};
}

bool to_fortran(std::string_view text, char* buffer, std::size_t length) noexcept
{
    if (buffer == nullptr) {
        return text.empty();
    }
    const std::size_t copied = std::min(text.size(), length);
    std::memcpy(buffer, text.data(), copied);
    std::fill(buffer + copied, buffer + length, ' ');
    return copied == text.size();
}

} // namespace semba::interop

extern "C" {

void semba_last_error_message(char* buffer, size_t length)
{
    semba::interop::to_fortran(semba::interop::last_error(), buffer, length);
}

int semba_real_bytes(void)
{
    return static_cast<int>(sizeof(semba::real_t));
}

} // extern "C"
