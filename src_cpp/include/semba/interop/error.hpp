#ifndef SEMBA_INTEROP_ERROR_HPP
#define SEMBA_INTEROP_ERROR_HPP

#include "semba/interop/status.h"

#include <new>
#include <stdexcept>
#include <string>

namespace semba::interop {

// Exception carrying the status code that guard() reports to Fortran.
class InteropError : public std::runtime_error {
public:
    InteropError(semba_status status, const std::string& message)
        : std::runtime_error(message), status_(status) {}

    semba_status status() const noexcept { return status_; }

private:
    semba_status status_;
};

// Stores message as the last error of the calling thread.
void set_last_error(const std::string& message) noexcept;

// Returns the last error message of the calling thread.
const std::string& last_error() noexcept;

// Clears the last error message of the calling thread.
void clear_last_error() noexcept;

// Runs body and turns any exception into a status code, so that no C++
// exception crosses the extern "C" boundary into Fortran. Every extern "C"
// entry point should return guard([&] { ... }).
template <typename Body>
int guard(Body&& body) noexcept
{
    try {
        clear_last_error();
        body();
        return SEMBA_OK;
    } catch (const InteropError& error) {
        set_last_error(error.what());
        return error.status();
    } catch (const std::invalid_argument& error) {
        set_last_error(error.what());
        return SEMBA_ERR_INVALID_ARGUMENT;
    } catch (const std::out_of_range& error) {
        set_last_error(error.what());
        return SEMBA_ERR_OUT_OF_RANGE;
    } catch (const std::bad_alloc&) {
        set_last_error("out of memory");
        return SEMBA_ERR_OUT_OF_MEMORY;
    } catch (const std::exception& error) {
        set_last_error(error.what());
        return SEMBA_ERR_INTERNAL;
    } catch (...) {
        set_last_error("unknown C++ exception");
        return SEMBA_ERR_INTERNAL;
    }
}

} // namespace semba::interop

#endif // SEMBA_INTEROP_ERROR_HPP
