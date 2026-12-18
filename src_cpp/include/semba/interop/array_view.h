#ifndef SEMBA_INTEROP_ARRAY_VIEW_H
#define SEMBA_INTEROP_ARRAY_VIEW_H

/*
 * C description of a contiguous Fortran array: base address, element type,
 * rank, Fortran lower bounds and extents. Fortran fills it with array_view
 * from cpp_interop_m; C++ wraps it with semba::interop::ArrayView without
 * copying the data. The layout matches array_view_t in cpp_interop.F90.
 *
 * extern "C" functions take views BY VALUE (semba_array_view_t view), and
 * the Fortran interface declares them with the value attribute. Declaring
 * the Fortran dummy as intent(in) lets gfortran -O3 assume that the array
 * behind view.data is not modified by the call, so Fortran would keep using
 * stale values after C++ writes through the view.
 */

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define SEMBA_MAX_VIEW_RANK 7

enum semba_element_kind {
    SEMBA_ELEMENT_NONE = 0,
    SEMBA_ELEMENT_FLOAT32 = 1,
    SEMBA_ELEMENT_FLOAT64 = 2,
    SEMBA_ELEMENT_INT16 = 3,
    SEMBA_ELEMENT_INT32 = 4,
    SEMBA_ELEMENT_INT64 = 5
};

typedef struct semba_array_view {
    void* data;
    int32_t element_kind;
    int32_t rank;
    int64_t lower[SEMBA_MAX_VIEW_RANK];
    int64_t extent[SEMBA_MAX_VIEW_RANK];
} semba_array_view_t;

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_INTEROP_ARRAY_VIEW_H */
