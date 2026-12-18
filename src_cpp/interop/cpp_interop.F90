! Fortran side of the C++ interop boundary (src_cpp/include/semba/interop).
! C++ code is reached only through bind(c) interfaces; this module provides
! the shared status codes, array views of Fortran-owned arrays, and the
! helpers that read C++ error messages.
module cpp_interop_m
   use iso_c_binding, only: c_ptr, c_null_ptr, c_loc, c_char, c_int, c_size_t, &
                            c_int16_t, c_int32_t, c_int64_t, c_float, c_double

   implicit none

   private

   public :: SEMBA_OK, SEMBA_ERR_INVALID_ARGUMENT, SEMBA_ERR_OUT_OF_RANGE, SEMBA_ERR_IO, &
             SEMBA_ERR_MPI, SEMBA_ERR_OUT_OF_MEMORY, SEMBA_ERR_INTERNAL
   public :: SEMBA_ELEMENT_NONE, SEMBA_ELEMENT_FLOAT32, SEMBA_ELEMENT_FLOAT64, &
             SEMBA_ELEMENT_INT16, SEMBA_ELEMENT_INT32, SEMBA_ELEMENT_INT64
   public :: MAX_VIEW_RANK
   public :: array_view_t
   public :: array_view
   public :: cpp_last_error
   public :: cpp_real_bytes

   ! Mirrors enum semba_status in status.h.
   integer(c_int), parameter :: SEMBA_OK = 0
   integer(c_int), parameter :: SEMBA_ERR_INVALID_ARGUMENT = 1
   integer(c_int), parameter :: SEMBA_ERR_OUT_OF_RANGE = 2
   integer(c_int), parameter :: SEMBA_ERR_IO = 3
   integer(c_int), parameter :: SEMBA_ERR_MPI = 4
   integer(c_int), parameter :: SEMBA_ERR_OUT_OF_MEMORY = 5
   integer(c_int), parameter :: SEMBA_ERR_INTERNAL = 6

   ! Mirrors enum semba_element_kind in array_view.h.
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_NONE = 0
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_FLOAT32 = 1
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_FLOAT64 = 2
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_INT16 = 3
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_INT32 = 4
   integer(c_int32_t), parameter :: SEMBA_ELEMENT_INT64 = 5

   integer, parameter :: MAX_VIEW_RANK = 7
   integer, parameter :: ERROR_MESSAGE_LENGTH = 1024

   ! Mirrors semba_array_view_t in array_view.h. Describes a contiguous
   ! Fortran array without copying it: C++ indexes it with the same lower
   ! bounds as Fortran, first index fastest.
   ! Pass views to bind(c) procedures with the value attribute, never as
   ! intent(in): with intent(in), gfortran -O3 assumes the viewed array is
   ! unchanged by the call and keeps stale values after C++ writes to it.
   type, bind(c) :: array_view_t
      type(c_ptr) :: data = c_null_ptr
      integer(c_int32_t) :: elementKind = SEMBA_ELEMENT_NONE
      integer(c_int32_t) :: rank = 0
      integer(c_int64_t) :: lower(MAX_VIEW_RANK) = 1
      integer(c_int64_t) :: extent(MAX_VIEW_RANK) = 0
   end type array_view_t

   ! array_view(array) describes array for C++, keeping its lower bounds. The
   ! actual argument must be a pointer or have the target attribute (the dummy
   ! is a pointer, so no copy-in temporary is ever made), and it must stay
   ! allocated while C++ uses the view. A non-contiguous array gives a view
   ! with no data, and an unassociated pointer a view with no element kind;
   ! C++ rejects both with SEMBA_ERR_INVALID_ARGUMENT.
   interface array_view
      module procedure view_float32_1d, view_float32_2d, view_float32_3d
      module procedure view_float64_1d, view_float64_2d, view_float64_3d
      module procedure view_int16_1d, view_int16_2d, view_int16_3d
      module procedure view_int32_1d, view_int32_2d, view_int32_3d
   end interface array_view

   interface
      subroutine semba_last_error_message(buffer, length) bind(c, name="semba_last_error_message")
         import :: c_char, c_size_t
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: length
      end subroutine semba_last_error_message

      integer(c_int) function semba_real_bytes() bind(c, name="semba_real_bytes")
         import :: c_int
      end function semba_real_bytes
   end interface

contains

   ! Message of the last error raised by C++ on this thread.
   function cpp_last_error() result(message)
      character(len=:), allocatable :: message
      character(kind=c_char, len=ERROR_MESSAGE_LENGTH) :: buffer

      call semba_last_error_message(buffer, int(len(buffer), c_size_t))
      message = trim(buffer)
   end function cpp_last_error

   ! Size in bytes of the C++ real_t, to be compared with RKIND.
   integer function cpp_real_bytes() result(bytes)
      bytes = int(semba_real_bytes())
   end function cpp_real_bytes

   function describe(elementKind, lower, extent) result(view)
      integer(c_int32_t), intent(in) :: elementKind
      integer, intent(in) :: lower(:), extent(:)
      type(array_view_t) :: view

      view%elementKind = elementKind
      view%rank = int(size(lower), c_int32_t)
      view%lower(1:size(lower)) = int(lower, c_int64_t)
      view%extent(1:size(extent)) = int(extent, c_int64_t)
   end function describe

   function view_float32_1d(array) result(view)
      real(c_float), pointer, intent(in) :: array(:)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1)))
   end function view_float32_1d

   function view_float32_2d(array) result(view)
      real(c_float), pointer, intent(in) :: array(:, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2)))
   end function view_float32_2d

   function view_float32_3d(array) result(view)
      real(c_float), pointer, intent(in) :: array(:, :, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2), lbound(array, 3)))
   end function view_float32_3d

   function view_float64_1d(array) result(view)
      real(c_double), pointer, intent(in) :: array(:)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT64, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1)))
   end function view_float64_1d

   function view_float64_2d(array) result(view)
      real(c_double), pointer, intent(in) :: array(:, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT64, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2)))
   end function view_float64_2d

   function view_float64_3d(array) result(view)
      real(c_double), pointer, intent(in) :: array(:, :, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_FLOAT64, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2), lbound(array, 3)))
   end function view_float64_3d

   function view_int16_1d(array) result(view)
      integer(c_int16_t), pointer, intent(in) :: array(:)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT16, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1)))
   end function view_int16_1d

   function view_int16_2d(array) result(view)
      integer(c_int16_t), pointer, intent(in) :: array(:, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT16, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2)))
   end function view_int16_2d

   function view_int16_3d(array) result(view)
      integer(c_int16_t), pointer, intent(in) :: array(:, :, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT16, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2), lbound(array, 3)))
   end function view_int16_3d

   function view_int32_1d(array) result(view)
      integer(c_int32_t), pointer, intent(in) :: array(:)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1)))
   end function view_int32_1d

   function view_int32_2d(array) result(view)
      integer(c_int32_t), pointer, intent(in) :: array(:, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2)))
   end function view_int32_2d

   function view_int32_3d(array) result(view)
      integer(c_int32_t), pointer, intent(in) :: array(:, :, :)
      type(array_view_t) :: view

      if (.not. associated(array)) return
      view = describe(SEMBA_ELEMENT_INT32, lbound(array), shape(array))
      if (size(array) > 0 .and. is_contiguous(array)) view%data = c_loc(array(lbound(array, 1), lbound(array, 2), lbound(array, 3)))
   end function view_int32_3d

end module cpp_interop_m
