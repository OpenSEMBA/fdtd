! Fortran -> C++ -> Fortran round trips through cpp_interop_m.

module interop_test_bridge_m
   use iso_c_binding, only: c_int, c_int32_t, c_int64_t, c_double, c_char, c_size_t, c_funptr
   use cpp_interop_m, only: array_view_t
   use FDETYPES_m, only: RKIND

   implicit none

   private

   public :: interop_test_scale_view, interop_test_element, interop_test_upper_case
   public :: interop_test_call_back
#ifdef CompileWithMPI
   public :: interop_test_comm_size
#endif
   public :: record_sample, reset_samples
   public :: sampleCount, sampleSum

   integer, save :: sampleCount = 0
   real(c_double), save :: sampleSum = 0.0_c_double

   interface
      integer(c_int) function interop_test_scale_view(view, factor, total) &
         bind(c, name="interop_test_scale_view")
         import :: c_int, c_double, array_view_t, RKIND
         type(array_view_t), value :: view
         real(RKIND), value :: factor
         real(c_double), intent(out) :: total
      end function interop_test_scale_view

      integer(c_int) function interop_test_element(view, i, j, k, element) &
         bind(c, name="interop_test_element")
         import :: c_int, c_int64_t, array_view_t, RKIND
         type(array_view_t), value :: view
         integer(c_int64_t), value :: i, j, k
         real(RKIND), intent(out) :: element
      end function interop_test_element

      integer(c_int) function interop_test_upper_case(text, textLength, buffer, bufferLength) &
         bind(c, name="interop_test_upper_case")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(in) :: text(*)
         integer(c_size_t), value :: textLength
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: bufferLength
      end function interop_test_upper_case

      integer(c_int) function interop_test_call_back(callback, repetitions) &
         bind(c, name="interop_test_call_back")
         import :: c_int, c_int32_t, c_funptr
         type(c_funptr), value :: callback
         integer(c_int32_t), value :: repetitions
      end function interop_test_call_back

#ifdef CompileWithMPI
      integer(c_int) function interop_test_comm_size(comm, commSize) &
         bind(c, name="interop_test_comm_size")
         import :: c_int
         integer(c_int), value :: comm
         integer(c_int), intent(out) :: commSize
      end function interop_test_comm_size
#endif
   end interface

contains

   subroutine record_sample(sampleIndex, sample) bind(c)
      integer(c_int32_t), value :: sampleIndex
      real(c_double), value :: sample

      sampleCount = sampleCount + 1
      if (sampleIndex == sampleCount) sampleSum = sampleSum + sample
   end subroutine record_sample

   subroutine reset_samples()
      sampleCount = 0
      sampleSum = 0.0_c_double
   end subroutine reset_samples

end module interop_test_bridge_m


integer function test_interop_array_view() bind(c, name="test_interop_array_view") result(status)
   use iso_c_binding, only: c_double, c_int64_t
   use cpp_interop_m, only: array_view, array_view_t, SEMBA_OK
   use interop_test_bridge_m, only: interop_test_scale_view, interop_test_element
   use FDETYPES_m, only: RKIND
   implicit none

   real(RKIND), allocatable, target :: field(:, :, :)
   real(RKIND), allocatable :: original(:, :, :)
   real(RKIND) :: element
   real(c_double) :: total
   type(array_view_t) :: view
   integer :: i, j, k

   status = 0
   allocate(field(0:2, -1:1, 2:3))
   do k = 2, 3
      do j = -1, 1
         do i = 0, 2
            field(i, j, k) = real(i + 10 * j + 100 * k, RKIND)
         end do
      end do
   end do
   original = field

   view = array_view(field)
   if (any(view%lower(1:3) /= [0, -1, 2]) .or. any(view%extent(1:3) /= [3, 3, 2])) then
      print *, 'test_interop_array_view FAILED: view lost the Fortran bounds'
      status = 1
   end if

   if (interop_test_element(view, 2_c_int64_t, -1_c_int64_t, 3_c_int64_t, element) /= SEMBA_OK &
       .or. element /= field(2, -1, 3)) then
      print *, 'test_interop_array_view FAILED: C++ read', element, 'expected', field(2, -1, 3)
      status = 1
   end if

   if (interop_test_scale_view(view, 2.0_RKIND, total) /= SEMBA_OK) then
      print *, 'test_interop_array_view FAILED: scale_view returned an error'
      status = 1
   end if
   if (abs(total - sum(real(original, c_double))) > 1.0e-6_c_double) then
      print *, 'test_interop_array_view FAILED: C++ sum', total, 'expected', sum(original)
      status = 1
   end if
   if (any(field /= 2.0_RKIND * original)) then
      print *, 'test_interop_array_view FAILED: C++ writes are not visible in Fortran'
      status = 1
   end if
end function test_interop_array_view


integer function test_interop_reports_errors() bind(c, name="test_interop_reports_errors") result(status)
   use iso_c_binding, only: c_double, c_int32_t, c_int64_t
   use cpp_interop_m, only: array_view, array_view_t, cpp_last_error, &
                            SEMBA_ERR_INVALID_ARGUMENT, SEMBA_ERR_OUT_OF_RANGE
   use interop_test_bridge_m, only: interop_test_scale_view, interop_test_element
   use FDETYPES_m, only: RKIND
   implicit none

   real(RKIND), allocatable, target :: field(:, :, :)
   real(RKIND), pointer :: strided(:, :, :)
   integer(c_int32_t), allocatable, target :: flags(:, :)
   real(RKIND) :: element
   real(c_double) :: total
   integer :: code

   status = 0
   allocate(field(4, 3, 2), source=1.0_RKIND)
   allocate(flags(2, 2), source=0_c_int32_t)

   code = interop_test_element(array_view(field), 5_c_int64_t, 1_c_int64_t, 1_c_int64_t, element)
   call expect(code, SEMBA_ERR_OUT_OF_RANGE, 'outside', 'out-of-bounds index')

   code = interop_test_scale_view(array_view(flags), 1.0_RKIND, total)
   call expect(code, SEMBA_ERR_INVALID_ARGUMENT, 'kind', 'wrong element kind')

   strided => field(::2, :, :)
   code = interop_test_scale_view(array_view(strided), 1.0_RKIND, total)
   call expect(code, SEMBA_ERR_INVALID_ARGUMENT, 'contiguous', 'non-contiguous array')

   nullify(strided)
   code = interop_test_scale_view(array_view(strided), 1.0_RKIND, total)
   call expect(code, SEMBA_ERR_INVALID_ARGUMENT, 'unassociated', 'unassociated pointer')

contains

   subroutine expect(actual, expected, fragment, label)
      integer, intent(in) :: actual, expected
      character(len=*), intent(in) :: fragment, label

      if (actual /= expected) then
         print *, 'test_interop_reports_errors FAILED (', label, '): status', actual, 'expected', expected
         status = 1
      else if (index(cpp_last_error(), fragment) == 0) then
         print *, 'test_interop_reports_errors FAILED (', label, '): message "', cpp_last_error(), '"'
         status = 1
      end if
   end subroutine expect

end function test_interop_reports_errors


integer function test_interop_strings() bind(c, name="test_interop_strings") result(status)
   use iso_c_binding, only: c_size_t
   use cpp_interop_m, only: SEMBA_OK, SEMBA_ERR_OUT_OF_RANGE
   use interop_test_bridge_m, only: interop_test_upper_case
   implicit none

   character(len=12) :: text
   character(len=10) :: buffer
   character(len=3) :: shortBuffer

   status = 0
   text = 'semba fdtd'
   buffer = repeat('x', len(buffer))
   if (interop_test_upper_case(text, int(len(text), c_size_t), buffer, int(len(buffer), c_size_t)) /= SEMBA_OK &
       .or. buffer /= 'SEMBA FDTD') then
      print *, 'test_interop_strings FAILED: got "', buffer, '"'
      status = 1
   end if

   text = 'ab'
   buffer = repeat('x', len(buffer))
   if (interop_test_upper_case(text, int(len(text), c_size_t), buffer, int(len(buffer), c_size_t)) /= SEMBA_OK &
       .or. buffer /= 'AB' .or. len_trim(buffer) /= 2) then
      print *, 'test_interop_strings FAILED: buffer not blank padded "', buffer, '"'
      status = 1
   end if

   text = 'semba'
   if (interop_test_upper_case(text, int(len(text), c_size_t), shortBuffer, int(len(shortBuffer), c_size_t)) &
       /= SEMBA_ERR_OUT_OF_RANGE .or. shortBuffer /= 'SEM') then
      print *, 'test_interop_strings FAILED: truncation not reported, got "', shortBuffer, '"'
      status = 1
   end if
end function test_interop_strings


integer function test_interop_callback() bind(c, name="test_interop_callback") result(status)
   use iso_c_binding, only: c_funloc, c_double, c_int32_t
   use cpp_interop_m, only: SEMBA_OK
   use interop_test_bridge_m, only: interop_test_call_back, record_sample, reset_samples, &
                                    sampleCount, sampleSum
   implicit none

   status = 0
   call reset_samples()
   if (interop_test_call_back(c_funloc(record_sample), 4_c_int32_t) /= SEMBA_OK) then
      print *, 'test_interop_callback FAILED: call_back returned an error'
      status = 1
   end if
   if (sampleCount /= 4 .or. abs(sampleSum - 5.0_c_double) > 0.0_c_double) then
      print *, 'test_interop_callback FAILED: count', sampleCount, 'sum', sampleSum
      status = 1
   end if
end function test_interop_callback


integer function test_interop_real_bytes() bind(c, name="test_interop_real_bytes") result(status)
   use cpp_interop_m, only: cpp_real_bytes
   use FDETYPES_m, only: RKIND
   implicit none

   status = 0
   if (cpp_real_bytes() /= storage_size(1.0_RKIND) / 8) then
      print *, 'test_interop_real_bytes FAILED: C++', cpp_real_bytes(), 'Fortran', storage_size(1.0_RKIND) / 8
      status = 1
   end if
end function test_interop_real_bytes


#ifdef CompileWithMPI
integer function test_interop_mpi_comm() bind(c, name="test_interop_mpi_comm") result(status)
   use iso_c_binding, only: c_int
   use mpi
   use cpp_interop_m, only: SEMBA_OK
   use interop_test_bridge_m, only: interop_test_comm_size
   implicit none

   integer(c_int) :: cppSize
   integer :: fortranSize, ierr

   status = 0
   call MPI_Comm_size(MPI_COMM_WORLD, fortranSize, ierr)
   if (interop_test_comm_size(int(MPI_COMM_WORLD, c_int), cppSize) /= SEMBA_OK &
       .or. cppSize /= fortranSize) then
      print *, 'test_interop_mpi_comm FAILED: C++ size', cppSize, 'Fortran size', fortranSize
      status = 1
   end if
end function test_interop_mpi_comm
#endif
