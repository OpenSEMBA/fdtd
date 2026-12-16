! Fortran interface of semba::utils::read_system_memory (src_cpp/utils).
module systemMemory_m
   use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int32_t, c_int64_t, c_size_t
   implicit none
   private

   public :: read_system_memory
   public :: system_host_name
   public :: system_memory_c_t
   public :: to_c_memory

   integer, parameter :: HOST_NAME_LENGTH = 256

   ! Snapshot of the memory available to this process. A quantity the
   ! platform cannot report is zero with its "known" flag false.
   type, public :: system_memory_t
      integer(kind=8) :: totalBytes = 0_8
      integer(kind=8) :: availableBytes = 0_8
      integer(kind=8) :: residentBytes = 0_8
      ! Size of the virtual address space on Linux (VmSize). On Windows it is
      ! the committed private memory (PagefileUsage), i.e. the quantity that a
      ! Job Object process memory limit constrains. It can be smaller than
      ! residentBytes there because the working set also counts shared DLL pages.
      integer(kind=8) :: virtualBytes = 0_8
      integer(kind=8) :: processLimitBytes = 0_8
      logical :: totalKnown = .false.
      logical :: availableKnown = .false.
      logical :: residentKnown = .false.
      logical :: virtualKnown = .false.
      logical :: limitKnown = .false.
   end type system_memory_t

   ! Mirrors semba_system_memory_t in semba/utils/system_memory.h.
   type, bind(c) :: system_memory_c_t
      integer(c_int64_t) :: totalBytes = 0
      integer(c_int64_t) :: availableBytes = 0
      integer(c_int64_t) :: residentBytes = 0
      integer(c_int64_t) :: virtualBytes = 0
      integer(c_int64_t) :: processLimitBytes = 0
      integer(c_int32_t) :: totalKnown = 0
      integer(c_int32_t) :: availableKnown = 0
      integer(c_int32_t) :: residentKnown = 0
      integer(c_int32_t) :: virtualKnown = 0
      integer(c_int32_t) :: limitKnown = 0
      integer(c_int32_t) :: padding = 0
   end type system_memory_c_t

   interface
      subroutine semba_read_system_memory(memory) bind(c, name="semba_read_system_memory")
         import :: system_memory_c_t
         type(system_memory_c_t), intent(out) :: memory
      end subroutine semba_read_system_memory

      integer(c_int) function semba_host_name(buffer, bufferLength) bind(c, name="semba_host_name")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: bufferLength
      end function semba_host_name
   end interface

contains

   ! Reads a consistent snapshot of the OS memory state.
   subroutine read_system_memory(status)
      type(system_memory_t), intent(out) :: status
      type(system_memory_c_t) :: memory

      call semba_read_system_memory(memory)
      status%totalBytes = int(memory%totalBytes, 8)
      status%availableBytes = int(memory%availableBytes, 8)
      status%residentBytes = int(memory%residentBytes, 8)
      status%virtualBytes = int(memory%virtualBytes, 8)
      status%processLimitBytes = int(memory%processLimitBytes, 8)
      status%totalKnown = memory%totalKnown /= 0
      status%availableKnown = memory%availableKnown /= 0
      status%residentKnown = memory%residentKnown /= 0
      status%virtualKnown = memory%virtualKnown /= 0
      status%limitKnown = memory%limitKnown /= 0
   end subroutine read_system_memory

   ! The C layout of status, to pass it to C++.
   function to_c_memory(status) result(memory)
      type(system_memory_t), intent(in) :: status
      type(system_memory_c_t) :: memory

      memory%totalBytes = int(status%totalBytes, c_int64_t)
      memory%availableBytes = int(status%availableBytes, c_int64_t)
      memory%residentBytes = int(status%residentBytes, c_int64_t)
      memory%virtualBytes = int(status%virtualBytes, c_int64_t)
      memory%processLimitBytes = int(status%processLimitBytes, c_int64_t)
      memory%totalKnown = merge(1_c_int32_t, 0_c_int32_t, status%totalKnown)
      memory%availableKnown = merge(1_c_int32_t, 0_c_int32_t, status%availableKnown)
      memory%residentKnown = merge(1_c_int32_t, 0_c_int32_t, status%residentKnown)
      memory%virtualKnown = merge(1_c_int32_t, 0_c_int32_t, status%virtualKnown)
      memory%limitKnown = merge(1_c_int32_t, 0_c_int32_t, status%limitKnown)
   end function to_c_memory

   ! Returns the machine name used in the fatal message.
   function system_host_name() result(name)
      character(len=HOST_NAME_LENGTH) :: name

      if (semba_host_name(name, int(len(name), c_size_t)) /= 0) then
         name = 'unknown'
         return
      end if
      name = adjustl(name)
      if (len_trim(name) == 0) name = 'unknown'
   end function system_host_name

end module systemMemory_m
