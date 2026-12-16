! Memory budget of the solver. The estimate of the solver arrays reads Fortran
! derived types and stays here; the budget check itself, its MPI reductions
! and its messages are semba::memory (src_cpp/memory).
module memoryBudget_m
   use FDETYPES_m
   use iso_c_binding, only: c_char, c_int, c_int32_t, c_int64_t, c_size_t
   use Report_m, only: log_msg, LOG_FATAL, abort_run
   use cpp_interop_m, only: cpp_last_error
   use systemMemory_m, only: system_memory_t, system_memory_c_t, read_system_memory, to_c_memory
   implicit none
   private

   public :: estimate_solver_memory
   public :: evaluate_memory_budget
   public :: report_memory_verdict
   public :: check_memory_budget
   public :: format_memory_amount
   public :: format_memory_verdict_message

   integer, parameter :: HOST_NAME_LENGTH = 256

   type, public :: memory_estimate_t
      integer(kind=8) :: fieldBytes = 0_8
      integer(kind=8) :: distanceBytes = 0_8
      integer(kind=8) :: mediaCopyBytes = 0_8
      integer(kind=8) :: tagCopyBytes = 0_8
      integer(kind=8) :: totalBytes = 0_8
   end type memory_estimate_t

   type, public :: memory_verdict_t
      logical :: checked = .false.
      logical :: fits = .true.
      integer(kind=8) :: requiredBytes = 0_8
      integer(kind=8) :: availableBytes = 0_8
      integer(kind=8) :: shortfallBytes = 0_8
      integer(kind=4) :: offenderRank = 0_4
      integer(kind=4) :: reportingRank = 0_4
      integer(kind=4) :: commSize = 1_4
      character(len=HOST_NAME_LENGTH) :: offenderNode = ''
   end type memory_verdict_t

   ! Mirrors semba_memory_verdict_t in semba/memory/memory_budget.h.
   type, bind(c) :: memory_verdict_c_t
      integer(c_int64_t) :: requiredBytes = 0
      integer(c_int64_t) :: availableBytes = 0
      integer(c_int64_t) :: shortfallBytes = 0
      integer(c_int32_t) :: checked = 0
      integer(c_int32_t) :: fits = 1
      integer(c_int32_t) :: offenderRank = 0
      integer(c_int32_t) :: reportingRank = 0
      integer(c_int32_t) :: commSize = 1
      character(kind=c_char) :: offenderNode(HOST_NAME_LENGTH) = ' '
   end type memory_verdict_c_t

   interface
      integer(c_int) function semba_evaluate_memory_budget(pendingBytes, memory, comm, verdict) &
         bind(c, name="semba_evaluate_memory_budget")
         import :: c_int, c_int64_t, system_memory_c_t, memory_verdict_c_t
         integer(c_int64_t), value :: pendingBytes
         type(system_memory_c_t), intent(in) :: memory
         integer(c_int), value :: comm
         type(memory_verdict_c_t), intent(out) :: verdict
      end function semba_evaluate_memory_budget

      integer(c_int) function semba_report_memory_verdict(verdict, context, contextLength) &
         bind(c, name="semba_report_memory_verdict")
         import :: c_int, c_char, c_size_t, memory_verdict_c_t
         type(memory_verdict_c_t), intent(in) :: verdict
         character(kind=c_char), intent(in) :: context(*)
         integer(c_size_t), value :: contextLength
      end function semba_report_memory_verdict

      subroutine semba_format_memory_amount(bytes, buffer, bufferLength) bind(c, name="semba_format_memory_amount")
         import :: c_int64_t, c_char, c_size_t
         integer(c_int64_t), value :: bytes
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: bufferLength
      end subroutine semba_format_memory_amount

      subroutine semba_format_memory_verdict_message(verdict, context, contextLength, buffer, bufferLength) &
         bind(c, name="semba_format_memory_verdict_message")
         import :: c_char, c_size_t, memory_verdict_c_t
         type(memory_verdict_c_t), intent(in) :: verdict
         character(kind=c_char), intent(in) :: context(*)
         integer(c_size_t), value :: contextLength
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: bufferLength
      end subroutine semba_format_memory_verdict_message
   end interface

contains

   ! Estimates the memory still to be allocated by the solver at the point
   ! where it is called.  Copies are only included when the caller is still
   ! before solver construction.
   subroutine estimate_solver_memory(sgg, media, tags, includeCopies, estimate)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      type(media_matrices_t), intent(in) :: media
      type(taglist_t), intent(in) :: tags
      logical, intent(in) :: includeCopies
      type(memory_estimate_t), intent(out) :: estimate

      integer(kind=8) :: bytesPerReal
      integer(kind=8) :: bytesPerMedia
      integer(kind=8) :: bytesPerTag

      estimate = memory_estimate_t()
      bytesPerReal = int(storage_size(1.0_RKIND)/8, 8)
      bytesPerMedia = int(INTEGERSIZEOFMEDIAMATRICES, 8)
      bytesPerTag = int(IKINDMTAG, 8)

      estimate%fieldBytes = bytesPerReal * (cells_of(sgg%Alloc(IEX)) + cells_of(sgg%Alloc(IEY)) &
                                           + cells_of(sgg%Alloc(IEZ)) + cells_of(sgg%Alloc(IHX)) &
                                           + cells_of(sgg%Alloc(IHY)) + cells_of(sgg%Alloc(IHZ)))

      ! dx/Idx pairs for the electric and magnetic grids along each axis.
      estimate%distanceBytes = 2_8 * bytesPerReal * &
         (int(sgg%Alloc(IHX)%XE - sgg%Alloc(IHX)%XI + 1, 8) + &
          int(sgg%Alloc(IHY)%YE - sgg%Alloc(IHY)%YI + 1, 8) + &
          int(sgg%Alloc(IHZ)%ZE - sgg%Alloc(IHZ)%ZI + 1, 8) + &
          int(sgg%Alloc(IEX)%XE - sgg%Alloc(IEX)%XI + 1, 8) + &
          int(sgg%Alloc(IEY)%YE - sgg%Alloc(IEY)%YI + 1, 8) + &
          int(sgg%Alloc(IEZ)%ZE - sgg%Alloc(IEZ)%ZI + 1, 8))

      if (includeCopies) then
         estimate%mediaCopyBytes = media_copy_bytes(media, bytesPerMedia, bytesPerTag)
         estimate%tagCopyBytes = tag_copy_bytes(tags, bytesPerTag)
      end if

      estimate%totalBytes = estimate%fieldBytes + estimate%distanceBytes + &
                            estimate%mediaCopyBytes + estimate%tagCopyBytes
   end subroutine estimate_solver_memory

   function media_copy_bytes(media, bytesPerMedia, bytesPerTag) result(bytes)
      type(media_matrices_t), intent(in) :: media
      integer(kind=8), intent(in) :: bytesPerMedia
      integer(kind=8), intent(in) :: bytesPerTag
      integer(kind=8) :: bytes

      bytes = 0_8
      if (allocated(media%sggMiNo)) then
         bytes = bytes + bytesPerMedia * (size(media%sggMiNo, kind=8) + size(media%sggMiEx, kind=8) &
                                         + size(media%sggMiEy, kind=8) + size(media%sggMiEz, kind=8) &
                                         + size(media%sggMiHx, kind=8) + size(media%sggMiHy, kind=8) &
                                         + size(media%sggMiHz, kind=8))
      end if
      if (allocated(media%sggMtag)) bytes = bytes + bytesPerTag * size(media%sggMtag, kind=8)
   end function media_copy_bytes

   function tag_copy_bytes(tags, bytesPerTag) result(bytes)
      type(taglist_t), intent(in) :: tags
      integer(kind=8), intent(in) :: bytesPerTag
      integer(kind=8) :: bytes

      bytes = 0_8
      bytes = bytes + allocated_int3_bytes(tags%edge%x, bytesPerTag)
      bytes = bytes + allocated_int3_bytes(tags%edge%y, bytesPerTag)
      bytes = bytes + allocated_int3_bytes(tags%edge%z, bytesPerTag)
      bytes = bytes + allocated_int3_bytes(tags%face%x, bytesPerTag)
      bytes = bytes + allocated_int3_bytes(tags%face%y, bytesPerTag)
      bytes = bytes + allocated_int3_bytes(tags%face%z, bytesPerTag)
   end function tag_copy_bytes

   function allocated_int3_bytes(array, bytesPerElement) result(bytes)
      integer(kind=IKINDMTAG), allocatable, intent(in) :: array(:, :, :)
      integer(kind=8), intent(in) :: bytesPerElement
      integer(kind=8) :: bytes

      if (allocated(array)) then
         bytes = bytesPerElement * size(array, kind=8)
      else
         bytes = 0_8
      end if
   end function allocated_int3_bytes

   pure integer(kind=8) function cells_of(lim) result(elements)
      type(XYZlimit_t), intent(in) :: lim
      elements = int(lim%XE - lim%XI + 1, 8) * int(lim%YE - lim%YI + 1, 8) * int(lim%ZE - lim%ZI + 1, 8)
   end function cells_of

   ! Collective check of the memory still needed by this rank.
   subroutine evaluate_memory_budget(pendingBytes, status, comm, verdict)
      integer(kind=8), intent(in) :: pendingBytes
      type(system_memory_t), intent(in) :: status
      integer(kind=4), intent(in) :: comm
      type(memory_verdict_t), intent(out) :: verdict
      type(memory_verdict_c_t) :: cVerdict

      if (semba_evaluate_memory_budget(int(pendingBytes, c_int64_t), to_c_memory(status), &
                                       int(comm, c_int), cVerdict) /= 0) then
         call log_msg(LOG_FATAL, 'MEMORY', 'memory check failed: '//cpp_last_error())
      end if
      verdict = from_c_verdict(cVerdict)
   end subroutine evaluate_memory_budget

   ! Estimates whether pendingBytes still fit, and stops the run if they do not.
   subroutine check_memory_budget(pendingBytes, context)
      integer(kind=8), intent(in) :: pendingBytes
      character(len=*), intent(in) :: context

      type(system_memory_t) :: status
      type(memory_verdict_t) :: verdict
      integer(kind=4) :: comm

      call read_system_memory(status)
#ifdef CompileWithMPI
      comm = SUBCOMM_MPI
      if (comm == 0_4) comm = MPI_COMM_WORLD
#else
      comm = 0_4
#endif
      call evaluate_memory_budget(pendingBytes, status, comm, verdict)
      call report_memory_verdict(verdict, context)
   end subroutine check_memory_budget

   ! Logs the verdict on the reporting rank; a run that does not fit stops there.
   subroutine report_memory_verdict(verdict, context)
      type(memory_verdict_t), intent(in) :: verdict
      character(len=*), intent(in) :: context

      ! semba_report_memory_verdict has already written the FATAL message.
      if (semba_report_memory_verdict(to_c_verdict(verdict), context, len(context, c_size_t)) /= 0) then
         call abort_run()
      end if
   end subroutine report_memory_verdict

   function format_memory_verdict_message(verdict, context) result(message)
      type(memory_verdict_t), intent(in) :: verdict
      character(len=*), intent(in) :: context
      character(len=BUFSIZE) :: message

      call semba_format_memory_verdict_message(to_c_verdict(verdict), context, len(context, c_size_t), &
                                               message, len(message, c_size_t))
   end function format_memory_verdict_message

   function format_memory_amount(bytes) result(text)
      integer(kind=8), intent(in) :: bytes
      character(len=:), allocatable :: text
      character(len=32) :: buffer

      call semba_format_memory_amount(int(bytes, c_int64_t), buffer, len(buffer, c_size_t))
      text = trim(buffer)
   end function format_memory_amount

   function to_c_verdict(verdict) result(cVerdict)
      type(memory_verdict_t), intent(in) :: verdict
      type(memory_verdict_c_t) :: cVerdict
      integer :: i

      cVerdict%checked = merge(1_c_int32_t, 0_c_int32_t, verdict%checked)
      cVerdict%fits = merge(1_c_int32_t, 0_c_int32_t, verdict%fits)
      cVerdict%requiredBytes = int(verdict%requiredBytes, c_int64_t)
      cVerdict%availableBytes = int(verdict%availableBytes, c_int64_t)
      cVerdict%shortfallBytes = int(verdict%shortfallBytes, c_int64_t)
      cVerdict%offenderRank = int(verdict%offenderRank, c_int32_t)
      cVerdict%reportingRank = int(verdict%reportingRank, c_int32_t)
      cVerdict%commSize = int(verdict%commSize, c_int32_t)
      do i = 1, HOST_NAME_LENGTH
         cVerdict%offenderNode(i) = verdict%offenderNode(i:i)
      end do
   end function to_c_verdict

   function from_c_verdict(cVerdict) result(verdict)
      type(memory_verdict_c_t), intent(in) :: cVerdict
      type(memory_verdict_t) :: verdict
      integer :: i

      verdict%checked = cVerdict%checked /= 0
      verdict%fits = cVerdict%fits /= 0
      verdict%requiredBytes = int(cVerdict%requiredBytes, 8)
      verdict%availableBytes = int(cVerdict%availableBytes, 8)
      verdict%shortfallBytes = int(cVerdict%shortfallBytes, 8)
      verdict%offenderRank = int(cVerdict%offenderRank, 4)
      verdict%reportingRank = int(cVerdict%reportingRank, 4)
      verdict%commSize = int(cVerdict%commSize, 4)
      do i = 1, HOST_NAME_LENGTH
         verdict%offenderNode(i:i) = cVerdict%offenderNode(i)
      end do
   end function from_c_verdict

end module memoryBudget_m
