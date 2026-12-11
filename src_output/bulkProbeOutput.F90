module bulkProbeOutput_m
   use FDETYPES_m
   use utils_m
   use allocationUtils_m, only: alloc_and_init
   use outputTypes_m
   use outputUtils_m
   use outputDecomposition_m, only: partition_upper_z
   use Report_m, only: log_msg, LOG_INFO, LOG_FATAL
#ifdef CompileWithMPI
   use mpi
#endif
   implicit none
   private

   public :: init_bulk_probe_output, update_bulk_probe_output, flush_bulk_probe_output, &
             close_bulk_probe_output

contains

   subroutine init_bulk_probe_output(this, lowerBound, upperBound, field, domain, outputTypeExtension, mpidir, &
                                    append_to_file, sweeps, rank, rank_count)
      type(bulk_current_probe_output_t), intent(out) :: this
      type(cell_coordinate_t), intent(in) :: lowerBound, upperBound
      integer(kind=SINGLE), intent(in) :: mpidir, field
      character(len=BUFSIZE), intent(in) :: outputTypeExtension
      type(domain_t), intent(in) :: domain
      logical, intent(in), optional :: append_to_file
      ! Rank sweeps and layout. When given, each rank only sums the z-planes
      ! it owns, so the MPI sum counts every contour segment once.
      type(xyzlimit_t), intent(in), optional :: sweeps(:)
      integer, intent(in), optional :: rank, rank_count

      character(len=BUFSIZE) :: artifact_paths(1)
      character(len=13) :: data_header
      integer :: artifact_kinds(1)
#ifdef CompileWithMPI
      integer :: mpi_rank, ierr
#endif

      this%mainCoords = lowerBound
      this%auxCoords = upperBound
      this%component = field

      this%domain = domain
      this%path = get_output_path()
      if (present(sweeps) .and. present(rank) .and. present(rank_count)) then
         call set_owned_planes(this, field, sweeps, rank, rank_count)
      end if

#ifdef CompileWithMPI
      call MPI_Comm_rank(MPI_COMM_WORLD, mpi_rank, ierr)
      this%isWriter = mpi_rank == 0
#endif

      call alloc_and_init(this%timeStep, time_buffer_capacity(this%domain, SMALL_PROBE_BUFFER_SIZE), 0.0_RKIND_TIME)
      call alloc_and_init(this%valueForTime, time_buffer_capacity(this%domain, SMALL_PROBE_BUFFER_SIZE), 0.0_RKIND)
      artifact_paths(1) = trim(this%path)//'_'//TIMEEXTENSION//DATFILEEXTENSION
      artifact_kinds = OUTPUT_ARTIFACT_TEXT
      call declare_probe_artifacts(this%artifacts, artifact_paths, artifact_kinds)
      this%filePathTime = this%artifacts(1)%relative_path
      select case (field)
      case (IBLOQUEMX, IBLOQUEMY, IBLOQUEMZ)
         data_header = 't circulation'
      case default
         data_header = 't current'
      end select
      if (this%isWriter) then
         call open_data_file(this%filePathTime, this%path, TIMEEXTENSION, DATFILEEXTENSION, data_header, &
                             this%fileUnitTime, append=append_to_file)
         if (this%fileUnitTime == 0) call log_msg(LOG_FATAL, 'OUTPUT', 'Unable to open probe output file: '//trim(this%filePathTime))
      end if

   contains

      function get_output_path() result(outputPath)
         character(len=BUFSIZE)  :: probeBoundsExtension, prefixFieldExtension
         character(len=BUFSIZE) :: outputPath
         probeBoundsExtension = get_coordinates_extension(this%mainCoords, this%auxCoords, mpidir)
         prefixFieldExtension = get_prefix_extension(field, mpidir)
         outputPath = &
            trim(adjustl(outputTypeExtension))//'_'//trim(adjustl(prefixFieldExtension))//'_'//trim(adjustl(probeBoundsExtension))
         return
      end function get_output_path

   end subroutine init_bulk_probe_output

   subroutine set_owned_planes(this, field, sweeps, rank, rank_count)
      ! Clip only at the MPI cuts, as the outer domain planes belong to the
      ! single rank that holds them. Where neighbouring sweeps overlap, the
      ! higher rank owns the shared plane.
      type(bulk_current_probe_output_t), intent(inout) :: this
      integer(kind=SINGLE), intent(in) :: field
      type(xyzlimit_t), intent(in) :: sweeps(:)
      integer, intent(in) :: rank, rank_count

      integer :: direction, component, first_component

      select case (field)
      case (IBLOQUEMX, IBLOQUEMY, IBLOQUEMZ)
         first_component = IEX
      case default
         first_component = IHX
      end select

      do direction = 1, 3
         component = first_component + direction - 1
         if (rank > 0) this%ownedLowerZ(direction) = sweeps(component)%ZI
         if (rank < rank_count - 1) then
            this%ownedUpperZ(direction) = partition_upper_z(component, rank, rank_count, sweeps(component)%ZE)
         end if
      end do
   end subroutine set_owned_planes

   subroutine update_bulk_probe_output(this, step, field)
      type(bulk_current_probe_output_t), intent(inout) :: this
      real(kind=RKIND_TIME), intent(in) :: step
      type(field_data_t), intent(in) :: field

      integer(kind=SINGLE) :: i1_m, i2_m, j1_m, j2_m, k1_m, k2_m
      integer(kind=SINGLE) :: i1, i2, j1, j2, k1, k2
      integer(kind=SINGLE) :: iii, jjj, kkk
      integer(kind=SINGLE) :: kFirst, kLast
#ifdef CompileWithMPI
      integer :: ierr
      real(kind=RKIND) :: localValue
#endif

      real(kind=RKIND), pointer, dimension(:, :, :) :: xF, yF, zF
      real(kind=RKIND), pointer, dimension(:) :: dx, dy, dz

      i1_m = this%mainCoords%x
      j1_m = this%mainCoords%y
      k1_m = this%mainCoords%z
      i2_m = this%auxCoords%x
      j2_m = this%auxCoords%y
      k2_m = this%auxCoords%z

      i1 = i1_m
      j1 = j1_m
      k1 = k1_m
      i2 = i2_m
      j2 = j2_m
      k2 = k2_m

      xF => field%x
      yF => field%y
      zF => field%z
      dx => field%deltaX
      dy => field%deltaY
      dz => field%deltaZ

      this%nTime = this%nTime + 1
      this%timeStep(this%nTime) = step
      this%valueForTime(this%nTime) = 0.0_RKIND !Clear uninitialized value
      selectcase (this%component)
      case (IBLOQUEJX)
         do JJJ = j1, j2
            if (owns_plane(2, k1_m - 1)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + yF(i1_m, JJJ, k1_m - 1)*dy(JJJ)
            end if
            if (owns_plane(2, k2_m)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) - yF(i1_m, JJJ, k2_m)*dy(JJJ)
            end if
         end do
         call owned_z_span(k1, k2, kFirst, kLast)
         do KKK = kFirst, kLast
            this%valueForTime(this%nTime) = &
               this%valueForTime(this%nTime) + &
               (-zF(i1_m, j1_m - 1, KKK) + zF(i1_m, j2_m, KKK))*dz(KKK)
         end do

      case (IBLOQUEJY)
         call owned_z_span(k1, k2, kFirst, kLast)
         do KKK = kFirst, kLast
            this%valueForTime(this%nTime) = &
               this%valueForTime(this%nTime) + &
               (-zF(i2_m, j1_m, KKK) + zF(i1_m - 1, j1_m, KKK))*dz(KKK)
         end do
         do III = i1, i2
            if (owns_plane(1, k2_m)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + xF(III, j1_m, k2_m)*dx(III)
            end if
            if (owns_plane(1, k1_m - 1)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) - xF(III, j1_m, k1_m - 1)*dx(III)
            end if
         end do

      case (IBLOQUEJZ)
         if (owns_plane(1, k1_m)) then
            do III = i1, i2
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + &
                                               (xF(III, j1_m - 1, k1_m) - xF(III, j2_m, k1_m))*dx(III)
            end do
         end if
         if (owns_plane(2, k1_m)) then
            do JJJ = j1, j2
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + &
                                               (-yF(i1_m - 1, JJJ, k1_m) + yF(i2_m, JJJ, k1_m))*dy(JJJ)
            end do
         end if

      case (IBLOQUEMX)
         do JJJ = j1, j2
            if (owns_plane(2, k1_m)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) - yF(i1_m, JJJ, k1_m)*dy(JJJ)
            end if
            if (owns_plane(2, k2_m + 1)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + yF(i1_m, JJJ, k2_m + 1)*dy(JJJ)
            end if
         end do
         call owned_z_span(k1, k2, kFirst, kLast)
         do KKK = kFirst, kLast
            this%valueForTime(this%nTime) = &
               this%valueForTime(this%nTime) + &
               (zF(i1_m, j1_m, KKK) - zF(i1_m, j2_m + 1, KKK))*dz(KKK)
         end do

      case (IBLOQUEMY)
         call owned_z_span(k1, k2, kFirst, kLast)
         do KKK = kFirst, kLast
            this%valueForTime(this%nTime) = &
               this%valueForTime(this%nTime) + &
               (zF(i2_m + 1, j1_m, KKK) - zF(i1_m, j1_m, KKK))*dz(KKK)
         end do
         do III = i1, i2
            if (owns_plane(1, k2_m + 1)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) - xF(III, j1_m, k2_m + 1)*dx(III)
            end if
            if (owns_plane(1, k1_m)) then
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + xF(III, j1_m, k1_m)*dx(III)
            end if
         end do

      case (IBLOQUEMZ)
         if (owns_plane(1, k1_m)) then
            do III = i1, i2
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + &
                                               (-xF(III, j1_m, k1_m) + xF(III, j2_m + 1, k1_m))*dx(III)
            end do
         end if
         if (owns_plane(2, k1_m)) then
            do JJJ = j1, j2
               this%valueForTime(this%nTime) = this%valueForTime(this%nTime) + &
                                               (yF(i1_m, JJJ, k1_m) - yF(i2_m + 1, JJJ, k1_m))*dy(JJJ)
            end do
         end if

      end select

#ifdef CompileWithMPI
      localValue = this%valueForTime(this%nTime)
      call MPI_Allreduce(localValue, this%valueForTime(this%nTime), 1, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

   contains

      logical function owns_plane(direction, k)
         ! A plane of the x (1) or y (2) field component is summed when this
         ! rank owns it and holds it.
         integer, intent(in) :: direction
         integer(kind=SINGLE), intent(in) :: k
         integer(kind=SINGLE) :: kLower, kUpper

         if (direction == 1) then
            kLower = lbound(xF, 3)
            kUpper = ubound(xF, 3)
         else
            kLower = lbound(yF, 3)
            kUpper = ubound(yF, 3)
         end if
         owns_plane = k >= max(kLower, this%ownedLowerZ(direction)) .and. &
                      k <= min(kUpper, this%ownedUpperZ(direction))
      end function owns_plane

      subroutine owned_z_span(kStart, kEnd, first, last)
         ! z-segments summed by this rank: owned, held in zF, and with a length in dz.
         integer(kind=SINGLE), intent(in) :: kStart, kEnd
         integer(kind=SINGLE), intent(out) :: first, last

         first = max(kStart, lbound(zF, 3), lbound(dz, 1), this%ownedLowerZ(3))
         last = min(kEnd, ubound(zF, 3), ubound(dz, 1), this%ownedUpperZ(3))
      end subroutine owned_z_span

   end subroutine update_bulk_probe_output

   subroutine flush_bulk_probe_output(this)
      type(bulk_current_probe_output_t), intent(inout) :: this
      integer :: i, ios
      if (this%nTime <= 0) then
#ifdef CompileWithDebug
         call log_msg(LOG_INFO, 'OUTPUT', 'No data to write.')
#endif
          return
      end if

      if (this%isWriter) then
         if (this%fileUnitTime == 0) call open_append_data_file(this%fileUnitTime, this%filePathTime, ios)
         if (this%fileUnitTime == 0) call log_msg(LOG_FATAL, 'OUTPUT', 'Bulk probe output is not open: '//trim(this%filePathTime))
         do i = 1, this%nTime
            write (this%fileUnitTime, FMT) this%timeStep(i), this%valueForTime(i)
         end do
         flush (this%fileUnitTime)
      end if
      call clear_time_data()
   contains
      subroutine clear_time_data()
         this%timeStep = 0.0_RKIND_TIME
         this%valueForTime = 0.0_RKIND

         this%nTime = 0
      end subroutine clear_time_data
   end subroutine flush_bulk_probe_output

   subroutine close_bulk_probe_output(this)
      type(bulk_current_probe_output_t), intent(inout) :: this

      if (this%fileUnitTime /= 0) then
         close (this%fileUnitTime)
         this%fileUnitTime = 0
      end if
   end subroutine close_bulk_probe_output

end module bulkProbeOutput_m
