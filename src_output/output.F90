module output_m
   use FDETYPES_m
   use report_m
   use domain_m
   use outputUtils_m
   use directoryUtils_m, only: delete_file, remove_folder
   use pointProbeOutput_m
   use wireProbeOutput_m
   use bulkProbeOutput_m
   use lineProbeOutput_m
   use movieProbeOutput_m
   use frequencySliceProbeOutput_m
   use farFieldOutput_m
   use farfield_m, only: farfield_buffer_bytes
   use mapVTKOutput_m
   use outputDecomposition_m, only: output_partition_t, build_output_partition, point_is_owned_by_rank, &
                                    OUTPUT_PARTITION_SUCCESS, OUTPUT_PARTITION_INVALID_ARGUMENT
   use outputCollective_m, only: output_collective_t, init_output_collective, select_output_participants, &
                                 prepare_output_partition_publication, OUTPUT_COLLECTIVE_SUCCESS
   use outputTypes_m, only: solver_output_t, problem_info_t, output_artifact_t, &
                              spheric_domain_t, cell_coordinate_t, field_data_t, fields_reference_t, &
                              TIME_DOMAIN, FREQUENCY_DOMAIN, BOTH_DOMAIN, UNDEFINED_DOMAIN, volumetric_publication_t, &
                              OUTPUT_ARTIFACT_UNDEFINED, OUTPUT_TIME_BUFFER_SIZE, SMALL_PROBE_BUFFER_SIZE, &
                              time_buffer_capacity, outputFlushSteps_g
use memoryBudget_m, only: check_memory_budget
#ifdef CompileWithMPI
   use mpi
#endif
#ifdef CompileWithMTLN
   use Wire_bundles_mtln_m, only: GetSolverPtr
   use mtln_solver_m, only: mtln_solver_t => mtln_t
#endif

   implicit none
   private

   !===========================
   !  Public interface summary
   !===========================
   public :: solver_output_t
   public :: GetOutputs
   public :: init_outputs
   public :: update_outputs
   public :: flush_outputs
   public :: save_outputs_dft_state
   public :: load_outputs_dft_state
   public :: close_outputs
   public :: delete_outputs
   public :: GetOutputPartition
   public :: estimate_outputs_memory, report_outputs_memory, flush_cadence_from_counts
   public :: estimate_outputs_memory_from_requests, estimate_hdf5_workspace_bytes
   public :: POINT_PROBE_ID, WIRE_CURRENT_PROBE_ID, WIRE_CHARGE_PROBE_ID, BULK_PROBE_ID, &
             MOVIE_PROBE_ID, FREQUENCY_SLICE_PROBE_ID, FAR_FIELD_PROBE_ID, LINE_PROBE_ID, MTLN_PROBE_ID
   !===========================

   !===========================
   !  Private interface summary
   !===========================
   private :: get_required_output_count
   !===========================

   integer(kind=SINGLE), parameter :: UNDEFINED_PROBE = -1, &
                                      POINT_PROBE_ID = 0, &
                                      WIRE_CURRENT_PROBE_ID = 1, &
                                      WIRE_CHARGE_PROBE_ID = 2, &
                                      BULK_PROBE_ID = 3, &
                                      MOVIE_PROBE_ID = 5, &
                                      FREQUENCY_SLICE_PROBE_ID = 6, &
                                      FAR_FIELD_PROBE_ID = 7, &
                                      MAPVTK_ID = 8, LINE_PROBE_ID = 9, MTLN_PROBE_ID = 10

   character(len=*), parameter :: OUTPUT_KIND_NAMES(0:MTLN_PROBE_ID) = [character(len=16) :: &
                                  'point', 'wire current', 'wire charge', 'bulk current', '', 'movie', &
                                  'frequency slice', 'far field', 'map VTK', 'line', 'MTLN']

   real(kind=RKIND), save           ::  eps0, mu0
   real(kind=RKIND), pointer, dimension(:), save  ::  InvEps, InvMu
   type(solver_output_t), pointer, dimension(:), save  ::  outputs
   type(output_partition_t), allocatable, save :: outputPartitions(:)
   type(problem_info_t), save, target :: problemInfo

   interface init_solver_output
      module procedure &
         init_point_probe_output, &
         init_wire_current_probe_output, &
         init_wire_charge_probe_output, &
         init_bulk_probe_output, &
         init_line_probe_output, &
         init_movie_probe_output, &
         init_frequency_slice_probe_output, &
         init_farField_probe_output, &
         init_mapvtk_output
   end interface

   interface update_solver_output
      module procedure &
         update_point_probe_output, &
         update_wire_current_probe_output, &
         update_wire_charge_probe_output, &
         update_bulk_probe_output, &
         update_line_probe_output, &
         update_movie_probe_output, &
         update_frequency_slice_probe_output, &
         update_farField_probe_output
   end interface

   interface flush_solver_output
      module procedure &
         flush_point_probe_output, &
         flush_wire_current_probe_output, &
         flush_wire_charge_probe_output, &
         flush_bulk_probe_output, &
         flush_line_probe_output, &
         flush_movie_probe_output, &
         flush_frequency_slice_probe_output, &
         flush_farField_probe_output

   end interface

   interface close_solver_output
      module procedure close_point_probe_output
      module procedure close_wire_current_probe_output
      module procedure close_wire_charge_probe_output
      module procedure close_bulk_probe_output
      module procedure close_line_probe_output
      module procedure close_movie_probe_output
      module procedure close_frequency_slice_probe_output
   end interface
contains

   function GetOutputs() result(r)
      type(solver_output_t), pointer, dimension(:)  ::  r
      r => outputs
      return
   end function

   subroutine GetOutputPartition(output_index, partition, status)
      integer, intent(in) :: output_index
      type(output_partition_t), intent(out) :: partition
      integer, intent(out) :: status

      partition = output_partition_t()
      if (.not. allocated(outputPartitions) .or. output_index < 1 .or. output_index > size(outputPartitions)) then
         status = OUTPUT_PARTITION_INVALID_ARGUMENT
         return
      end if

      partition = outputPartitions(output_index)
      status = OUTPUT_PARTITION_SUCCESS
   end subroutine GetOutputPartition

   subroutine init_outputs(sgg, media, sinpml_fullsize, materialTags, bounds, control, observationsExists, &
                           wiresExists, eps0_input, mu0_input, farFieldsExists)

      type(SGGFDTDINFO_t), intent(in) ::  sgg
      type(media_matrices_t), target, intent(in) :: media
      type(limit_t), dimension(:), target, intent(in)  ::  SINPML_fullsize
      type(bounds_t), intent(in), target :: bounds
      type(taglist_t), intent(in), target :: materialTags
      type(sim_control_t), intent(in) :: control
      logical, intent(inout) :: wiresExists
      logical, intent(out) :: observationsExists
      real(kind=RKIND), intent(in), optional :: eps0_input, mu0_input
      logical, intent(out), optional :: farFieldsExists

      type(domain_t) :: domain
      type(spheric_domain_t) :: sphericRange
      type(cell_coordinate_t) :: lowerBound, upperBound, localMapLower, localMapUpper
      type(cell_coordinate_t) :: globalMapLower, globalMapUpper
      integer(kind=SINGLE) :: i, ii, outputRequestType
      integer(kind=SINGLE) :: NODE
      integer(kind=SINGLE) :: outputCount
      integer(kind=SINGLE) :: requestedOutputs
      integer(kind=8) :: requestBytes, hdf5Bytes
      logical :: mapHasData
      character(len=BUFSIZE) :: outputTypeExtension
#ifdef CompileWithMPI
      character(len=BUFSIZE) :: localMapPath
      character(len=BUFSIZE), allocatable :: mapPiecePaths(:)
      integer :: localMapMinimum(3), localMapMaximum(3), globalMapMinimum(3), globalMapMaximum(3)
      integer :: mpiError
#endif

#ifdef CompileWithMTLN
      logical :: thereAreMtlnObservations = .false.
#endif
      observationsExists = .false.
      if (present(farFieldsExists)) farFieldsExists = .false.
      eps0 = EPSILON_VACUUM
      mu0 = MU_VACUUM
      if (present(eps0_input)) eps0 = eps0_input
      if (present(mu0_input)) mu0 = mu0_input
      if (control%resume) call set_resume_trim_time(control%resume_time)
      requestedOutputs = get_required_output_count(sgg)

      problemInfo%geometryToMaterialData => media
      problemInfo%materialList => sgg%Med
      problemInfo%simulationBounds => bounds
      problemInfo%problemDimension => SINPML_fullsize
      problemInfo%materialTag => materialTags
      problemInfo%xSteps => sgg%LineX
      problemInfo%ySteps => sgg%LineY
      problemInfo%zSteps => sgg%LineZ

      outputs => NULL()
      allocate (outputs(requestedOutputs))
      if (allocated(outputPartitions)) deallocate (outputPartitions)
      allocate (outputPartitions(requestedOutputs))

      allocate (InvEps(lbound(sgg%Med, 1):ubound(sgg%Med, 1)), &
                InvMu(lbound(sgg%Med, 1):ubound(sgg%Med, 1)))
      outputCount = 0

      InvEps = 1.0_RKIND/(eps0*sgg%Med%Epr)
      InvMu = 1.0_RKIND/(mu0*sgg%Med%Mur)


#ifdef CompileWithMTLN
      ! Only an MTLN run has MTLN probes: a Holland run gets no false warning
      if (trim(adjustl(control%wiresflavor)) == 'mtln') then
         block
            type(mtln_solver_t), pointer :: mtln_solver
            integer :: i, j
            mtln_solver => GetSolverPtr()
            if (.not. allocated(mtln_solver%bundles)) then
               if (control%layoutnumber == 0) then
                  call log_msg(LOG_WARN, 'OUTPUT', 'mtln solver has not bundles allocated. No MTLN bundle requests were found.')
               end if
            else if (size(mtln_solver%bundles) == 0) then
               if (control%layoutnumber == 0) then
                  call log_msg(LOG_WARN, 'OUTPUT', 'mtln solver has not bundles registered. No MTLN bundle requests were found.')
               end if
            else
               mtlnObservationExist: do i = 1, size(mtln_solver%bundles)
                  if (.not. allocated(mtln_solver%bundles(i)%probes)) cycle
                  do j = 1, size(mtln_solver%bundles(i)%probes)
                     if (mtln_solver%bundles(i)%probes(j)%output_writer_rank >= 0) then
                        thereAreMtlnObservations = .true.
                        exit mtlnObservationExist
                     end if
                  end do
               end do mtlnObservationExist
            end if
         end block
      end if
#endif

      call choose_flush_steps(sgg, control)
      call estimate_outputs_memory_from_requests(sgg, control, requestBytes)
      call estimate_hdf5_workspace_bytes(sgg, control, hdf5Bytes)
      call check_memory_budget(requestBytes + hdf5Bytes, 'before output initialization')

      do ii = 1, sgg%NumberRequest
         domain = preprocess_domain(sgg%Observation(ii), sgg%time, sgg%dt, control%finaltimestep, &
                                    control%saveall)
         if (domain%domainType == UNDEFINED_DOMAIN) cycle
         do i = 1, sgg%Observation(ii)%nP
            lowerBound%x = sgg%observation(ii)%P(i)%XI
            lowerBound%y = sgg%observation(ii)%P(i)%YI
            lowerBound%z = sgg%observation(ii)%P(i)%ZI

            upperBound%x = sgg%observation(ii)%P(i)%XE
            upperBound%y = sgg%observation(ii)%P(i)%YE
            upperBound%z = sgg%observation(ii)%P(i)%ZE
            NODE = sgg%observation(ii)%P(i)%NODE

            outputTypeExtension = trim(adjustl(control%nInputRoot))//'_'//trim(adjustl(sgg%observation(ii)%outputrequest))

            outputRequestType = sgg%observation(ii)%P(i)%what
            select case (outputRequestType)
            case (MAPVTK)
               call get_local_map_bounds(lowerBound, upperBound, localMapLower, localMapUpper, mapHasData)
               globalMapLower = localMapLower
               globalMapUpper = localMapUpper
#ifdef CompileWithMPI
               if (control%num_procs > 1) then
                  localMapMinimum = huge(0)
                  localMapMaximum = -huge(0)
                  if (mapHasData) then
                     localMapMinimum = [localMapLower%x, localMapLower%y, localMapLower%z]
                     localMapMaximum = [localMapUpper%x, localMapUpper%y, localMapUpper%z]
                  end if
                  call MPI_Allreduce(localMapMinimum, globalMapMinimum, 3, MPI_INTEGER, MPI_MIN, &
                                     SUBCOMM_MPI, mpiError)
                  if (mpiError /= MPI_SUCCESS) then
                     call log_msg(LOG_FATAL, 'OUTPUT', &
                                      'Unable to determine distributed geometry map lower bounds')
                  end if
                  call MPI_Allreduce(localMapMaximum, globalMapMaximum, 3, MPI_INTEGER, MPI_MAX, &
                                     SUBCOMM_MPI, mpiError)
                  if (mpiError /= MPI_SUCCESS) then
                     call log_msg(LOG_FATAL, 'OUTPUT', &
                                      'Unable to determine distributed geometry map upper bounds')
                  end if
                  globalMapLower = cell_coordinate_t(globalMapMinimum(1), globalMapMinimum(2), globalMapMinimum(3))
                  globalMapUpper = cell_coordinate_t(globalMapMaximum(1), globalMapMaximum(2), globalMapMaximum(3))
               end if
#endif
               outputCount = outputCount + 1
               outputs(outputCount)%outputID = MAPVTK_ID
               allocate (outputs(outputCount)%mapvtkOutput)
               call init_solver_output(outputs(outputCount)%mapvtkOutput, localMapLower, localMapUpper, &
                                       globalMapLower, globalMapUpper, mapHasData, outputRequestType, &
                                       outputTypeExtension, control%mpidir, problemInfo)
               if (mapHasData) then
                  call create_geometry_simulation_vtu(outputs(outputCount)%mapvtkOutput, control, sgg%LineX, sgg%LineY, &
                                                      sgg%LineZ, problemInfo)
               end if
#ifdef CompileWithMPI
               if (control%num_procs > 1) then
                  localMapPath = ''
                  if (mapHasData) localMapPath = outputs(outputCount)%mapvtkOutput%artifacts(1)%relative_path
                  allocate (mapPiecePaths(control%num_procs))
                  call MPI_Allgather(localMapPath, BUFSIZE, MPI_CHARACTER, mapPiecePaths, BUFSIZE, &
                                     MPI_CHARACTER, SUBCOMM_MPI, mpiError)
                  if (mpiError /= MPI_SUCCESS) then
                     call log_msg(LOG_FATAL, 'OUTPUT', &
                                      'Unable to collect distributed geometry map paths')
                  end if
                  call MPI_Barrier(SUBCOMM_MPI, mpiError)
                  if (mpiError /= MPI_SUCCESS) then
                     call log_msg(LOG_FATAL, 'OUTPUT', &
                                      'Unable to synchronize distributed geometry map output')
                  end if
                  if (control%layoutnumber == 0) then
                     call create_parallel_geometry_vtu(outputs(outputCount)%mapvtkOutput, mapPiecePaths)
                  end if
                  deallocate (mapPiecePaths)
               end if
#endif

            case (IEX, IEY, IEZ, IHX, IHY, IHZ)
               if (.not. point_is_owned_by_rank(lowerBound, outputRequestType, control%layoutnumber, &
                                                max(control%num_procs, 1), sweep_of(outputRequestType))) cycle
               outputCount = outputCount + 1
               outputs(outputCount)%outputID = POINT_PROBE_ID

               allocate (outputs(outputCount)%pointProbe)
                 call init_solver_output(outputs(outputCount)%pointProbe, lowerBound, outputRequestType, domain, &
                                       outputTypeExtension, control%mpidir, sgg%dt, sgg%NumPlaneWaves >= 1, &
                                       append_to_file=control%resume)
            case (IJX, IJY, IJZ)
               if (wiresExists) then
                  outputCount = outputCount + 1
                  outputs(outputCount)%outputID = WIRE_CURRENT_PROBE_ID

                  allocate (outputs(outputCount)%wireCurrentProbe)
                   call init_solver_output(outputs(outputCount)%wireCurrentProbe, lowerBound, NODE, outputRequestType, &
                                           domain, problemInfo%materialList, outputTypeExtension, control%mpidir, &
                                           control%wiresflavor, append_to_file=control%resume)
               end if

            case (IQX, IQY, IQZ)
               outputCount = outputCount + 1
               outputs(outputCount)%outputID = WIRE_CHARGE_PROBE_ID

               allocate (outputs(outputCount)%wireChargeProbe)
                 call init_solver_output(outputs(outputCount)%wireChargeProbe, lowerBound, NODE, outputRequestType, &
                                         domain, outputTypeExtension, control%mpidir, control%wiresflavor, &
                                         append_to_file=control%resume)

            case (IBLOQUEJX, IBLOQUEJY, IBLOQUEJZ, IBLOQUEMX, IBLOQUEMY, IBLOQUEMZ)
               outputCount = outputCount + 1
               outputs(outputCount)%outputID = BULK_PROBE_ID

               allocate (outputs(outputCount)%bulkCurrentProbe)
                 call init_solver_output(outputs(outputCount)%bulkCurrentProbe, lowerBound, upperBound, outputRequestType, &
                                         domain, outputTypeExtension, control%mpidir, append_to_file=control%resume, &
                                         sweeps=sgg%Sweep, rank=control%layoutnumber, &
                                         rank_count=max(control%num_procs, 1))

            case (LINEINTEGRAL)
               if (domain%domainType /= TIME_DOMAIN) then
                  call log_msg(LOG_FATAL, 'OUTPUT', 'Line probes only support the time domain')
               else
                  outputCount = outputCount + 1
                  outputs(outputCount)%outputID = LINE_PROBE_ID
                  allocate (outputs(outputCount)%lineProbe)
                  call init_line_probe_output(outputs(outputCount)%lineProbe, sgg%observation(ii)%P(i)%line, domain, &
                                              trim(outputTypeExtension)//'_LI', &
                                              sgg%Sweep, control%layoutnumber, control%num_procs, &
                                              append_to_file=control%resume)
               end if

            case (ICUR, IMEC, IMHC, ICURX, ICURY, ICURZ, IEXC, IEYC, IEZC, IHXC, IHYC, IHZC)
               if (domain%domainType == TIME_DOMAIN) then
                  block
                     type(volumetric_publication_t) :: publication
                     outputCount = outputCount + 1
                     outputs(outputCount)%outputID = MOVIE_PROBE_ID
                     call attach_output_partition(outputCount)
                     call configure_output_publication(outputCount, publication)
                     allocate (outputs(outputCount)%movieProbe)
                     call init_solver_output(outputs(outputCount)%movieProbe, publication, outputRequestType, domain, &
                                             control, problemInfo, outputTypeExtension)
                  end block
               else if (domain%domainType == FREQUENCY_DOMAIN) then
                  block
                     type(volumetric_publication_t) :: publication
                     outputCount = outputCount + 1
                     outputs(outputCount)%outputID = FREQUENCY_SLICE_PROBE_ID
                     call attach_output_partition(outputCount)
                     call configure_output_publication(outputCount, publication)
                     allocate (outputs(outputCount)%frequencySliceProbe)
                     call init_solver_output(outputs(outputCount)%frequencySliceProbe, publication, sgg%dt, &
                                             outputRequestType, domain, outputTypeExtension, control, problemInfo)
                  end block
               end if
            case (farfield)
               sphericRange = preprocess_polar_range(sgg%Observation(ii))

               outputCount = outputCount + 1
               outputs(outputCount)%outputID = FAR_FIELD_PROBE_ID
               !restart fields must carry the far-field state whenever a far-field probe exists
               if (present(farFieldsExists)) farFieldsExists = .true.
               allocate (outputs(outputCount)%farFieldOutput)
#ifdef CompileWithMPI
               call configure_far_field_mpi(outputs(outputCount), lowerBound, upperBound)
#endif
                call init_solver_output(outputs(outputCount)%farFieldOutput, sgg, lowerBound, upperBound, outputRequestType, domain, sphericRange, outputTypeExtension, sgg%Observation(ii)%FileNormalize, control, problemInfo, &
#ifdef CompileWithMPI
                                       outputs(outputCount)%MPISubcomm, outputs(outputCount)%MPIRoot, &
#endif
                                       eps0, mu0)
            case default
               call log_msg(LOG_FATAL, 'OUTPUT', 'OutputRequestType type not implemented yet on new observations')
            end select
         end do
      end do
      if (outputCount /= requestedOutputs) then
         call remove_unused_outputs(outputs)
         outputCount = size(outputs)
      end if
      if (outputCount /= 0) observationsExists = .true.
#ifdef CompileWithMTLN
      observationsExists = observationsExists .or. thereAreMtlnObservations
#endif
      return
   contains
   ! Halves the line/movie flush period until the time buffers of all movies fit MOVIE_BUFFER_BUDGET bytes per rank.
   ! A full-domain movie keeps OUTPUT_TIME_BUFFER_SIZE frames of every cell otherwise, which does not fit for large meshes.
   ! The period stays a power of two so it divides SMALL_PROBE_BUFFER_SIZE, and is the same on every rank.
   subroutine choose_flush_steps(sgg, control)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      type(sim_control_t), intent(in) :: control
      integer(kind=8), parameter :: MOVIE_BUFFER_BUDGET = 1073741824_8
      integer(kind=8) :: frameBytes
      integer :: ii, i
      type(domain_t) :: domain
#ifdef CompileWithMPI
      integer :: localSteps, mpiError
#endif

      frameBytes = 0
      do ii = 1, sgg%NumberRequest
         domain = preprocess_domain(sgg%Observation(ii), sgg%time, sgg%dt, control%finaltimestep, control%saveall)
         if (domain%domainType /= TIME_DOMAIN) cycle
         do i = 1, sgg%Observation(ii)%nP
            associate (p => sgg%Observation(ii)%P(i))
               select case (p%what)
               case (ICUR, IMEC, IMHC, ICURX, ICURY, ICURZ, IEXC, IEYC, IEZC, IHXC, IHYC, IHZC)
                  ! module movies buffer x, y and z; single-component movies buffer one component
                  frameBytes = frameBytes + merge(3_8, 1_8, any([ICUR, IMEC, IMHC] == p%what))*RKIND* &
                               int(p%XE - p%XI + 1, 8)*int(p%YE - p%YI + 1, 8)*int(p%ZE - p%ZI + 1, 8)
               end select
            end associate
         end do
      end do

      outputFlushSteps_g = OUTPUT_TIME_BUFFER_SIZE
      do while (outputFlushSteps_g > 1 .and. outputFlushSteps_g*frameBytes > MOVIE_BUFFER_BUDGET)
         outputFlushSteps_g = outputFlushSteps_g/2
      end do
#ifdef CompileWithMPI
      if (control%num_procs > 1) then
         localSteps = outputFlushSteps_g
         call MPI_Allreduce(localSteps, outputFlushSteps_g, 1, MPI_INTEGER, MPI_MIN, SUBCOMM_MPI, mpiError)
      end if
#endif
   end subroutine choose_flush_steps

#ifdef CompileWithMPI
      subroutine configure_far_field_mpi(output, lower_bound, upper_bound)
         type(solver_output_t), intent(inout) :: output
         type(cell_coordinate_t), intent(in) :: lower_bound, upper_bound
         integer :: color, ierr, root_candidate

         output%MPISubcomm = -1
         if (lower_bound%z <= sgg%SINPMLSweep(IHZ)%ZE .and. &
             upper_bound%z >= sgg%SINPMLSweep(IHZ)%ZI) then
            output%MPISubcomm = 1
         end if
         root_candidate = -1
         if (lower_bound%z >= sgg%SINPMLSweep(IHZ)%ZI .and. &
             lower_bound%z < sgg%SINPMLSweep(IHZ)%ZE) then
            root_candidate = control%layoutnumber
         end if
         call MPI_AllReduce(root_candidate, output%MPIRoot, 1_4, MPI_INTEGER, MPI_MAX, SUBCOMM_MPI, ierr)

         color = MPI_UNDEFINED
         if (output%MPISubcomm == 1) color = 0
         call MPI_Comm_split(SUBCOMM_MPI, color, control%layoutnumber, output%MPISubcomm, ierr)
      end subroutine configure_far_field_mpi
#endif

      subroutine attach_output_partition(output_index)
         integer(kind=SINGLE), intent(in) :: output_index
         integer :: field_component, partition_status

         field_component = fieldo(outputRequestType, 'Z')
         call build_output_partition(lowerBound, upperBound, SINPML_fullsize(field_component), &
                                     sweep_of(field_component), field_component, control%layoutnumber, &
                                     max(control%num_procs, 1), outputPartitions(output_index), partition_status)
         if (partition_status /= OUTPUT_PARTITION_SUCCESS) return

      end subroutine attach_output_partition

      function sweep_of(component) result(local_sweep)
         integer(kind=SINGLE), intent(in) :: component
         type(limit_t) :: local_sweep

         local_sweep%XI = sgg%Sweep(component)%XI
         local_sweep%XE = sgg%Sweep(component)%XE
         local_sweep%YI = sgg%Sweep(component)%YI
         local_sweep%YE = sgg%Sweep(component)%YE
         local_sweep%ZI = sgg%Sweep(component)%ZI
         local_sweep%ZE = sgg%Sweep(component)%ZE
         local_sweep%NX = local_sweep%XE - local_sweep%XI + 1
         local_sweep%NY = local_sweep%YE - local_sweep%YI + 1
         local_sweep%NZ = local_sweep%ZE - local_sweep%ZI + 1
      end function sweep_of

      subroutine configure_output_publication(output_index, publication)
         integer(kind=SINGLE), intent(in) :: output_index
         type(volumetric_publication_t), intent(out) :: publication
         type(output_collective_t) :: collective
         integer, allocatable :: participants(:)
         logical, allocatable :: rank_has_data(:)
         integer :: collective_status, owner_rank
         logical :: parallel_hdf5_available
#ifdef CompileWithMPI
         integer :: color, ierr
#endif

         publication = volumetric_publication_t()
         allocate (rank_has_data(max(control%num_procs, 1)))
#ifdef CompileWithMPI
         if (control%num_procs > 1) then
            call MPI_Allgather(outputPartitions(output_index)%has_data, 1, MPI_LOGICAL, rank_has_data, 1, &
                               MPI_LOGICAL, SUBCOMM_MPI, ierr)
            if (ierr /= MPI_SUCCESS) then
               call log_msg(LOG_FATAL, 'OUTPUT', &
                                'Unable to identify distributed output participants')
            end if
         else
            rank_has_data(1) = outputPartitions(output_index)%has_data
         end if
#else
         rank_has_data(1) = outputPartitions(output_index)%has_data
#endif

         parallel_hdf5_available = .false.
#ifdef XDMF_HDF5_PARALLEL_AVAILABLE
         parallel_hdf5_available = .true.
#endif
         call init_output_collective(collective, control%layoutnumber, max(control%num_procs, 1), 0, &
                                     parallel_hdf5_available, collective_status)
         if (collective_status == OUTPUT_COLLECTIVE_SUCCESS) then
            call select_output_participants(collective, rank_has_data, participants, owner_rank, collective_status)
            collective%collective_publication_available = parallel_hdf5_available .and. size(participants) > 1
         end if
         if (collective_status == OUTPUT_COLLECTIVE_SUCCESS) then
            call prepare_output_partition_publication(collective, participants, owner_rank, &
                                                      outputPartitions(output_index), &
                                                      publication%local_participates, publication%mode, &
                                                      collective_status)
         end if
         if (collective_status /= OUTPUT_COLLECTIVE_SUCCESS) then
            call log_msg(LOG_FATAL, 'OUTPUT', &
                             'Unable to configure distributed output publication')
         end if

         publication%participant_ranks = participants
         publication%owner_rank = owner_rank
         publication%local_is_owner = control%layoutnumber == owner_rank
         publication%file_offset = outputPartitions(output_index)%file_offset
         publication%local_shape = outputPartitions(output_index)%local_shape
         publication%global_lower = outputPartitions(output_index)%global_lower
         publication%global_upper = outputPartitions(output_index)%global_upper

#ifdef CompileWithMPI
         if (control%num_procs > 1) then
            color = MPI_UNDEFINED
            if (publication%local_participates) color = 0
            call MPI_Comm_split(SUBCOMM_MPI, color, control%layoutnumber, publication%communicator, ierr)
            if (ierr /= MPI_SUCCESS) then
               call log_msg(LOG_FATAL, 'OUTPUT', &
                                'Unable to create distributed output communicator')
            end if
            if (publication%local_participates) then
               publication%owns_communicator = .true.
               call MPI_Comm_rank(publication%communicator, publication%communicator_rank, ierr)
               call MPI_Comm_size(publication%communicator, publication%communicator_size, ierr)
            end if
         else
            publication%communicator = MPI_COMM_WORLD
         end if
#endif
      end subroutine configure_output_publication

      subroutine get_local_map_bounds(request_lower, request_upper, local_lower, local_upper, has_data)
         type(cell_coordinate_t), intent(in) :: request_lower, request_upper
         type(cell_coordinate_t), intent(out) :: local_lower, local_upper
         logical, intent(out) :: has_data
         integer :: field

         local_lower = request_lower
         local_upper = request_upper
         do field = IEX, IHZ
            ! Restrict iteration to owned cells; isEdge uses Alloc halos for neighbours.
            local_lower%x = max(local_lower%x, sgg%Sweep(field)%XI)
            local_lower%y = max(local_lower%y, sgg%Sweep(field)%YI)
            local_lower%z = max(local_lower%z, sgg%Sweep(field)%ZI)
            local_upper%x = min(local_upper%x, sgg%Sweep(field)%XE)
            local_upper%y = min(local_upper%y, sgg%Sweep(field)%YE)
            local_upper%z = min(local_upper%z, sgg%Sweep(field)%ZE)
         end do
         has_data = local_lower%x <= local_upper%x .and. local_lower%y <= local_upper%y .and. &
                    local_lower%z <= local_upper%z
      end subroutine get_local_map_bounds

       function preprocess_domain(observation, timeArray, simulationTimeStep, finalStepIndex, globalSaveAll) &
          result(newDomain)
          type(Obses_t), intent(in) :: observation
          real(kind=RKIND_TIME), pointer, dimension(:), intent(in) :: timeArray
          real(kind=RKIND_TIME), intent(in) :: simulationTimeStep
          integer(kind=4), intent(in) :: finalStepIndex
          logical, intent(in) :: globalSaveAll
          type(domain_t) :: newDomain

          integer(kind=SINGLE) :: nFreq
          integer :: simulationEndIndex
          logical :: saveAllTimeSteps

          if (observation%TimeDomain .and. observation%FreqDomain) then
             nFreq = frequency_count(observation)
             newdomain = domain_t(real(observation%InitialTime, kind=RKIND_TIME), &
                                 real(observation%FinalTime, kind=RKIND_TIME), &
                                 real(observation%TimeStep, kind=RKIND_TIME), &
                                 observation%InitialFreq, frequency_stop(observation, nFreq), nFreq, .false.)

         else if (observation%TimeDomain) then
            newdomain = domain_t(real(observation%InitialTime, kind=RKIND_TIME), &
                                 real(observation%FinalTime, kind=RKIND_TIME), &
                                 real(observation%TimeStep, kind=RKIND_TIME))

          else if (observation%FreqDomain) then
            nFreq = frequency_count(observation)
            newdomain = domain_t(observation%InitialFreq, frequency_stop(observation, nFreq), nFreq, &
                                 logarithmicspacing=.false.)

          else
             newDomain = domain_t()
          end if

          newDomain%transferFlag = observation%transferFlag
          if (observation%transferFlag) newDomain%normalizationFile = observation%FileNormalize

          if (any(newDomain%domainType == [TIME_DOMAIN, BOTH_DOMAIN])) then
             simulationEndIndex = min(max(finalStepIndex + 2, lbound(timeArray, 1)), ubound(timeArray, 1))
             saveAllTimeSteps = globalSaveAll .or. observation%FinalTime < tiny(1.0_RKIND) .or. &
                                observation%TimeStep < tiny(1.0_RKIND)
             if (saveAllTimeSteps) then
                newDomain%tstart = 0.0_RKIND_TIME
                newDomain%tstop = timeArray(simulationEndIndex)
                newDomain%tstep = simulationTimeStep
             else
                newDomain%tstart = max(0.0_RKIND_TIME, newDomain%tstart)
                newDomain%tstop = min(timeArray(simulationEndIndex), newDomain%tstop)
                newDomain%tstop = max(newDomain%tstart, newDomain%tstop)
                newDomain%tstep = max(simulationTimeStep, newDomain%tstep)
             end if
             newDomain%tstride = max(1_SINGLE, int(newDomain%tstep/simulationTimeStep, kind=SINGLE))
          end if
          return
       end function preprocess_domain

      function preprocess_polar_range(observation) result(sphericDomain)
         type(spheric_domain_t) :: sphericDomain
         type(Obses_t), intent(in) :: observation

         sphericDomain%phiStart = observation%phiStart
         sphericDomain%phiStop = observation%phiStop
         sphericDomain%phiStep = observation%phiStep
         sphericDomain%thetaStart = observation%thetaStart
         sphericDomain%thetaStop = observation%thetaStop
         sphericDomain%thetaStep = observation%thetaStep
      end function preprocess_polar_range

   end subroutine init_outputs

   subroutine update_outputs(control, discreteTime, timeIndx, fieldsReference, sgg)
      integer(kind=SINGLE), intent(in) :: timeIndx
      real(kind=RKIND_TIME), intent(in) :: discreteTime
      integer(kind=SINGLE) :: i, id
      type(sim_control_t), intent(in) :: control
      real(kind=RKIND), pointer, dimension(:, :, :) :: fieldComponent
      type(field_data_t) :: fieldReference
      type(fields_reference_t), intent(in) :: fieldsReference
      type(SGGFDTDINFO_t), intent(in), optional :: sgg
      logical :: timeSampleDue

      do i = 1, size(outputs)
         timeSampleDue = time_sample_due(outputs(i), timeIndx, discreteTime)
         select case (outputs(i)%outputID)
         case (POINT_PROBE_ID)
            ! Called every step: its frequency-domain DFT accumulates regardless of time sampling.
            fieldComponent => get_field_component(outputs(i)%pointProbe%component, fieldsReference) !Each component requires different values but I don't know how to obtain them
            if (present(sgg)) then
               call update_solver_output(outputs(i)%pointProbe, discreteTime, fieldComponent, sgg, timeSampleDue)
            else
               call update_solver_output(outputs(i)%pointProbe, discreteTime, fieldComponent, &
                                         saveTimeSample=timeSampleDue)
            end if
         case (WIRE_CURRENT_PROBE_ID)
            if (.not. timeSampleDue) cycle
            call update_solver_output(outputs(i)%wireCurrentProbe, discreteTime, control, InvEps, InvMu)
         case (WIRE_CHARGE_PROBE_ID)
            if (.not. timeSampleDue) cycle
            call update_solver_output(outputs(i)%wireChargeProbe, discreteTime)
         case (BULK_PROBE_ID)
            if (.not. timeSampleDue) cycle
            fieldReference = get_field_reference(outputs(i)%bulkCurrentProbe%component, fieldsReference)
            call update_solver_output(outputs(i)%bulkCurrentProbe, discreteTime, fieldReference)
         case (LINE_PROBE_ID)
            if (.not. timeSampleDue) cycle
            call update_solver_output(outputs(i)%lineProbe, discreteTime, fieldsReference%E)
         case (MOVIE_PROBE_ID)
            if (.not. timeSampleDue) cycle
            call update_solver_output(outputs(i)%movieProbe, discreteTime, fieldsReference, control, problemInfo)
         case (FREQUENCY_SLICE_PROBE_ID)
            call update_solver_output(outputs(i)%frequencySliceProbe, discreteTime, fieldsReference, control, problemInfo)
         case (FAR_FIELD_PROBE_ID)
            call update_solver_output(outputs(i)%farFieldOutput, timeIndx, problemInfo%simulationBounds, fieldsReference)
         case (MAPVTK_ID)
         case (MTLN_PROBE_ID)
         case default
            call log_msg(LOG_FATAL, 'OUTPUT', 'Output update not implemented')
         end select
      end do

   end subroutine update_outputs

   ! Single sampling rule for every time-domain probe. Also guards the buffers sized by
   ! time_buffer_capacity, which assume outputs are flushed every OUTPUT_TIME_BUFFER_SIZE steps
   ! (SMALL_PROBE_BUFFER_SIZE for point, wire and bulk probes).
   logical function time_sample_due(output, timeIndex, discreteTime) result(sampleDue)
      type(solver_output_t), intent(in) :: output
      integer(kind=SINGLE), intent(in) :: timeIndex
      real(kind=RKIND_TIME), intent(in) :: discreteTime

      select case (output%outputID)
      case (POINT_PROBE_ID)
         sampleDue = is_time_sample_due(output%pointProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%pointProbe%nTime, output%pointProbe%timeStep)
      case (WIRE_CURRENT_PROBE_ID)
         sampleDue = is_time_sample_due(output%wireCurrentProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%wireCurrentProbe%nTime, output%wireCurrentProbe%timeStep)
      case (WIRE_CHARGE_PROBE_ID)
         sampleDue = is_time_sample_due(output%wireChargeProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%wireChargeProbe%nTime, output%wireChargeProbe%timeStep)
      case (BULK_PROBE_ID)
         sampleDue = is_time_sample_due(output%bulkCurrentProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%bulkCurrentProbe%nTime, output%bulkCurrentProbe%timeStep)
      case (LINE_PROBE_ID)
         sampleDue = is_time_sample_due(output%lineProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%lineProbe%nTime, output%lineProbe%timeStep)
      case (MOVIE_PROBE_ID)
         sampleDue = is_time_sample_due(output%movieProbe%domain, timeIndex, discreteTime)
         if (sampleDue) call check_time_buffer(output%movieProbe%nTime, output%movieProbe%timeStep)
      case default
         sampleDue = .false.
      end select
   end function time_sample_due

   subroutine check_time_buffer(nTime, timeStep)
      integer(kind=SINGLE), intent(in) :: nTime
      real(kind=RKIND_TIME), allocatable, intent(in) :: timeStep(:)
      if (.not. allocated(timeStep)) return
      if (nTime >= size(timeStep)) call log_msg(LOG_FATAL, 'OUTPUT', &
                                                    'Probe time buffer full: flush outputs every outputFlushSteps_g steps')
   end subroutine check_time_buffer

   logical function is_time_sample_due(domain, timeIndex, discreteTime) result(sampleDue)
      type(domain_t), intent(in) :: domain
      integer(kind=SINGLE), intent(in) :: timeIndex
      real(kind=RKIND_TIME), intent(in) :: discreteTime
      real(kind=RKIND_TIME) :: boundaryTolerance, timeScale

      sampleDue = .false.
      if (.not. any(domain%domainType == [TIME_DOMAIN, BOTH_DOMAIN])) return
      if (modulo(timeIndex, domain%tstride) /= 0) return

      timeScale = max(abs(discreteTime), abs(domain%tstart), abs(domain%tstop), domain%tstep)
      boundaryTolerance = 4.0_RKIND_TIME*real(epsilon(1.0_RKIND), RKIND_TIME)*timeScale
      sampleDue = discreteTime >= domain%tstart - boundaryTolerance .and. &
                  discreteTime <= domain%tstop + boundaryTolerance
   end function is_time_sample_due

   subroutine flush_outputs(simulationTimeArray, simulationTimeIndex, control, fields, bounds, farFieldFlushRequested, flushSmallProbes)
      implicit none
      type(fields_reference_t), target :: fields
      type(fields_reference_t), pointer :: fieldsPtr
      type(sim_control_t), intent(in) :: control
      type(bounds_t), intent(in) :: bounds
      logical, intent(in) :: farFieldFlushRequested
      logical, intent(in) :: flushSmallProbes !point, wire and bulk probes buffer SMALL_PROBE_BUFFER_SIZE steps, so they may skip a flush
      real(kind=RKIND_TIME), pointer, dimension(:), intent(in) :: simulationTimeArray
      integer, intent(in) :: simulationTimeIndex
      integer :: outIdx

      fieldsPtr => fields

      do outIdx = 1, size(outputs)
         select case (outputs(outIdx)%outputID)
         case (POINT_PROBE_ID)
            if (flushSmallProbes) call flush_solver_output(outputs(outIdx)%pointProbe)
         case (WIRE_CURRENT_PROBE_ID)
            if (flushSmallProbes) call flush_solver_output(outputs(outIdx)%wireCurrentProbe)
         case (WIRE_CHARGE_PROBE_ID)
            if (flushSmallProbes) call flush_solver_output(outputs(outIdx)%wireChargeProbe)
         case (BULK_PROBE_ID)
            if (flushSmallProbes) call flush_solver_output(outputs(outIdx)%bulkCurrentProbe)
         case (LINE_PROBE_ID)
            call flush_solver_output(outputs(outIdx)%lineProbe)
         case (MOVIE_PROBE_ID)
            call flush_solver_output(outputs(outIdx)%movieProbe)
         case (FREQUENCY_SLICE_PROBE_ID)
            call flush_solver_output(outputs(outIdx)%frequencySliceProbe)
         case (FAR_FIELD_PROBE_ID)
            if (farFieldFlushRequested) call flush_solver_output(outputs(outIdx)%farFieldOutput, simulationTimeArray, simulationTimeIndex, control, fieldsPtr, bounds)
         case default
         end select
      end do
   end subroutine flush_outputs

   subroutine save_outputs_dft_state(time)
      real(kind=RKIND_TIME), intent(in) :: time
      integer :: outIdx

      if (.not. associated(outputs)) return
      do outIdx = 1, size(outputs)
         select case (outputs(outIdx)%outputID)
         case (POINT_PROBE_ID)
            call save_point_probe_dft_state(outputs(outIdx)%pointProbe, time)
         case (FREQUENCY_SLICE_PROBE_ID)
            call save_frequency_slice_dft_state(outputs(outIdx)%frequencySliceProbe, time)
         end select
      end do
   end subroutine save_outputs_dft_state

   subroutine load_outputs_dft_state(time)
      real(kind=RKIND_TIME), intent(in) :: time
      integer :: outIdx

      if (.not. associated(outputs)) return
      do outIdx = 1, size(outputs)
         select case (outputs(outIdx)%outputID)
         case (POINT_PROBE_ID)
            call load_point_probe_dft_state(outputs(outIdx)%pointProbe, time)
         case (FREQUENCY_SLICE_PROBE_ID)
            call load_frequency_slice_dft_state(outputs(outIdx)%frequencySliceProbe, time)
         end select
      end do
   end subroutine load_outputs_dft_state

   function request_domain(observation, simulationTimeStep) result(domain)
      type(Obses_t), intent(in) :: observation
      real(kind=RKIND_TIME), intent(in) :: simulationTimeStep
      type(domain_t) :: domain

      domain = domain_t()
      if (observation%TimeDomain .and. observation%FreqDomain) then
         domain%domainType = BOTH_DOMAIN
         domain%fnum = frequency_count(observation)
      else if (observation%TimeDomain) then
         domain%domainType = TIME_DOMAIN
      else if (observation%FreqDomain) then
         domain%domainType = FREQUENCY_DOMAIN
         domain%fnum = frequency_count(observation)
      else
         domain%domainType = UNDEFINED_DOMAIN
      end if
      if (simulationTimeStep > 0.0_RKIND_TIME .and. observation%TimeStep > 0.0_RKIND_TIME) then
         domain%tstride = max(1_SINGLE, int(observation%TimeStep/simulationTimeStep, kind=SINGLE))
      else
         domain%tstride = 1_SINGLE
      end if
   end function request_domain

   ! Conservative estimate of the persistent probe buffers before init_outputs
   ! constructs them.  The post-allocation estimate_outputs_memory remains the
   ! authoritative value for the buffers that actually exist.
   subroutine estimate_outputs_memory_from_requests(sgg, control, bytes)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      type(sim_control_t), intent(in) :: control
      integer(kind=8), intent(out) :: bytes

      type(domain_t) :: domain
      integer(kind=8) :: bytesPerReal, bytesPerTime, bytesPerComplex, bytesPerTag
      integer(kind=8) :: regionVolume, bufferSteps, surfaceCells
      integer(kind=8) :: nx, ny, nz
      integer(kind=4) :: ii, i, what

      bytes = 0_8
      bytesPerReal = int(storage_size(1.0_RKIND)/8, 8)
      bytesPerTime = int(storage_size(1.0_RKIND_TIME)/8, 8)
      bytesPerComplex = int(storage_size((1.0_CKIND, 1.0_CKIND))/8, 8)
      bytesPerTag = int(storage_size(0_IKINDMTAG)/8, 8)

      do ii = 1, sgg%NumberRequest
         domain = request_domain(sgg%Observation(ii), sgg%dt)
         if (domain%domainType == UNDEFINED_DOMAIN) cycle
         do i = 1, sgg%Observation(ii)%nP
            what = sgg%Observation(ii)%P(i)%What
            nx = int(max(1, sgg%Observation(ii)%P(i)%XE - sgg%Observation(ii)%P(i)%XI + 1), 8)
            ny = int(max(1, sgg%Observation(ii)%P(i)%YE - sgg%Observation(ii)%P(i)%YI + 1), 8)
            nz = int(max(1, sgg%Observation(ii)%P(i)%ZE - sgg%Observation(ii)%P(i)%ZI + 1), 8)
            regionVolume = nx * ny * nz
            surfaceCells = nx * ny + nx * nz + ny * nz
            select case (what)
            case (IEX, IEY, IEZ, IHX, IHY, IHZ)
               bufferSteps = int(time_buffer_capacity(domain, SMALL_PROBE_BUFFER_SIZE), 8)
               bytes = bytes + bufferSteps * (bytesPerTime + 2_8 * bytesPerReal)
               if (any(domain%domainType == [FREQUENCY_DOMAIN, BOTH_DOMAIN])) then
                  bytes = bytes + int(max(1_4, int(domain%fnum, 4)), 8) * (bytesPerReal + 4_8 * bytesPerComplex)
               end if
            case (IJX, IJY, IJZ)
               bufferSteps = int(time_buffer_capacity(domain, SMALL_PROBE_BUFFER_SIZE), 8)
               bytes = bytes + bufferSteps * (bytesPerTime + 5_8 * bytesPerReal)
            case (IQX, IQY, IQZ)
               bufferSteps = int(time_buffer_capacity(domain, SMALL_PROBE_BUFFER_SIZE), 8)
               bytes = bytes + bufferSteps * (bytesPerTime + bytesPerReal)
            case (IBLOQUEJX, IBLOQUEJY, IBLOQUEJZ, IBLOQUEMX, IBLOQUEMY, IBLOQUEMZ)
               bufferSteps = int(time_buffer_capacity(domain, SMALL_PROBE_BUFFER_SIZE), 8)
               bytes = bytes + bufferSteps * (bytesPerTime + bytesPerReal)
            case (LINEINTEGRAL)
               bufferSteps = int(time_buffer_capacity(domain), 8)
               bytes = bytes + int(size(sgg%Observation(ii)%P(i)%line), 8) * 8_8
               bytes = bytes + bufferSteps * int(size(sgg%Observation(ii)%P(i)%line), 8) * &
                       (bytesPerTime + bytesPerReal)
            case (ICUR, IMEC, IMHC, ICURX, ICURY, ICURZ, IEXC, IEYC, IEZC, IHXC, IHYC, IHZC)
               bufferSteps = int(time_buffer_capacity(domain), 8)
               if (domain%domainType == TIME_DOMAIN) then
                  bytes = bytes + bufferSteps * (bytesPerTime + 3_8 * regionVolume * bytesPerReal)
                  bytes = bytes + regionVolume * (3_8 * bytesPerTag + 3_8 * bytesPerReal + 4_8 * bytesPerReal)
               else
                  bytes = bytes + int(max(1_4, int(domain%fnum, 4)), 8) * (bytesPerReal + 3_8 * regionVolume * bytesPerComplex)
                  bytes = bytes + regionVolume * (3_8 * bytesPerTag + 3_8 * bytesPerReal + 4_8 * bytesPerReal)
               end if
            case (farfield)
               ! The far-field accumulators occupy the six box faces; before
               ! init_outputs they do not exist yet, so use a face bound.
               bytes = bytes + surfaceCells * 64_8 * bytesPerComplex
            case (MAPVTK)
               bytes = bytes + regionVolume * (4_8 * bytesPerReal + 2_8 * 4_8)
            case default
               continue
            end select
         end do
      end do
#ifdef CompileWithMTLN
      block
         type(mtln_solver_t), pointer :: mtln_solver
         integer :: bundle, probe
         mtln_solver => GetSolverPtr()
         if (allocated(mtln_solver%bundles)) then
            do bundle = 1, size(mtln_solver%bundles)
               if (.not. allocated(mtln_solver%bundles(bundle)%probes)) cycle
               do probe = 1, size(mtln_solver%bundles(bundle)%probes)
                  bytes = bytes + int(SMALL_PROBE_BUFFER_SIZE, 8) * 5_8 * bytesPerReal
               end do
            end do
         end if
      end block
#endif
   end subroutine estimate_outputs_memory_from_requests

   ! Estimate of semba-fdtd's own HDF5 staging buffers plus a conservative
   ! allowance for the HDF5 chunk cache.  HDF5 internal allocations are not
   ! directly observable; the chunk target used by the writer is 1 MiB.
   subroutine estimate_hdf5_workspace_bytes(sgg, control, bytes)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      type(sim_control_t), intent(in) :: control
      integer(kind=8), intent(out) :: bytes

      type(domain_t) :: domain
      integer(kind=8) :: regionVolume, datasetCache, fileOverhead
      integer(kind=4) :: ii, i, what, datasetCount

      bytes = 0_8
      datasetCache = 1048576_8
      fileOverhead = 16_8 * 1048576_8
      datasetCount = 0

      do ii = 1, sgg%NumberRequest
         domain = request_domain(sgg%Observation(ii), sgg%dt)
         if (domain%domainType == UNDEFINED_DOMAIN) cycle
         do i = 1, sgg%Observation(ii)%nP
            what = sgg%Observation(ii)%P(i)%What
            select case (what)
            case (ICUR, IMEC, IMHC, ICURX, ICURY, ICURZ, IEXC, IEYC, IEZC, IHXC, IHYC, IHZC)
               if (domain%domainType == TIME_DOMAIN) then
                  regionVolume = int(max(1, sgg%Observation(ii)%P(i)%XE - sgg%Observation(ii)%P(i)%XI + 1), 8) * &
                                 int(max(1, sgg%Observation(ii)%P(i)%YE - sgg%Observation(ii)%P(i)%YI + 1), 8) * &
                                 int(max(1, sgg%Observation(ii)%P(i)%ZE - sgg%Observation(ii)%P(i)%ZI + 1), 8)
                  bytes = bytes + 2_8 * regionVolume * 8_8
                  datasetCount = datasetCount + 6
               else
                  regionVolume = int(max(1, sgg%Observation(ii)%P(i)%XE - sgg%Observation(ii)%P(i)%XI + 1), 8) * &
                                 int(max(1, sgg%Observation(ii)%P(i)%YE - sgg%Observation(ii)%P(i)%YI + 1), 8) * &
                                 int(max(1, sgg%Observation(ii)%P(i)%ZE - sgg%Observation(ii)%P(i)%ZI + 1), 8)
                  bytes = bytes + regionVolume * 8_8 * 4_8
                  datasetCount = datasetCount + 6
               end if
            case (MAPVTK)
               datasetCount = datasetCount + 4
            end select
         end do
      end do

      bytes = bytes + int(datasetCount, 8) * datasetCache
      if (datasetCount > 0) bytes = bytes + fileOverhead
   end subroutine estimate_hdf5_workspace_bytes

   ! Solver-side probe buffers per outputID; HDF5/transport/metadata buffers are not counted.
   subroutine estimate_outputs_memory(bytes, counts)
      integer(kind=8), intent(out) :: bytes(0:MTLN_PROBE_ID)
      integer(kind=4), intent(out) :: counts(0:MTLN_PROBE_ID)
      integer :: i, id

      bytes = 0_8
      counts = 0_4
      if (.not. associated(outputs)) return
      do i = 1, size(outputs)
         id = outputs(i)%outputID
         if (id < 0 .or. id > MTLN_PROBE_ID) cycle
         counts(id) = counts(id) + 1_4
         select case (id)
         case (POINT_PROBE_ID)
            associate (p => outputs(i)%pointProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%frequencySlice) + &
                           array_bytes(p%auxExp_E) + array_bytes(p%auxExp_H) + array_bytes(p%valueForTime) + &
                           array_bytes(p%incidentForTime) + array_bytes(p%valueForFreq) + &
                           array_bytes(p%incidentForFreq) + array_bytes(p%normalizationForFreq)
            end associate
         case (WIRE_CURRENT_PROBE_ID)
            associate (p => outputs(i)%wireCurrentProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%currentValues)
            end associate
         case (WIRE_CHARGE_PROBE_ID)
            associate (p => outputs(i)%wireChargeProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%chargeValue)
            end associate
         case (BULK_PROBE_ID)
            associate (p => outputs(i)%bulkCurrentProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%valueForTime)
            end associate
         case (LINE_PROBE_ID)
            associate (p => outputs(i)%lineProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%valueForTime) + array_bytes(p%segments)
            end associate
         case (MOVIE_PROBE_ID)
            associate (p => outputs(i)%movieProbe)
               bytes(id) = bytes(id) + array_bytes(p%timeStep) + array_bytes(p%coords) + array_bytes(p%xValueForTime) + &
                           array_bytes(p%yValueForTime) + array_bytes(p%zValueForTime)
            end associate
         case (FREQUENCY_SLICE_PROBE_ID)
            associate (p => outputs(i)%frequencySliceProbe)
               bytes(id) = bytes(id) + array_bytes(p%frequencySlice) + array_bytes(p%auxExp_E) + &
                           array_bytes(p%auxExp_H) + array_bytes(p%coords) + array_bytes(p%tagNumber) + &
                           array_bytes(p%mediaType) + array_bytes(p%xValueForFreq) + array_bytes(p%yValueForFreq) + &
                           array_bytes(p%zValueForFreq) + array_bytes(p%globalCoords)
            end associate
         case (FAR_FIELD_PROBE_ID)
            ! All far-field probes share the single FF accumulator in farfield_m.
            bytes(id) = farfield_buffer_bytes()
         case (MAPVTK_ID)
            associate (p => outputs(i)%mapvtkOutput)
               bytes(id) = bytes(id) + array_bytes(p%coords) + array_bytes(p%currentType) + &
                           array_bytes(p%materialTag) + array_bytes(p%mediaType)
            end associate
         end select
      end do
#ifdef CompileWithMTLN
      block
         type(mtln_solver_t), pointer :: mtln_solver
         integer :: j
         mtln_solver => GetSolverPtr()
         if (.not. allocated(mtln_solver%bundles)) return
         do i = 1, size(mtln_solver%bundles)
            if (.not. allocated(mtln_solver%bundles(i)%probes)) cycle
            do j = 1, size(mtln_solver%bundles(i)%probes)
               associate (p => mtln_solver%bundles(i)%probes(j))
                  if (p%output_writer_rank < 0) cycle
                  counts(MTLN_PROBE_ID) = counts(MTLN_PROBE_ID) + 1_4
                  bytes(MTLN_PROBE_ID) = bytes(MTLN_PROBE_ID) + array_bytes(p%t) + array_bytes(p%val)
               end associate
            end do
         end do
      end block
#endif
   end subroutine estimate_outputs_memory

   ! An unallocated allocatable actual argument arrives as an absent optional dummy.
   pure integer(kind=8) function array_bytes(values)
      class(*), intent(in), optional :: values(..)
      array_bytes = 0_8
      if (present(values)) array_bytes = size(values, kind=8)*storage_size(values, kind=8)/8_8
   end function array_bytes

   ! Flush period of the small and the regular probe groups, 0 when the run has no probe of that group.
   pure subroutine flush_cadence_from_counts(counts, smallSteps, regularSteps)
      integer(kind=4), intent(in) :: counts(0:MTLN_PROBE_ID)
      integer, intent(out) :: smallSteps, regularSteps

      smallSteps = 0
      regularSteps = 0
      if (any(counts([POINT_PROBE_ID, WIRE_CURRENT_PROBE_ID, WIRE_CHARGE_PROBE_ID, BULK_PROBE_ID]) > 0)) smallSteps = SMALL_PROBE_BUFFER_SIZE
      if (any(counts([LINE_PROBE_ID, MOVIE_PROBE_ID, FREQUENCY_SLICE_PROBE_ID]) > 0)) regularSteps = outputFlushSteps_g
   end subroutine flush_cadence_from_counts

   subroutine report_outputs_memory(layoutnumber, reducedCounts)
      integer(kind=4), intent(in) :: layoutnumber
      integer(kind=4), intent(out), optional :: reducedCounts(0:MTLN_PROBE_ID)
      integer(kind=8) :: bytes(0:MTLN_PROBE_ID)
      integer(kind=4) :: counts(0:MTLN_PROBE_ID)
      character(len=BUFSIZE) :: dubuf
      integer :: id
#ifdef CompileWithMPI
      integer(kind=8) :: localBytes(0:MTLN_PROBE_ID)
      integer(kind=4) :: localCounts(0:MTLN_PROBE_ID), ierr
#endif

      call estimate_outputs_memory(bytes, counts)
#ifdef CompileWithMPI
      ! shortcut: a probe split across ranks is counted once per rank, fine for sizing memory.
      localBytes = bytes
      localCounts = counts
      call MPI_AllReduce(localBytes, bytes, size(bytes), MPI_INTEGER8, MPI_SUM, SUBCOMM_MPI, ierr)
      call MPI_AllReduce(localCounts, counts, size(counts), MPI_INTEGER, MPI_SUM, SUBCOMM_MPI, ierr)
#endif
      call print11(layoutnumber, 'Probe buffer memory (estimate, all ranks):')
      do id = 0, MTLN_PROBE_ID
         if (counts(id) == 0) cycle
         write (dubuf, '(a16,i8,a,f14.2,a)') OUTPUT_KIND_NAMES(id), counts(id), ' probes', bytes(id)/1048576.0d0, ' MB'
         call print11(layoutnumber, dubuf)
      end do
      write (dubuf, '(a16,i8,a,f14.2,a)') 'total           ', sum(counts), ' probes', sum(bytes)/1048576.0d0, ' MB'
      call print11(layoutnumber, dubuf)
      ! Movie counts are movies x regions: one buffer per MPI rank holding part of the movie.
      if (counts(MOVIE_PROBE_ID) > 0) call print11(layoutnumber, '  movie count = movies x regions (one per MPI rank)')
      if (present(reducedCounts)) reducedCounts = counts
   end subroutine report_outputs_memory

   subroutine remove_unused_outputs(output_list)
      implicit none
      type(solver_output_t), pointer, intent(inout) :: output_list(:)

      type(solver_output_t), pointer :: compact(:)
      type(output_partition_t), allocatable :: compact_partitions(:)
      integer :: i, n, k

      n = count(output_list%outputID /= UNDEFINED_PROBE)

      allocate (compact(n))
      allocate (compact_partitions(n))

      ! Move (never copy) the probes: a deep copy duplicates every probe buffer, which scale with the mesh
      k = 0
      do i = 1, size(output_list)
         if (output_list(i)%outputID /= UNDEFINED_PROBE) then
            k = k + 1
            compact(k)%outputID = output_list(i)%outputID
#ifdef CompileWithMPI
            compact(k)%MPISubcomm = output_list(i)%MPISubcomm
            compact(k)%MPIRoot = output_list(i)%MPIRoot
#endif
            call move_alloc(output_list(i)%pointProbe, compact(k)%pointProbe)
            call move_alloc(output_list(i)%wireCurrentProbe, compact(k)%wireCurrentProbe)
            call move_alloc(output_list(i)%wireChargeProbe, compact(k)%wireChargeProbe)
            call move_alloc(output_list(i)%bulkCurrentProbe, compact(k)%bulkCurrentProbe)
            call move_alloc(output_list(i)%lineProbe, compact(k)%lineProbe)
            call move_alloc(output_list(i)%movieProbe, compact(k)%movieProbe)
            call move_alloc(output_list(i)%frequencySliceProbe, compact(k)%frequencySliceProbe)
            call move_alloc(output_list(i)%farFieldOutput, compact(k)%farFieldOutput)
            call move_alloc(output_list(i)%mapvtkOutput, compact(k)%mapvtkOutput)
            compact_partitions(k) = outputPartitions(i)
         end if
      end do

      if (associated(output_list)) deallocate (output_list)
      output_list => compact
      call move_alloc(compact_partitions, outputPartitions)

   end subroutine remove_unused_outputs

   subroutine close_outputs()
      integer :: i
      do i = 1, size(outputs)
         select case (outputs(i)%outputID)
         case (POINT_PROBE_ID)
            call close_solver_output(outputs(i)%pointProbe)
         case (WIRE_CURRENT_PROBE_ID)
            call close_solver_output(outputs(i)%wireCurrentProbe)
         case (WIRE_CHARGE_PROBE_ID)
            call close_solver_output(outputs(i)%wireChargeProbe)
         case (BULK_PROBE_ID)
            call close_solver_output(outputs(i)%bulkCurrentProbe)
         case (LINE_PROBE_ID)
            call close_solver_output(outputs(i)%lineProbe)
         case (MOVIE_PROBE_ID)
            call close_solver_output(outputs(i)%movieProbe)
         case (FREQUENCY_SLICE_PROBE_ID)
            call close_solver_output(outputs(i)%frequencySliceProbe)
         end select
      end do
   end subroutine

   subroutine delete_outputs(writer_rank)
      integer, intent(in) :: writer_rank
      integer :: i, ios

      if (writer_rank /= 0) return
      if (associated(outputs)) then
         do i = 1, size(outputs)
            select case (outputs(i)%outputID)
            case (MAPVTK_ID)
               call remove_folder(outputs(i)%mapvtkOutput%path, ios)
               call delete_file(outputs(i)%mapvtkOutput%masterPath, ios)
            case (POINT_PROBE_ID)
               call delete_artifacts(outputs(i)%pointProbe%artifacts)
            case (WIRE_CURRENT_PROBE_ID)
               call delete_artifacts(outputs(i)%wireCurrentProbe%artifacts)
            case (WIRE_CHARGE_PROBE_ID)
               call delete_artifacts(outputs(i)%wireChargeProbe%artifacts)
            case (BULK_PROBE_ID)
               call delete_artifacts(outputs(i)%bulkCurrentProbe%artifacts)
            case (LINE_PROBE_ID)
               call delete_artifacts(outputs(i)%lineProbe%artifacts)
            case (FAR_FIELD_PROBE_ID)
               if (allocated(outputs(i)%farFieldOutput%artifacts)) then
                  call delete_artifacts(outputs(i)%farFieldOutput%artifacts)
               end if
            case (MOVIE_PROBE_ID)
               call remove_folder(outputs(i)%movieProbe%path, ios)
            case (FREQUENCY_SLICE_PROBE_ID)
               call remove_folder(outputs(i)%frequencySliceProbe%path, ios)
            end select
         end do
      end if
#ifdef CompileWithMTLN
      call delete_mtln_probe_outputs()
#endif
   end subroutine delete_outputs

   subroutine delete_artifacts(artifacts)
      type(output_artifact_t), intent(in) :: artifacts(:)
      integer :: i, ios

      do i = 1, size(artifacts)
         if (artifacts(i)%kindTag == OUTPUT_ARTIFACT_UNDEFINED .or. &
             len_trim(artifacts(i)%relative_path) == 0) cycle
         call delete_file(artifacts(i)%relative_path, ios)
      end do
   end subroutine delete_artifacts

#ifdef CompileWithMTLN
   subroutine delete_mtln_probe_outputs()
      type(mtln_solver_t), pointer :: mtln_solver
      integer :: i, ios, j, separator

      mtln_solver => GetSolverPtr()
      if (.not. allocated(mtln_solver%bundles)) return
      do i = 1, size(mtln_solver%bundles)
         if (.not. allocated(mtln_solver%bundles(i)%probes)) cycle
         do j = 1, size(mtln_solver%bundles(i)%probes)
            call delete_file(mtln_solver%bundles(i)%probes(j)%output_path, ios)
            separator = scan(trim(mtln_solver%bundles(i)%probes(j)%output_path), '/\', BACK=.true.)
            if (separator > 1) then
               call remove_folder(mtln_solver%bundles(i)%probes(j)%output_path(:separator - 1), ios)
            end if
         end do
      end do
   end subroutine delete_mtln_probe_outputs
#endif

   function get_required_output_count(sgg) result(countValue)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      integer(kind=SINGLE) ::i, countValue
      countValue = 0
      do i = 1, sgg%NumberRequest
         countValue = countValue + sgg%Observation(i)%nP
      end do
      return
   end function

   function frequency_count(observation) result(countValue)
      type(Obses_t), intent(in) :: observation
      integer(kind=SINGLE) :: countValue

      if (observation%FreqStep <= 0.0_RKIND) then
         countValue = 1_SINGLE
      else
         ! FreqStep is derived from the requested count, so the quotient is an
         ! integer up to roundoff. The tolerance keeps the count independent of
         ! the real precision (single vs double).
         countValue = int(floor((observation%FinalFreq - observation%InitialFreq)/observation%FreqStep &
                     + 1.0e-4_RKIND), kind=SINGLE) + 1_SINGLE
      end if
   end function frequency_count

   function frequency_stop(observation, countValue) result(stopRequested)
      type(Obses_t), intent(in) :: observation
      integer(kind=SINGLE), intent(in) :: countValue
      real(kind=RKIND) :: stopRequested

      if (countValue == 1_SINGLE) then
         stopRequested = observation%InitialFreq
      else
         stopRequested = observation%InitialFreq + real(countValue - 1_SINGLE, RKIND)*observation%FreqStep
      end if
   end function frequency_stop

end module output_m
