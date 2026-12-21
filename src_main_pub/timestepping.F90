!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!  SEMBA_FDTD sOLVER module
!  Creation date Date :  April, 8, 2010
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!__________________________________________________________________________________________________
!******************************** CHECK FOR PGI (CRAY) *****************************************
!---> AdvanceMultiportE
!---> AdvanceAnisMultiportE
!---> AdvanceMultiportH
!---> AdvanceAnisMultiportH
!---> dfUpdateE
!---> dfUpdateH
!---> MinusCloneMagneticPMC
!________________________________________________________________________________________

module Solver_m
   use logUtils_m
   use FDETYPES_m
   use Report_m
   use progress_m
   use memoryBudget_m, only: estimate_solver_memory, check_memory_budget, memory_estimate_t
   use parallelInfo_m, only: parallel_info_t, collect_parallel_info, report_parallel_info
   use ilumina_m
   use output_m
   use outputTypes_m
   use BORDERS_other_m
   use BORDERS_CPML_m
   use BORDERS_MUR_m
   use resuming_m
   use nodalsources_m
   use Lumped_m
   use PMLbodies_m
   use interpret_switches_m, only: input_t
#ifdef CompileWithMPI
   use MPIcomm_m
#ifdef CompileWithOpenMP
   use omp_lib, only: omp_set_num_threads
#endif
#endif
#ifdef CompileWithStochastic
   use MPI_stochastic
#endif
#ifdef CompileWithNIBC
   use Multiports
#endif

#ifdef CompileWithStochastic
   use sgbc_stoch
#else
   use SGBC_nostoch_m
#endif  
   use EDispersives_m
   use Mdispersives_m
   use Anisotropic_m
   use HollandWires_m     

#ifdef CompileWithMTLN  
   use Wire_bundles_mtln_m             
#endif       

#ifdef CompileWithBerengerWires
   use WiresBerenger
#ifdef CompileWithMPI
   use WiresBerenger_MPI
#endif
#endif

#ifdef CompileWithSlantedWires
   use WiresSlanted
   use estructura_slanted_m
#endif

   use EpsMuTimeScale_m
   use CALC_CONSTANTS_m
   use conformal_timestepping_m
#ifdef CompileWithPrescale
   use P_rescale
#endif              
#ifdef CompileWithMTLN
   use mtln_types_m, only: mtln_t
   use Wire_bundles_mtln_m
   use mtln_preprocess_m, only: estimate_mtln_memory
#endif
!!
#ifdef CompileWithProfiling
   use nvtx
#endif
   implicit none

   type, public :: solver_t
      type(sim_control_t) :: control
      type(logic_control_t) :: thereAre
      type(perform_t) :: perform, d_perform

      real(kind=rkind), pointer, dimension(:,:,:), contiguous :: Ex,Ey,Ez,Hx,Hy,Hz
      real(kind=rkind), pointer, dimension(:) :: Idxe, Idye, Idze, Idxh, Idyh, Idzh, dxe, dye, dze, dxh, dyh, dzh
      type(constants_t) :: g
      real(kind=RKIND_TIME) :: lastexecutedtime
      real(kind=RKIND) :: maxSourceValue

      integer(kind=4) :: initialtimestep, lastexecutedtimestep, ini_save, n_info, n

      type(bounds_t) :: bounds
      type(EpsMuTimeScale_input_parameters_t) :: EpsMuTimeScale_input_parameters

      logical :: parar, everflushed = .false., still_planewave_time
      logical :: anyObservation = .false. ! true if any rank has observations
#ifdef CompileWithMTLN
      logical :: mtlnObservationInitialized = .false.
#endif

      ! semba variables
      type(SGGFDTDINFO_t) :: sgg
      type(media_matrices_t) :: media
      type(taglist_t) :: tag_numbers
      type(limit_t), dimension(1:6) :: SINPML_fullsize,fullsize
      logical :: finishedwithsuccess = .false.
      real(kind=rkind) :: eps0,mu0
      type(tagtype_t) :: tagtype
      type(conformal_fields_t) :: conformal_fields

#ifdef CompileWithMTLN
      type(mtln_t) :: mtln_parsed
#endif

   contains
      procedure :: init => solver_init
      procedure :: run => solver_run
      procedure :: finalize => solver_end
      procedure :: init_control => solver_init_control
      procedure, private :: init_fields
      procedure, private :: init_distances
      procedure :: launch_simulation
      procedure :: set_field_value
      procedure :: get_field_value
      procedure :: step
      procedure :: advanceE, advanceEx, advanceEy, advanceEz
      procedure :: advanceH, advanceHx, advanceHy, advanceHz
      procedure :: advancePlaneWaveE => solver_advancePlaneWaveE
      procedure :: advancePlaneWaveH => solver_advancePlaneWaveH
      procedure :: advanceWiresE => solver_advanceWiresE
      procedure :: advanceWiresH => solver_advanceWiresH
      procedure :: advancePMLE => solver_advancePMLE
      procedure :: advanceAnisotropicE => solver_advanceAnisotropicE
      procedure :: advanceAnisotropicH => solver_advanceAnisotropicH
      procedure :: advanceLumpedE => solver_advanceLumpedE
      procedure :: advanceNodalE => solver_advanceNodalE
      procedure :: advanceNodalH => solver_advanceNodalH
      procedure :: advancePMLbodyH => solver_advancePMLbodyH
      procedure :: advanceMagneticCPML => solver_advanceMagneticCPML
      procedure :: advanceConformalE => solver_advanceConformalE
      procedure :: advanceConformalH => solver_advanceConformalH
      procedure :: advanceEDispersiveE => solver_advanceEDispersiveE
      procedure :: advanceMDispersiveH => solver_advanceMDispersiveH
      procedure :: MinusCloneMagneticPMC => solver_MinusCloneMagneticPMC
      procedure :: advanceSGBCE => solver_advanceSGBCE
      procedure :: advanceSGBCH => solver_advanceSGBCH
      procedure :: CloneMagneticPeriodic => solver_CloneMagneticPeriodic
      procedure :: advanceMagneticMUR => solver_advanceMagneticMUR
      procedure :: destroy_and_deallocate
#ifdef CompileWithMTLN
      procedure :: launch_mtln_simulation
#endif
#ifdef CompileWithMPI
      procedure, private :: init_MPIConformalProbes
#endif
      end type
      
   interface solver_t
      module procedure solver_ctor
   end interface


   contains

   function solver_ctor(sgg,media,tag_numbers,SINPML_Fullsize,fullsize,finishedwithsuccess,Eps0,Mu0,tagtype, &
                        input, maxSourceValue, time_desdelanzamiento) result(res)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      ! media and tag_numbers are moved into the solver (left unallocated): copying them doubles the per-cell RAM
      type(taglist_t), intent(inout) :: tag_numbers
      type(media_matrices_t), intent(inout) :: media
      type(limit_t), dimension(1:6), intent(in) :: SINPML_fullsize,fullsize
      logical, intent(in) :: finishedwithsuccess
      real(kind=RKIND), intent(in) :: eps0,mu0
      type(tagtype_t), intent(in) :: tagtype
      type(input_t), intent(in) :: input
      real(kind=RKIND), intent(in) :: maxSourceValue
      real(kind=8), intent(in) :: time_desdelanzamiento
      type(solver_t) :: res

      call res%init_control(input,maxSourceValue, time_desdelanzamiento)
      res%sgg = sgg
      call move_alloc(media%sggMiNo, res%media%sggMiNo)
      call move_alloc(media%sggMiEx, res%media%sggMiEx)
      call move_alloc(media%sggMiEy, res%media%sggMiEy)
      call move_alloc(media%sggMiEz, res%media%sggMiEz)
      call move_alloc(media%sggMiHx, res%media%sggMiHx)
      call move_alloc(media%sggMiHy, res%media%sggMiHy)
      call move_alloc(media%sggMiHz, res%media%sggMiHz)
      call move_alloc(media%sggMtag, res%media%sggMtag)
      call move_alloc(tag_numbers%edge%x, res%tag_numbers%edge%x)
      call move_alloc(tag_numbers%edge%y, res%tag_numbers%edge%y)
      call move_alloc(tag_numbers%edge%z, res%tag_numbers%edge%z)
      call move_alloc(tag_numbers%face%x, res%tag_numbers%face%x)
      call move_alloc(tag_numbers%face%y, res%tag_numbers%face%y)
      call move_alloc(tag_numbers%face%z, res%tag_numbers%face%z)
      res%sinPML_fullsize = SINPML_fullsize
      res%fullsize = fullsize
      res%eps0 = eps0
      res%mu0 = mu0
      res%tagtype = tagtype

   end function

   subroutine solver_init_control(this, input, maxSourceValue, time_desdelanzamiento)
      class(solver_t) :: this
      type(input_t), intent(in) :: input
      real(kind=RKIND), intent(in) :: maxSourceValue
      real(kind=8), intent(in) :: time_desdelanzamiento


      this%control%maxSourceValue = maxSourceValue
      this%control%time_desdelanzamiento = time_desdelanzamiento

      this%control%simu_devia = input%simu_devia
      this%control%resume = input%resume
      this%control%saveall = input%saveall
      this%control%makeholes = input%makeholes
      this%control%connectendings = input%connectendings
      this%control%isolategroupgroups = input%isolategroupgroups
      this%control%createmap  = input%createmap
      this%control%groundwires = input%groundwires
      this%control%noSlantedcrecepelo = input%noSlantedcrecepelo
      this%control%SGBC  = input%SGBC
      this%control%SGBCDispersive = input%SGBCDispersive
      this%control%mibc = input%mibc
      this%control%ADE = input%ADE
      this%control%conformalskin  = input%conformalskin
      this%control%NOcompomur = input%NOcompomur
      this%control%strictOLD = input%strictOLD
      this%control%TAPARRABOS  = input%TAPARRABOS
      this%control%noconformalmapvtk = input%noconformalmapvtk
      this%control%experimentalVideal = input%experimentalVideal
      this%control%forceresampled = input%forceresampled
      this%control%mur_second = input%mur_second
      this%control%MurAfterPML = input%MurAfterPML
      this%control%stableradholland = input%stableradholland
      this%control%singlefilewrite = input%singlefilewrite
      this%control%NF2FFDecim = input%NF2FFDecim
      this%control%sgbccrank = input%sgbccrank
      this%control%fieldtotl = input%fieldtotl
      this%control%permitscaling = input%permitscaling
      this%control%mtlnberenger = input%mtlnberenger
      this%control%niapapostprocess = input%niapapostprocess
      this%control%stochastic = input%stochastic
      this%control%verbose = input%verbose
      this%control%dontwritevtk = input%dontwritevtk
      this%control%resume_fromold = input%resume_fromold
      this%control%vtkindex =  input%vtkindex
      this%control%createh5bin =  input%createh5bin
      this%control%wirecrank =  input%wirecrank
      this%control%fatalerror =  input%fatalerror

      this%control%cfl = input%cfl
      this%control%attfactorc = input%attfactorc
      this%control%attfactorw = input%attfactorw
      this%control%alphamaxpar = input%alphamaxpar
      this%control%alphaOrden = input%alphaOrden
      this%control%kappamaxpar = input%kappamaxpar
      this%control%mindistwires = input%mindistwires
      this%control%sgbcFreq = input%sgbcFreq
      this%control%sgbcresol = input%sgbcresol
      this%control%factorradius = input%factorradius
      this%control%factordelta = input%factordelta
      this%control%nInputRoot = trim(adjustl(input%nInputRoot))
      this%control%inductance_model = trim(adjustl(input%inductance_model))
      this%control%wiresflavor = trim(adjustl(input%wiresflavor))
      this%control%nresumeable2 = trim(adjustl(input%nresumeable2))
      this%control%opcionestotales = input%opcionestotales
      this%control%finaltimestep = input%finaltimestep
      this%control%flushsecondsFields = input%flushsecondsFields
      this%control%flushsecondsData = input%flushsecondsData
      this%control%layoutnumber = input%layoutnumber
      this%control%mpidir = input%mpidir
      this%control%inductance_order = input%inductance_order
      this%control%wirethickness = input%wirethickness
      this%control%maxCPUtime = input%maxCPUtime
      this%control%SGBCDepth = input%SGBCDepth
      this%control%precisionValue = input%precisionValue
      this%control%num_procs = input%num_procs
      this%control%extraMedium = input%extraMedium
      this%control%facesNF2FF = input%facesNF2FF
      this%EpsMuTimeScale_input_parameters = input%EpsMuTimeScale_input_parameters

      call this%thereAre%reset()

   end subroutine

#ifdef CompileWithMPI
   subroutine configure_default_openmp_threads(num_procs)
      integer(kind=4), intent(in) :: num_procs
#ifdef CompileWithOpenMP
      character(len=128) :: omp_num_threads
#endif

      if (num_procs <= 1) return
#ifdef CompileWithOpenMP
      omp_num_threads = ""
      call get_environment_variable("OMP_NUM_THREADS", omp_num_threads)
      if (len_trim(omp_num_threads) == 0) call omp_set_num_threads(1)
#endif
   end subroutine configure_default_openmp_threads
#endif

#ifdef CompileWithMTLN
   subroutine launch_mtln_simulation(this, mtln_parsed, nInputRoot, layoutnumber)
      class(solver_t) :: this
      type(mtln_t) :: mtln_parsed
      character(len=*), intent(in) :: nInputRoot
      integer(kind=4), intent(in) :: layoutnumber
      integer(kind=8) :: wireBytes
      type(parallel_info_t) :: parallelInfo

      call collect_parallel_info(parallelInfo)
      call report_parallel_info(parallelInfo, layoutnumber)
      call estimate_mtln_memory(mtln_parsed, bytes=wireBytes)
      call check_memory_budget(wireBytes, 'before MTLN simulation')
      call initializeMTLNProblem(mtln_parsed, nInputRoot)
      call runMTLNProblem()
      call reportSimulationEnd(layoutnumber)
   end subroutine
#endif

   subroutine init_fields(this)
      class(solver_t) :: this
      allocate ( &
      this%Ex(this%sgg%Alloc(IEX)%XI : this%sgg%Alloc(IEX)%XE,this%sgg%Alloc(IEX)%YI : this%sgg%Alloc(IEX)%YE,this%sgg%Alloc(IEX)%ZI : this%sgg%Alloc(IEX)%ZE),&
      this%Ey(this%sgg%Alloc(IEY)%XI : this%sgg%Alloc(IEY)%XE,this%sgg%Alloc(IEY)%YI : this%sgg%Alloc(IEY)%YE,this%sgg%Alloc(IEY)%ZI : this%sgg%Alloc(IEY)%ZE),&
      this%Ez(this%sgg%Alloc(IEZ)%XI : this%sgg%Alloc(IEZ)%XE,this%sgg%Alloc(IEZ)%YI : this%sgg%Alloc(IEZ)%YE,this%sgg%Alloc(IEZ)%ZI : this%sgg%Alloc(IEZ)%ZE),&
      this%Hx(this%sgg%Alloc(IHX)%XI : this%sgg%Alloc(IHX)%XE,this%sgg%Alloc(IHX)%YI : this%sgg%Alloc(IHX)%YE,this%sgg%Alloc(IHX)%ZI : this%sgg%Alloc(IHX)%ZE),&
      this%Hy(this%sgg%Alloc(IHY)%XI : this%sgg%Alloc(IHY)%XE,this%sgg%Alloc(IHY)%YI : this%sgg%Alloc(IHY)%YE,this%sgg%Alloc(IHY)%ZI : this%sgg%Alloc(IHY)%ZE),&
      this%Hz(this%sgg%Alloc(IHZ)%XI : this%sgg%Alloc(IHZ)%XE,this%sgg%Alloc(IHZ)%YI : this%sgg%Alloc(IHZ)%YE,this%sgg%Alloc(IHZ)%ZI : this%sgg%Alloc(IHZ)%ZE))
      this%Ex = 0.0_RKIND; this%Ey = 0.0_RKIND; this%Ez = 0.0_RKIND; this%Hx = 0.0_RKIND; this%Hy = 0.0_RKIND; this%Hz = 0.0_RKIND
   end subroutine

   subroutine init_distances(this)
      class(solver_t) :: this
      integer :: i
      allocate ( & 
      this%dxe (this%sgg%ALLOC(IHX)%XI : this%sgg%ALLOC(IHX)%XE), &
      this%dye (this%sgg%ALLOC(IHY)%YI : this%sgg%ALLOC(IHY)%YE), &
      this%dze (this%sgg%ALLOC(IHZ)%ZI : this%sgg%ALLOC(IHZ)%ZE), &
      this%Idxe(this%sgg%ALLOC(IHX)%XI : this%sgg%ALLOC(IHX)%XE), &
      this%Idye(this%sgg%ALLOC(IHY)%YI : this%sgg%ALLOC(IHY)%YE), &
      this%Idze(this%sgg%ALLOC(IHZ)%ZI : this%sgg%ALLOC(IHZ)%ZE), &
      this%dxh (this%sgg%ALLOC(IEX)%XI : this%sgg%ALLOC(IEX)%XE), &
      this%dyh (this%sgg%ALLOC(IEY)%YI : this%sgg%ALLOC(IEY)%YE), &
      this%dzh (this%sgg%ALLOC(IEZ)%ZI : this%sgg%ALLOC(IEZ)%ZE), &
      this%Idxh(this%sgg%ALLOC(IEX)%XI : this%sgg%ALLOC(IEX)%XE), &
      this%Idyh(this%sgg%ALLOC(IEY)%YI : this%sgg%ALLOC(IEY)%YE), &
      this%Idzh(this%sgg%ALLOC(IEZ)%ZI : this%sgg%ALLOC(IEZ)%ZE))
      this%dxe=-1.0e10_RKIND
      this%dye=-1.0e10_RKIND
      this%dze=-1.0e10_RKIND
      this%dxh=-1.0e10_RKIND
      this%dyh=-1.0e10_RKIND
      this%dzh=-1.0e10_RKIND
      
      do i=this%sgg%ALLOC(IHX)%XI,this%sgg%ALLOC(IHX)%XE
         this%dxe(i)=this%sgg%DX(i)
      end do
      do i=this%sgg%ALLOC(IHY)%YI,this%sgg%ALLOC(IHY)%YE
         this%dye(i)=this%sgg%DY(i)
      end do
      do i=this%sgg%ALLOC(IHZ)%ZI,this%sgg%ALLOC(IHZ)%ZE
         this%dze(i)=this%sgg%DZ(i)
      end do
      do i=this%sgg%ALLOC(IEX)%XI,this%sgg%ALLOC(IEX)%XE
         this%dxh(i)=(this%sgg%DX(i)+this%sgg%DX(i-1))/2.0_RKIND
      end do
      do i=this%sgg%ALLOC(IEY)%YI,this%sgg%ALLOC(IEY)%YE
         this%dyh(i)=(this%sgg%DY(i)+this%sgg%DY(i-1))/2.0_RKIND
      end do
      do i=this%sgg%ALLOC(IEZ)%ZI,this%sgg%ALLOC(IEZ)%ZE
         this%dzh(i)=(this%sgg%DZ(i)+this%sgg%DZ(i-1))/2.0_RKIND
      end do

      this%Idxe=1.0_RKIND/this%dxe
      this%Idye=1.0_RKIND/this%dye
      this%Idze=1.0_RKIND/this%dze
      this%Idxh=1.0_RKIND/this%dxh
      this%Idyh=1.0_RKIND/this%dyh
      this%Idzh=1.0_RKIND/this%dzh
   end subroutine

   subroutine set_field_value(this, field_idx, i_range,j_range,k_range, field_value)
      class(solver_t) :: this
      integer(kind=4), intent(in) :: field_idx
      integer(kind=4), dimension(2), intent(in) :: i_range, j_range, k_range
      real(kind=rkind), intent(in) :: field_value
      
      real(kind=rkind), pointer, dimension(:,:,:) :: field
      integer(kind=4) :: i, j, k
      select case(field_idx)
      case(IEX)
         field => this%Ex
      case(IEY)
         field => this%Ey
      case(IEZ)
         field => this%Ez
      case(IHX)
         field => this%Hx
      case(IHY)
         field => this%Hy
      case(IHZ)
         field => this%Hz
      end select
      do i = i_range(1), i_range(2)
         do j = j_range(1), j_range(2)
            do k = k_range(1), k_range(2)
               field(i,j,k) = field_value
            end do
         end do
      end do
   end subroutine

   function get_field_value(this, field_idx, fi,fj,fk) result(res)
      class(solver_t) :: this
      integer(kind=4), intent(in) :: field_idx
      integer(kind=4), intent(in) :: fi, fj, fk
      real(kind=rkind) :: res
      
      real(kind=rkind), pointer, dimension(:,:,:) :: field
      select case(field_idx)
      case(IEX)
         field => this%Ex
      case(IEY)
         field => this%Ey
      case(IEZ)
         field => this%Ez
      case(IHX)
         field => this%Hx
      case(IHY)
         field => this%Hy
      case(IHZ)
         field => this%Hz
      end select
      res = field(fi,fj,fk)
   end function

   subroutine launch_simulation(this)
      class(solver_t) :: this
      call this%init()
      call this%run()
      call this%finalize()
   end subroutine launch_simulation

   subroutine solver_init(this)
      class(solver_t) :: this

      integer(kind=4) :: i, j, k, field
      character(len=bufsize) :: whoami, chari, layoutcharID

      real(kind=rkind), pointer, dimension(:,:,:) :: Ex, Ey, Ez, Hx, Hy, Hz
      real(kind=rkind), pointer, dimension(:) :: Idxe, Idye, Idze, Idxh, Idyh, Idzh, dxe, dye, dze, dxh, dyh, dzh

      real(kind=RKIND_TIME) :: ultimodt
      
      character(len=bufsize) :: dubuf
      logical :: attinformado = .false.
      integer(kind=4) :: counts(0:MTLN_PROBE_ID)
      integer :: smallFlushSteps, regularFlushSteps
      type(memory_estimate_t) :: memoryEstimate
      type(parallel_info_t) :: parallelInfo
      integer(kind=8) :: hdf5Bytes

! #ifdef compileWithMPI
      integer(kind=4) :: dummyMin,dummyMax, ierr, resumeIostat
      real(kind=rkind) :: rdummy
! #endif
      this%control%fatalerror=.false.

      this%parar=.false.
      call this%perform%reset()
      call this%d_perform%reset()
      call this%thereAre%reset()
      this%thereAre%MagneticMedia = this%sgg%thereareMagneticMedia
      this%thereAre%PMLMagneticMedia = this%sgg%therearePMLMagneticMedia

      !prechecking of no offsetting to prevent errors in case of modifications
      I=this%sgg%Alloc(IEX)%XI
      J=this%sgg%Alloc(IEX)%YI
      K=this%sgg%Alloc(IEX)%ZI
      do field=IEY,6
         if (this%sgg%Alloc(field)%XI /= I) call log_msg(LOG_FATAL, 'SOLVER', 'OFFSETS IN INITIAL COORD NOT ALLOWED')
         if (this%sgg%Alloc(field)%YI /= J) call log_msg(LOG_FATAL, 'SOLVER', 'OFFSETS IN INITIAL COORD NOT ALLOWED')
         if (this%sgg%Alloc(field)%ZI /= K) call log_msg(LOG_FATAL, 'SOLVER', 'OFFSETS IN INITIAL COORD NOT ALLOWED')
      end do

      write(whoami,'(a,i5,a,i5,a)') '(',this%control%layoutnumber+1,'/',this%control%num_procs,') '
      !file names
      write(chari,*) this%control%layoutnumber+1
      if ((this%control%layoutnumber == 0).and.this%control%verbose) call reportmedia(this%sgg)
      layoutcharID = trim(adjustl(this%control%nInputRoot))//'_'//trim(adjustl(chari))
      call findbounds(this%bounds)

      call estimate_solver_memory(this%sgg, this%media, this%tag_numbers, .false., memoryEstimate)
      call check_memory_budget(memoryEstimate%totalBytes, 'before field allocation')
      call this%init_distances()
      Idxe => this%Idxe; Idye => this%Idye; Idze => this%Idze; Idxh => this%Idxh; Idyh => this%Idyh; Idzh => this%Idzh; dxe => this%dxe; dye => this%dye; dze => this%dze; dxh => this%dxh; dyh => this%dyh; dzh => this%dzh
!!!changed here to allow scaling on 211118 due to resuming problems: must read eps0, mu0 before doing numbers
      
      allocate (this%g%g1(0 : this%sgg%NumMedia),this%g%g2(0 : this%sgg%NumMedia),this%g%gm1(0 : this%sgg%NumMedia),this%g%gm2(0 : this%sgg%NumMedia))
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!! Field matrices creation (an extra cell is padded at each limit and direction to deal with PMC imaging with no index errors)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !careful, the dimensions must match those used in reallocate for the sggmiEx matrices, etc

      call this%init_fields()
      Ex => this%Ex; Ey => this%Ey; Ez => this%Ez; Hx => this%Hx; Hy => this%Hy; Hz => this%Hz
      
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!! Init the local variables and observation stuff needed by each module, taking into account resume status
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      dt0=this%sgg%dt !store it here for correct pscale input when resuming
      if (.not.this%control%resume) then
         Ex=0.0_RKIND; Ey=0.0_RKIND; Ez=0.0_RKIND; Hx=0.0_RKIND; Hy=0.0_RKIND; Hz=0.0_RKIND
         this%initialtimestep=0 
         this%lastexecutedtimestep=0
         this%lastexecutedtime=0.0_RKIND_TIME
      else
         write(dubuf,*) 'Init processing resuming data'
         call print11(this%control%layoutnumber,dubuf)
         if (this%control%resume_fromold) then
            open (14,file=trim(adjustl(this%control%nresumeable2))//'.old',form='unformatted',iostat=resumeIostat)
         else
            open (14,file=trim(adjustl(this%control%nresumeable2)),form='unformatted',iostat=resumeIostat)
         end if
         !fatal here aborts every rank; a rank left out of the MPI calls below would hang the others
         if (resumeIostat /= 0) call log_msg(LOG_FATAL, 'RESUMING', 'Cannot open restart fields: '//trim(adjustl(this%control%nresumeable2)))
         call ReadFields(this%sgg%alloc,this%lastexecutedtimestep,this%lastexecutedtime,ultimodt,this%eps0,this%mu0,this%control%num_procs,Ex,Ey,Ez,Hx,Hy,Hz)
         this%sgg%dt=ultimodt !to allow scaling
      !!!!!!!!!!!!No need to re-synchronize but I do it !!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef CompileWithMPI
         rdummy=this%sgg%dt
         call MPIupdateMin(real(this%sgg%dt,RKIND),rdummy)
         rdummy=this%eps0
         call MPIupdateMin(this%eps0,rdummy)
         rdummy=this%mu0
         call MPIupdateMin(this%mu0,rdummy)
#endif
#ifdef CompileWithMPI
         call MPI_AllReduce(this%lastexecutedtimestep, dummyMin, 1_4, MPI_INTEGER, MPI_MIN, SUBCOMM_MPI, ierr)
         call MPI_AllReduce(this%lastexecutedtimestep, dummyMax, 1_4, MPI_INTEGER, MPI_MAX, SUBCOMM_MPI, ierr)
         if ((dummyMax /= this%lastexecutedtimestep).or.(dummyMin /= this%lastexecutedtimestep)) then
#ifdef CompileWithOldSaving
            if (this%control%resume_fromold) then
               close (14)
               write(dubuf,*) 'Incoherence between MPI saved steps for resuming.', dummyMin,dummyMax,this%lastexecutedtimesteP
               call log_msg(LOG_FATAL, 'SOLVER', BUFF) !so that it returns
               call this%destroy_and_deallocate()
               return
            else
               write(dubuf,*) 'Incoherence between MPI saved steps for resuming. Retrying with -old....'
               call print11(this%control%layoutnumber,dubuf)
               this%control%resume_fromold=.true.
               close (14)
               open (14,file=trim(adjustl(this%control%nresumeable2))//'.old',form='unformatted',iostat=resumeIostat)
               if (resumeIostat /= 0) call log_msg(LOG_FATAL, 'RESUMING', 'Cannot open restart fields: '//trim(adjustl(this%control%nresumeable2))//'.old')
               call ReadFields(this%sgg%alloc,this%lastexecutedtimestep,this%lastexecutedtime,ultimodt,this%eps0,this%mu0,this%control%num_procs,Ex,Ey,Ez,Hx,Hy,Hz)
               this%sgg%dt=ultimodt !to allow scaling
               call MPI_AllReduce(this%lastexecutedtimestep, dummyMin, 1_4, MPI_INTEGER, MPI_MIN, SUBCOMM_MPI, ierr)
               call MPI_AllReduce(this%lastexecutedtimestep, dummyMax, 1_4, MPI_INTEGER, MPI_MAX, SUBCOMM_MPI, ierr)
               if ((dummyMax /= this%lastexecutedtimestep).or.(dummyMin /= this%lastexecutedtimestep)) then
                  write(DUbuf,*) 'NO success. fields.old MPI are also incoherent for resuming.', dummyMin,dummyMax,this%lastexecutedtimestep
                  call log_msg(LOG_FATAL, 'SOLVER', DUBUF) !so that it returns
                  call this%destroy_and_deallocate()
                  return
               else
                  write(dubuf,*) 'SUCCESS: Restarting from .fields.old instead. From n=',this%lastexecutedtimestep
                  call print11(this%control%layoutnumber,dubuf)
               end if
            end if
#else
            close (14)

            write(dubuf,*) 'Incoherence between MPI saved steps for resuming.',dummyMin,dummyMax,this%lastexecutedtimestep
            call log_msg(LOG_FATAL, 'SOLVER', dubuf) !so that it returns
            call this%destroy_and_deallocate()
            return
#endif
         end if
#endif
         this%initialtimestep=this%lastexecutedtimestep+1
         this%control%resume_time = this%lastexecutedtime
         write(dubuf,*) '[OK] processing resuming data. Last executed time step ',this%lastexecutedtimestep
         call print11(this%control%layoutnumber,dubuf)
      end if

      if (this%initialtimestep>this%control%finaltimestep) then
          call log_msg(LOG_FATAL, 'SOLVER', 'Initial time step greater than final one') !so that it returns
          call this%destroy_and_deallocate()
          return
      end if
!!!initializes the time vector to allow scaling 191118
      call crea_timevector(this%sgg,this%lastexecutedtimestep,this%control%finaltimestep,this%lastexecutedtime)
!!!!!!!!!!!!!!!!!!!!!

! !end of my change here

      call updateSigmaM(attinformado)
      call updateThinWiresSigma(attinformado)
      call calc_G1G2Gm1Gm2(this%sgg,this%g,this%eps0,this%mu0)
      call revertThinWiresSigma()
 
      !
#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
      write(dubuf,*) 'Init Reporting...';  call print11(this%control%layoutnumber,dubuf)
      call InitReporting(this%sgg,this%control)
      call reportSimulationOptions()

#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
      write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)
      !!!CAREFUL: IF THE ORDER OF THESE INITIALIZATIONS IS CHANGED, THE STORAGE ORDER IN RESUMING MUST BE CHANGED
#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif

      call initializeBorders()
      call initializeLumped()
      call initializeWires()
#ifdef CompileWithMTLN
       if (this%thereAre%MTLNbundles) then
          call InitMTLNObservation(this%control%nInputRoot)
          this%mtlnObservationInitialized = .true.
       end if
#endif
      call initializeAnisotropic()
      call initializeSGBC()
      call initializeMultiports()
      call initializeConformalElements()
      call initializeConformal()
      
      call initializeEDispersives()
      call initializeMDispersives()
      call initializePlanewave()
      call initializeNodalSources()

      call fillMtag(this%sgg, this%media%sggMiEx, this%media%sggMiEy, this%media%sggMiEz, this%media%sggMiHx, this%media%sggMiHy, this%media%sggMiHz,this%media%sggMtag, this%bounds, this%tag_numbers)
      call initializeObservation()

      !!!!playing with fire !!!210815 I synchronize the media matrices because they are sometimes needed. I reuse old non-CRAY routines of mine. They are only used here
      !MPI initialization
#ifdef CompileWithMPI
      call initializeMPI()
#endif

      call collect_parallel_info(parallelInfo)
      call report_parallel_info(parallelInfo, this%control%layoutnumber)

#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif

      if (this%control%resume) close (14)
      !
      this%n=this%initialtimestep
      this%ini_save = this%initialtimestep
      this%n_info = 5 + this%initialtimestep

      write(dubuf,*) 'Init Timing...';  call print11(this%control%layoutnumber,dubuf)
      ! Collective on all ranks: thereAre%Observation is rank-local.
      call report_outputs_memory(this%control%layoutnumber, counts)
      this%anyObservation = this%thereAre%Observation
#ifdef CompileWithMPI
      call MPI_AllReduce(this%thereAre%Observation, this%anyObservation, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, ierr)
#endif
      call flush_cadence_from_counts(counts, smallFlushSteps, regularFlushSteps)
      call InitTiming(this%sgg, this%control, this%initialtimestep, this%anyObservation, smallFlushSteps, regularFlushSteps)

      call estimate_hdf5_workspace_bytes(this%sgg, this%control, hdf5Bytes)
      call check_memory_budget(hdf5Bytes, 'before time stepping')


      call CLOSEWARNINGFILE(this%control%layoutnumber,this%control%num_procs,this%control%fatalerror,.false.,this%control%simu_devia) !here the stochastic is already split and there are two this%control%layoutnumber=0

      if (this%control%fatalerror) then
         dubuf='FATAL ERRORS. Revise *Warnings.txt file. ABORTING...'
         call log_msg(LOG_FATAL, 'SOLVER', dubuf) !so that it returns
         call this%destroy_and_deallocate()
         return
      end if
#ifdef CompileWithMPI
      call flushMPIdata()
#endif

!!!I do not know if the wires - sgbcs sync order matters 150519
#ifdef CompileWithMPI
#ifdef CompileWithStochastic
      if (this%control%stochastic)  then
         call syncstoch_mpi_sgbcs(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
         call syncstoch_mpi_lumped(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
      end if
#endif    
#endif    

      call printSimulationStart()
   
contains

      subroutine findbounds(b)
         !
         type(bounds_t), intent(out) :: b
         !

         !Do not touch. Leave as they are allocated
         b%dxe%XI=this%sgg%alloc(IHX)%XI
         b%dxe%XE=this%sgg%alloc(IHX)%XE
         b%dye%YI=this%sgg%alloc(IHY)%YI
         b%dye%YE=this%sgg%alloc(IHY)%YE
         b%dze%ZI=this%sgg%alloc(IHZ)%ZI
         b%dze%ZE=this%sgg%alloc(IHZ)%ZE
         !
         b%dxh%XI=this%sgg%alloc(IEX)%XI
         b%dxh%XE=this%sgg%alloc(IEX)%XE
         b%dyh%YI=this%sgg%alloc(IEY)%YI
         b%dyh%YE=this%sgg%alloc(IEY)%YE
         b%dzh%ZI=this%sgg%alloc(IEZ)%ZI
         b%dzh%ZE=this%sgg%alloc(IEZ)%ZE

         !
         !Do not touch. Leave as they are allocated
         b%Ex%XI=this%sgg%Alloc(IEX)%XI
         b%Ex%XE=this%sgg%Alloc(IEX)%XE
         b%Ey%XI=this%sgg%Alloc(IEY)%XI
         b%Ey%XE=this%sgg%Alloc(IEY)%XE
         b%Ez%XI=this%sgg%Alloc(IEZ)%XI
         b%Ez%XE=this%sgg%Alloc(IEZ)%XE
         !
         b%Hx%XI=this%sgg%Alloc(IHX)%XI
         b%Hx%XE=this%sgg%Alloc(IHX)%XE
         b%Hy%XI=this%sgg%Alloc(IHY)%XI
         b%Hy%XE=this%sgg%Alloc(IHY)%XE
         b%Hz%XI=this%sgg%Alloc(IHZ)%XI
         b%Hz%XE=this%sgg%Alloc(IHZ)%XE
         !
         b%Ex%YI=this%sgg%Alloc(IEX)%YI
         b%Ex%YE=this%sgg%Alloc(IEX)%YE
         b%Ey%YI=this%sgg%Alloc(IEY)%YI
         b%Ey%YE=this%sgg%Alloc(IEY)%YE
         b%Ez%YI=this%sgg%Alloc(IEZ)%YI
         b%Ez%YE=this%sgg%Alloc(IEZ)%YE
         !
         b%Hx%YI=this%sgg%Alloc(IHX)%YI
         b%Hx%YE=this%sgg%Alloc(IHX)%YE
         b%Hy%YI=this%sgg%Alloc(IHY)%YI
         b%Hy%YE=this%sgg%Alloc(IHY)%YE
         b%Hz%YI=this%sgg%Alloc(IHZ)%YI
         b%Hz%YE=this%sgg%Alloc(IHZ)%YE
         !
         b%Ex%ZI=this%sgg%Alloc(IEX)%ZI
         b%Ex%ZE=this%sgg%Alloc(IEX)%ZE
         b%Ey%ZI=this%sgg%Alloc(IEY)%ZI
         b%Ey%ZE=this%sgg%Alloc(IEY)%ZE
         b%Ez%ZI=this%sgg%Alloc(IEZ)%ZI
         b%Ez%ZE=this%sgg%Alloc(IEZ)%ZE
         !
         b%Hx%ZI=this%sgg%Alloc(IHX)%ZI
         b%Hx%ZE=this%sgg%Alloc(IHX)%ZE
         b%Hy%ZI=this%sgg%Alloc(IHY)%ZI
         b%Hy%ZE=this%sgg%Alloc(IHY)%ZE
         b%Hz%ZI=this%sgg%Alloc(IHZ)%ZI
         b%Hz%ZE=this%sgg%Alloc(IHZ)%ZE
         !
         !
         !

         !matrix indexes. Nothing to change. This is how they are allocated
         b%sggMiEx%XI=this%sgg%Alloc(IEX)%XI
         b%sggMiEx%XE=this%sgg%Alloc(IEX)%XE
         b%sggMiEy%XI=this%sgg%Alloc(IEY)%XI
         b%sggMiEy%XE=this%sgg%Alloc(IEY)%XE
         b%sggMiEz%XI=this%sgg%Alloc(IEZ)%XI
         b%sggMiEz%XE=this%sgg%Alloc(IEZ)%XE
         !
         b%sggMiHx%XI=this%sgg%Alloc(IHX)%XI
         b%sggMiHx%XE=this%sgg%Alloc(IHX)%XE
         b%sggMiHy%XI=this%sgg%Alloc(IHY)%XI
         b%sggMiHy%XE=this%sgg%Alloc(IHY)%XE
         b%sggMiHz%XI=this%sgg%Alloc(IHZ)%XI
         b%sggMiHz%XE=this%sgg%Alloc(IHZ)%XE
         !
         b%sggMiEx%YI=this%sgg%Alloc(IEX)%YI
         b%sggMiEx%YE=this%sgg%Alloc(IEX)%YE
         b%sggMiEy%YI=this%sgg%Alloc(IEY)%YI
         b%sggMiEy%YE=this%sgg%Alloc(IEY)%YE
         b%sggMiEz%YI=this%sgg%Alloc(IEZ)%YI
         b%sggMiEz%YE=this%sgg%Alloc(IEZ)%YE
         !
         b%sggMiHx%YI=this%sgg%Alloc(IHX)%YI
         b%sggMiHx%YE=this%sgg%Alloc(IHX)%YE
         b%sggMiHy%YI=this%sgg%Alloc(IHY)%YI
         b%sggMiHy%YE=this%sgg%Alloc(IHY)%YE
         b%sggMiHz%YI=this%sgg%Alloc(IHZ)%YI
         b%sggMiHz%YE=this%sgg%Alloc(IHZ)%YE
         !
         b%sggMiEx%ZI=this%sgg%Alloc(IEX)%ZI
         b%sggMiEx%ZE=this%sgg%Alloc(IEX)%ZE
         b%sggMiEy%ZI=this%sgg%Alloc(IEY)%ZI
         b%sggMiEy%ZE=this%sgg%Alloc(IEY)%ZE
         b%sggMiEz%ZI=this%sgg%Alloc(IEZ)%ZI
         b%sggMiEz%ZE=this%sgg%Alloc(IEZ)%ZE
         !
         b%sggMiHx%ZI=this%sgg%Alloc(IHX)%ZI
         b%sggMiHx%ZE=this%sgg%Alloc(IHX)%ZE
         b%sggMiHy%ZI=this%sgg%Alloc(IHY)%ZI
         b%sggMiHy%ZE=this%sgg%Alloc(IHY)%ZE
         b%sggMiHz%ZI=this%sgg%Alloc(IHZ)%ZI
         b%sggMiHz%ZE=this%sgg%Alloc(IHZ)%ZE
         !
         !
         !
         b%sweepEx%XI=this%sgg%Sweep(IEX)%XI
         b%sweepEx%XE=this%sgg%Sweep(IEX)%XE
         b%sweepEy%XI=this%sgg%Sweep(IEY)%XI
         b%sweepEy%XE=this%sgg%Sweep(IEY)%XE
         b%sweepEz%XI=this%sgg%Sweep(IEZ)%XI
         b%sweepEz%XE=this%sgg%Sweep(IEZ)%XE
         !
         b%sweepHx%XI=this%sgg%Sweep(IHX)%XI
         b%sweepHx%XE=this%sgg%Sweep(IHX)%XE
         b%sweepHy%XI=this%sgg%Sweep(IHY)%XI
         b%sweepHy%XE=this%sgg%Sweep(IHY)%XE
         b%sweepHz%XI=this%sgg%Sweep(IHZ)%XI
         b%sweepHz%XE=this%sgg%Sweep(IHZ)%XE
         !
         !
         b%sweepEx%YI=this%sgg%Sweep(IEX)%YI
         b%sweepEx%YE=this%sgg%Sweep(IEX)%YE
         b%sweepEy%YI=this%sgg%Sweep(IEY)%YI
         b%sweepEy%YE=this%sgg%Sweep(IEY)%YE
         b%sweepEz%YI=this%sgg%Sweep(IEZ)%YI
         b%sweepEz%YE=this%sgg%Sweep(IEZ)%YE
         !
         b%sweepHx%YI=this%sgg%Sweep(IHX)%YI
         b%sweepHx%YE=this%sgg%Sweep(IHX)%YE
         b%sweepHy%YI=this%sgg%Sweep(IHY)%YI
         b%sweepHy%YE=this%sgg%Sweep(IHY)%YE
         b%sweepHz%YI=this%sgg%Sweep(IHZ)%YI
         b%sweepHz%YE=this%sgg%Sweep(IHZ)%YE
         !
         b%sweepEx%ZI=this%sgg%Sweep(IEX)%ZI
         b%sweepEx%ZE=this%sgg%Sweep(IEX)%ZE
         b%sweepEy%ZI=this%sgg%Sweep(IEY)%ZI
         b%sweepEy%ZE=this%sgg%Sweep(IEY)%ZE
         b%sweepEz%ZI=this%sgg%Sweep(IEZ)%ZI
         b%sweepEz%ZE=this%sgg%Sweep(IEZ)%ZE
         !
         b%sweepHx%ZI=this%sgg%Sweep(IHX)%ZI
         b%sweepHx%ZE=this%sgg%Sweep(IHX)%ZE
         b%sweepHy%ZI=this%sgg%Sweep(IHY)%ZI
         b%sweepHy%ZE=this%sgg%Sweep(IHY)%ZE
         b%sweepHz%ZI=this%sgg%Sweep(IHZ)%ZI
         b%sweepHz%ZE=this%sgg%Sweep(IHZ)%ZE
         !
         b%sweepSINPMLEx%XI=this%sgg%SINPMLSweep(IEX)%XI
         b%sweepSINPMLEy%XI=this%sgg%SINPMLSweep(IEY)%XI
         b%sweepSINPMLEz%XI=this%sgg%SINPMLSweep(IEZ)%XI
         b%sweepSINPMLHx%XI=this%sgg%SINPMLSweep(IHX)%XI
         b%sweepSINPMLHy%XI=this%sgg%SINPMLSweep(IHY)%XI
         b%sweepSINPMLHz%XI=this%sgg%SINPMLSweep(IHZ)%XI
         !
         b%sweepSINPMLEx%XE=this%sgg%SINPMLSweep(IEX)%XE
         b%sweepSINPMLEy%XE=this%sgg%SINPMLSweep(IEY)%XE
         b%sweepSINPMLEz%XE=this%sgg%SINPMLSweep(IEZ)%XE
         b%sweepSINPMLHx%XE=this%sgg%SINPMLSweep(IHX)%XE
         b%sweepSINPMLHy%XE=this%sgg%SINPMLSweep(IHY)%XE
         b%sweepSINPMLHz%XE=this%sgg%SINPMLSweep(IHZ)%XE
         !
         b%sweepSINPMLEx%YI=this%sgg%SINPMLSweep(IEX)%YI
         b%sweepSINPMLEy%YI=this%sgg%SINPMLSweep(IEY)%YI
         b%sweepSINPMLEz%YI=this%sgg%SINPMLSweep(IEZ)%YI
         b%sweepSINPMLHx%YI=this%sgg%SINPMLSweep(IHX)%YI
         b%sweepSINPMLHy%YI=this%sgg%SINPMLSweep(IHY)%YI
         b%sweepSINPMLHz%YI=this%sgg%SINPMLSweep(IHZ)%YI
         !
         b%sweepSINPMLEx%YE=this%sgg%SINPMLSweep(IEX)%YE
         b%sweepSINPMLEy%YE=this%sgg%SINPMLSweep(IEY)%YE
         b%sweepSINPMLEz%YE=this%sgg%SINPMLSweep(IEZ)%YE
         b%sweepSINPMLHx%YE=this%sgg%SINPMLSweep(IHX)%YE
         b%sweepSINPMLHy%YE=this%sgg%SINPMLSweep(IHY)%YE
         b%sweepSINPMLHz%YE=this%sgg%SINPMLSweep(IHZ)%YE
         !
         b%sweepSINPMLEx%ZI=this%sgg%SINPMLSweep(IEX)%ZI
         b%sweepSINPMLEy%ZI=this%sgg%SINPMLSweep(IEY)%ZI
         b%sweepSINPMLEz%ZI=this%sgg%SINPMLSweep(IEZ)%ZI
         b%sweepSINPMLHx%ZI=this%sgg%SINPMLSweep(IHX)%ZI
         b%sweepSINPMLHy%ZI=this%sgg%SINPMLSweep(IHY)%ZI
         b%sweepSINPMLHz%ZI=this%sgg%SINPMLSweep(IHZ)%ZI
         !
         b%sweepSINPMLEx%ZE=this%sgg%SINPMLSweep(IEX)%ZE
         b%sweepSINPMLEy%ZE=this%sgg%SINPMLSweep(IEY)%ZE
         b%sweepSINPMLEz%ZE=this%sgg%SINPMLSweep(IEZ)%ZE
         b%sweepSINPMLHx%ZE=this%sgg%SINPMLSweep(IHX)%ZE
         b%sweepSINPMLHy%ZE=this%sgg%SINPMLSweep(IHY)%ZE
         b%sweepSINPMLHz%ZE=this%sgg%SINPMLSweep(IHZ)%ZE

         !

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !find lenghts
         !this is automatic. Nothing to change
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !
         b%Ex%NX=b%Ex%XE-b%Ex%XI+1
         b%Ex%NY=b%Ex%YE-b%Ex%YI+1
         b%Ex%NZ=b%Ex%ZE-b%Ex%ZI+1

         b%Ey%NX=b%Ey%XE-b%Ey%XI+1
         b%Ey%NY=b%Ey%YE-b%Ey%YI+1
         b%Ey%NZ=b%Ey%ZE-b%Ey%ZI+1

         b%Ez%NX=b%Ez%XE-b%Ez%XI+1
         b%Ez%NY=b%Ez%YE-b%Ez%YI+1
         b%Ez%NZ=b%Ez%ZE-b%Ez%ZI+1
         !
         b%Hx%NX=b%Hx%XE-b%Hx%XI+1
         b%Hx%NY=b%Hx%YE-b%Hx%YI+1
         b%Hx%NZ=b%Hx%ZE-b%Hx%ZI+1
         !
         b%Hy%NX=b%Hy%XE-b%Hy%XI+1
         b%Hy%NY=b%Hy%YE-b%Hy%YI+1
         b%Hy%NZ=b%Hy%ZE-b%Hy%ZI+1
         !
         b%Hz%NX=b%Hz%XE-b%Hz%XI+1
         b%Hz%NY=b%Hz%YE-b%Hz%YI+1
         b%Hz%NZ=b%Hz%ZE-b%Hz%ZI+1
         !
         !
         b%sweepEx%NX=b%sweepEx%XE-b%sweepEx%XI+1
         b%sweepEx%NY=b%sweepEx%YE-b%sweepEx%YI+1
         b%sweepEx%NZ=b%sweepEx%ZE-b%sweepEx%ZI+1
         !
         b%sweepEy%NX=b%sweepEy%XE-b%sweepEy%XI+1
         b%sweepEy%NY=b%sweepEy%YE-b%sweepEy%YI+1
         b%sweepEy%NZ=b%sweepEy%ZE-b%sweepEy%ZI+1
         !
         b%sweepEz%NX=b%sweepEz%XE-b%sweepEz%XI+1
         b%sweepEz%NY=b%sweepEz%YE-b%sweepEz%YI+1
         b%sweepEz%NZ=b%sweepEz%ZE-b%sweepEz%ZI+1
         !
         b%sweepHx%NX=b%sweepHx%XE-b%sweepHx%XI+1
         b%sweepHx%NY=b%sweepHx%YE-b%sweepHx%YI+1
         b%sweepHx%NZ=b%sweepHx%ZE-b%sweepHx%ZI+1
         !
         b%sweepHy%NX=b%sweepHy%XE-b%sweepHy%XI+1
         b%sweepHy%NY=b%sweepHy%YE-b%sweepHy%YI+1
         b%sweepHy%NZ=b%sweepHy%ZE-b%sweepHy%ZI+1
         !
         b%sweepHz%NX=b%sweepHz%XE-b%sweepHz%XI+1
         b%sweepHz%NY=b%sweepHz%YE-b%sweepHz%YI+1
         b%sweepHz%NZ=b%sweepHz%ZE-b%sweepHz%ZI+1
         !
         !
         b%sggMiEx%NX=b%sggMiEx%XE-b%sggMiEx%XI+1
         b%sggMiEx%NY=b%sggMiEx%YE-b%sggMiEx%YI+1
         b%sggMiEx%NZ=b%sggMiEx%ZE-b%sggMiEx%ZI+1
         b%sggMiEy%NX=b%sggMiEy%XE-b%sggMiEy%XI+1
         b%sggMiEy%NY=b%sggMiEy%YE-b%sggMiEy%YI+1
         b%sggMiEy%NZ=b%sggMiEy%ZE-b%sggMiEy%ZI+1
         b%sggMiEz%NX=b%sggMiEz%XE-b%sggMiEz%XI+1
         b%sggMiEz%NY=b%sggMiEz%YE-b%sggMiEz%YI+1
         b%sggMiEz%NZ=b%sggMiEz%ZE-b%sggMiEz%ZI+1
         !
         b%sggMiHx%NX=b%sggMiHx%XE-b%sggMiHx%XI+1
         b%sggMiHx%NY=b%sggMiHx%YE-b%sggMiHx%YI+1
         b%sggMiHx%NZ=b%sggMiHx%ZE-b%sggMiHx%ZI+1
         b%sggMiHy%NX=b%sggMiHy%XE-b%sggMiHy%XI+1
         b%sggMiHy%NY=b%sggMiHy%YE-b%sggMiHy%YI+1
         b%sggMiHy%NZ=b%sggMiHy%ZE-b%sggMiHy%ZI+1
         b%sggMiHz%NX=b%sggMiHz%XE-b%sggMiHz%XI+1
         b%sggMiHz%NY=b%sggMiHz%YE-b%sggMiHz%YI+1
         b%sggMiHz%NZ=b%sggMiHz%ZE-b%sggMiHz%ZI+1
         !
         !
         !these lengths are relative to the layout !careful
         b%dxe%NX=b%dxe%XE-b%dxe%XI+1
         b%dye%NY=b%dye%YE-b%dye%YI+1
         b%dze%NZ=b%dze%ZE-b%dze%ZI+1
         !
         b%dxh%NX=b%dxh%XE-b%dxh%XI+1
         b%dyh%NY=b%dyh%YE-b%dyh%YI+1
         b%dzh%NZ=b%dzh%ZE-b%dzh%ZI+1


      end subroutine

      subroutine updateSigmaM(att)
         logical, intent(inout) :: att
         real(kind=rkind) :: deltaespmax, fmax, skin_depth
         logical :: hayattmedia = .false.
         real(kind = rkind) :: mur,epr
         character(len=BUFSIZE) :: buff   
         integer :: i
         if (abs(this%control%attfactorc-1.0_RKIND) > 1.0e-12_RKIND) then
            att=.false.
            do i=1,this%sgg%nummedia
               if (this%sgg%Med(i)%Is%MultiportPadding) then
                  this%sgg%Med(i)%SigmaM =(-2.0_RKIND * (-1.0_RKIND + this%control%attfactorc)*this%mu0)/((1 + this%control%attfactorc)*this%sgg%dt)
                  hayattmedia=.true.
               end if
               deltaespmax=max(max(maxval(this%sgg%dx),maxval(this%sgg%dy)),maxval(this%sgg%dz))
               if (hayattmedia.and. .not. att) then
                  !!!!info on stabilization
                  epr   =1.0_RKIND
                  mur   =1.0_RKIND
                  !!
                  write(buff,'(a,2e10.2e3)') ' Composites stabilization att. factor=',this%control%attfactorc,this%sgg%Med(i)%SigmaM

                  call log_msg(LOG_INFO, 'SOLVER', buff)
                  !!
                  fmax=1.0_RKIND / (10.0_RKIND * this%sgg%dt)
                  skin_depth=1.0_RKIND / (Sqrt(2.0_RKIND)*fmax*Pi*(epr*this%eps0**2*(4*mur*this%mu0**2.0_RKIND + this%sgg%Med(i)%Sigmam**2/(fmax**2*Pi**2.0_RKIND )))**0.25_RKIND * &
                  Sin(atan2(2*Pi*epr*this%eps0*mur*this%mu0, - (epr*this%eps0*this%sgg%Med(i)%Sigmam)/fmax)/2.0_RKIND))
                  write(buff,'(a,e9.2e2,a,e10.2e3)') ' At 10 samp/per f=',fmax,',Max Att(dB)=', &
                  -(0.0001295712360834271997*AIMAG(fmax*Sqrt((epr*((0,-2.825225e7) + &
                  8.8757061047382236e6*mur + this%control%attfactorc*((0,2.825225e7) + 8.8757061047382236e6*mur)))/ &
                  (1.124121310242e12 + 1.124121310242e12*this%control%attfactorc))*min(deltaespmax,skin_depth)))
                  if (this%control%layoutnumber == 0) call log_msg(LOG_INFO, 'SOLVER', buff)
                  if (fmax > 3e9) then
                     fmax=3e9
                     write(buff,'(a,e9.2e2,a,e10.2e3)') '             At f=',fmax,',Max Att(dB)=', &
                     -(0.0001295712360834271997*AIMAG(fmax*Sqrt((epr*((0,-2.825225e7) + &
                     8.8757061047382236e6*mur + this%control%attfactorc*((0,2.825225e7) + 8.8757061047382236e6*mur)))/ &
                     (1.124121310242e12 + 1.124121310242e12*this%control%attfactorc))*min(deltaespmax,skin_depth)))
                     if (this%control%layoutnumber == 0) call log_msg(LOG_INFO, 'SOLVER', buff)
                  end if
                  att=.true.
               end if
            end do
         end if
      end subroutine updateSigmaM

      subroutine updateThinWiresSigma(att)
         logical, intent(inout) :: att
         character(len=BUFSIZE) :: buff   
         integer :: i
         if (abs(this%control%attfactorw-1.0_RKIND) > 1.0e-12_RKIND) then
            att=.false.
            do i=1,this%sgg%nummedia
               if (this%sgg%Med(i)%Is%ThinWire) then
                  this%sgg%Med(i)%Sigma =(-2.0_RKIND * (-1.0_RKIND + this%control%attfactorw)*this%eps0)/((1 + this%control%attfactorw)*this%sgg%dt)
                  if (.not.att) then
                     write(buff,'(a,2e10.2e3)') ' WIREs stabilization att. factors=',this%control%attfactorw,this%sgg%Med(i)%Sigma
                     if (this%control%layoutnumber == 0) call log_msg(LOG_INFO, 'SOLVER', buff)
                     att=.true.
                  end if
               end if
            end do
         end if
      end subroutine updateThinWiresSigma

      subroutine revertThinWiresSigma()
         integer :: i
         if (abs(this%control%attfactorw-1.0_RKIND) > 1.0e-12_RKIND) then
            do i=1,this%sgg%nummedia
               if (this%sgg%Med(i)%Is%ThinWire) then
                  this%sgg%Med(i)%Sigma = 0.0_RKIND !revert!!! !necessary so it is not taken as a lossy one later in wires !only g1,g2 are touched
               end if
            end do
         end if
      end subroutine

      subroutine reportSimulationOptions()
         character(len=BUFSIZE) :: buff   
         if ((this%control%layoutnumber == 0).and.this%control%verbose) then
            write(buff,'(a,3e9.2e2)') 'CPML  alpha, alphaorder, kappa factors= ', this%control%alphamaxpar,this%control%alphaOrden,this%control%kappamaxpar
            call log_msg(LOG_INFO, 'SOLVER', buff)
            if (this%control%extraMedium%exists) then
               write(buff,'(a,i5,e9.2e2)') 'CPML correction size,factor to scale sigmamax = ', &
               this%control%extraMedium%pml_size,this%control%extraMedium%sigma
               call log_msg(LOG_INFO, 'SOLVER', buff)
            end if
            write(buff,*) 'saveall=',this%control%saveall,', flushsecondsFields=',this%control%flushsecondsFields,', flushsecondsData=',this%control%flushsecondsData,', maxCPUtime=',this%control%maxCPUtime,', singlefilewrite=',this%control%singlefilewrite
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'TAPARRABOS=',this%control%TAPARRABOS,', wiresflavor=',trim(adjustl(this%control%wiresflavor)),', mindistwires=',this%control%mindistwires,', wirecrank=',this%control%wirecrank , 'makeholes=',this%control%makeholes
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'connectendings=',this%control%connectendings,', isolategroupgroups=',this%control%isolategroupgroups
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'wirethickness ', this%control%wirethickness, 'stableradholland=',this%control%stableradholland,'mtlnberenger=',this%control%mtlnberenger,' inductance_model=',trim(adjustl(this%control%inductance_model)), &
                        ', inductance_order=',this%control%inductance_order,', groundwires=',this%control%groundwires,' ,fieldtotl=',this%control%fieldtotl,' noSlantedcrecepelo =',this%control%noSlantedcrecepelo 
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'sgbc=',this%control%sgbc,', mibc=',this%control%mibc,', attfactorc=',this%control%attfactorc,', attfactorw=',this%control%attfactorw
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'NOcompomur=',this%control%NOcompomur,', ADE=',this%control%ADE,', conformalskin=',this%control%conformalskin,', sgbcFreq=',this%control%sgbcFreq,', sgbcresol=',this%control%sgbcresol,', sgbccrank=',this%control%sgbccrank,', sgbcDepth=',this%control%sgbcdepth
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'mur_second=',this%control%mur_second,', murafterpml=',this%control%murafterpml,', facesNF2FF%tr=',this%control%facesNF2FF%tr,', facesNF2FF%fr=',this%control%facesNF2FF%fr,', facesNF2FF%iz=',this%control%facesNF2FF%iz
            call log_msg(LOG_INFO, 'SOLVER', buff)
            write(buff,*) 'facesNF2FF%de=',this%control%facesNF2FF%de,', facesNF2FF%ab=',this%control%facesNF2FF%ab,', facesNF2FF%ar=',this%control%facesNF2FF%ar,', NF2FFDecim=',this%control%NF2FFDecim
            call log_msg(LOG_INFO, 'SOLVER', buff)
         end if
      end subroutine

      subroutine initializeBorders()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput
         integer(kind=8) :: cpmlBytes
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif
         write(dubuf,*) 'Init Other Borders...';  call print11(this%control%layoutnumber,dubuf)
         call InitOtherBorders    (this%sgg,this%thereAre)
         l_auxinput=this%thereAre%PECBorders.or.this%thereAre%PMCBorders.or.this%thereAre%PeriodicBorders
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are PEC, PMC or periodic Borders';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no PEC, PMC or periodic Borders found';  call print11(this%control%layoutnumber,dubuf)
            end if
            
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init CPML Borders...';  call print11(this%control%layoutnumber,dubuf)
         call estimate_cpml_memory(this%sgg, this%sinPML_fullsize, cpmlBytes)
         call check_memory_budget(cpmlBytes, 'before CPML initialization')
         call InitCPMLBorders     (this%sgg,this%sinPML_fullsize,this%thereAre%PMLBorders,this%control, &
                                 dxe,dye,dze,dxh,dyh,dzh,Idxe,Idye,Idze,Idxh,Idyh,Idzh,this%eps0,this%mu0)

         l_auxinput=this%thereAre%PMLBorders
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are CPML Borders';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no CPML Borders found';  call print11(this%control%layoutnumber,dubuf)
         end if

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init PML Bodies...';  call print11(this%control%layoutnumber,dubuf)
         call InitPMLbodies(this%sgg,this%media,Ex,Ey,Ez,Hx,Hy,Hz,IDxe,IDye,IDze,IDxh,IDyh,IDzh,this%g%g2,this%g%gm2,this%thereAre%PMLbodies,this%control,this%eps0,this%mu0)
         l_auxinput=this%thereAre%PMLbodies
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are PML Bodies';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no PML Bodies found';  call print11(this%control%layoutnumber,dubuf)
         end if
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init Mur Borders...';  call print11(this%control%layoutnumber,dubuf)
         call InitMURBorders      (this%sgg,this%thereAre%MURBorders,this%control%resume,Idxh,Idyh,Idzh,this%eps0,this%mu0)
         l_auxinput= this%thereAre%MURBorders
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         if (l_auxoutput) then
               write (dubuf,*) '----> there are Mur Borders';  call print11(this%control%layoutnumber,dubuf)
         else
               write(dubuf,*) '----> no Mur Borders found';  call print11(this%control%layoutnumber,dubuf)
         end if

      end subroutine initializeBorders

      subroutine initializeLumped()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

         !init lumped must go before wires because it touches the material conductivity !mmmm careful 120123
         write(dubuf,*) 'Init Lumped Elements...';  call print11(this%control%layoutnumber,dubuf)
         call InitLumped(this%sgg,this%media,Ex,Ey,Ez,Hx,Hy,Hz,IDxe,IDye,IDze,IDxh,IDyh,IDzh,this%control,this%thereAre%Lumpeds,this%eps0,this%mu0)
         l_auxinput=this%thereAre%Lumpeds
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif   
         if (l_auxoutput) then
             write (dubuf,*) '----> there are Structured lumped elements';  call print11(this%control%layoutnumber,dubuf)
         else
              write(dubuf,*) '----> no lumped Structured elements found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializeLumped

      subroutine initializeWires()
         real(kind=RKIND_TIME) :: dtcritico, newdtcritico
         character(len=BUFSIZE) :: dubuf, buff
         logical :: l_auxinput, l_auxoutput
         integer(kind=8) :: wireBytes
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif
         dtcritico=this%sgg%dt
#ifdef CompileWithMTLN
         if (trim(adjustl(this%control%wiresflavor))=='mtln') then
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            write(dubuf,*) 'Init MTLN Wires...';  call print11(this%control%layoutnumber,dubuf)
            call estimate_mtln_memory(this%mtln_parsed, this%sgg%alloc, wireBytes)
            call check_memory_budget(wireBytes, 'before MTLN wire initialization')
            call InitWires_mtln(this%sgg,Ex,Ey,Ez,&
                                this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz,&
                                this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz,&
                                this%eps0, this%mu0, this%mtln_parsed,this%thereAre%MTLNbundles, dtcritico)
         end if
#endif
         if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition')) then
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            write(dubuf,*) 'Init Holland Wires...';  call print11(this%control%layoutnumber,dubuf)
            call estimate_holland_wires_memory(this%sgg, wireBytes)
            call check_memory_budget(wireBytes, 'before Holland wire initialization')
            call InitWires(this%sgg,this%media%sggMiNo,this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz,this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz, & 
                           this%thereAre%Wires, Ex,Ey,Ez,Hx,Hy,Hz,Idxe,Idye,Idze,Idxh,Idyh,Idzh, &
                           this%g%g2,this%sinPML_fullsize, this%fullsize,dtcritico,this%eps0,this%mu0,this%control)
            l_auxinput=this%thereAre%Wires
            l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Holland/transition wires';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Holland/transition wires found';  call print11(this%control%layoutnumber,dubuf)
            end if
         end if

#ifdef CompileWithBerengerWires
         if (trim(adjustl(this%control%wiresflavor))=='berenger') then

#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            write(dubuf,*) 'Init Multi-Wires...';  call print11(this%control%layoutnumber,dubuf)
            call InitWires_Berenger(&
               this%sgg,this%media%sggMiNo,this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz,this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz,this%control%layoutnumber,this%control%num_procs,this%thereAre%Wires,this%control%resume,this%control%makeholes, &
               this%control%isolategroupgroups,this%control%mtlnberenger,this%control%mindistwires, &
               this%control%groundwires,this%control%taparrabos,Ex,Ey,Ez, &
               Idxe,Idye,Idze,Idxh,Idyh,Idzh,this%control%inductance_model,this%g%g2,this%sinPML_fullsize,this%fullsize,dtcritico,this%eps0,this%mu0,this%control%verbose)
         l_auxinput= this%thereAre%Wires
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Multi-wires';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Multi-wires found';  call print11(this%control%layoutnumber,dubuf)
            end if
         end if
#endif
#ifdef CompileWithSlantedWires
         if((trim(adjustl(this%control%wiresflavor))=='slanted').or.(trim(adjustl(this%control%wiresflavor))=='semistructured')) then

#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            write(dubuf,*) 'Init Slanted Wires...';  call print11(this%control%layoutnumber,dubuf)
            if ((trim(adjustl(this%control%wiresflavor))=='semistructured')) then
               write(dubuf,*) '...',this%control%precisionValue;  call print11(this%control%layoutnumber,dubuf)
               call estructura_slanted(this%sgg,this%control%precisionValue)
            else
               continue
            end if
            call InitWires_Slanted(this%sgg, this%control%layoutnumber,this%control%num_procs, Ex, Ey, Ez,   & 
                                    Idxe, Idye, Idze, Idxh, Idyh, Idzh,   &
                                    this%media%sggMiNo,                              &
                                    this%media%sggMiEx, this%media%sggMiEy, this%media%sggMiEz,            &
                                    this%media%sggMiHx, this%media%sggMiHy, this%media%sggMiHz,            &
                                    this%thereAre%Wires, this%control%resume,               &
                                    this%control%mindistwires, this%control%groundwires,this%control%noSlantedcrecepelo ,     &
                                    this%control%inductance_model, this%control%inductance_order,   &
                                    this%g%g2, this%sinPML_fullsize, dtcritico,this%eps0,this%mu0,this%control%verbose)
            l_auxinput=this%thereAre%Wires
            l_auxoutput=l_auxinput
            !check for MUR1 nodes sgg 230124
            call init_murABC_slanted(this%sgg,this%sinPML_fullsize,this%eps0,this%mu0)
            !!!!!!
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Slanted wires';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Slanted wires found';  call print11(this%control%layoutnumber,dubuf)
            end if
         end if
#endif
#ifdef CompileWithMPI
         !!!synchronizes the critical dt
         newdtcritico = 0.0_RKIND_TIME
         call MPI_AllReduce(dtcritico, newdtcritico, 1_4, REALSIZE_TIME, MPI_MIN, SUBCOMM_MPI, ierr)
         dtcritico=newdtcritico
#endif
         if (this%sgg%dt <= dtcritico) then
            write(buff,'(a,e10.2e3)')  'deltat for stability OK: ',dtcritico
            if ((this%control%layoutnumber==0).and.this%control%verbose) call log_msg(LOG_INFO, 'SOLVER', buff)
         else
            if (.not.(this%control%resume.and.this%control%permitscaling)) then !do not abort, only warn if permittivity scaling
               if (trim(adjustl(this%control%wiresflavor))=='mtln') then
                  write(buff,'(a,e10.2e3)')  'Possibly UNSTABLE dt, make dt < ',dtcritico
               else
                  write(buff,'(a,e10.2e3)')  'Possibly UNSTABLE dt, decrease wire radius, number of parallel WIREs, use -stableradholland or make dt < ',dtcritico
               end if
               if (this%control%layoutnumber==0) call log_msg(LOG_ERROR, 'SOLVER', buff)
            else
               write(buff,'(a,e10.2e3)')  'Resume and Pscaling with wires. Possibly UNSTABLE dt, decrease wire radius, number of parallel WIREs: dt is over ',dtcritico
               if (this%control%layoutnumber==0) call log_msg(LOG_WARN, 'SOLVER', buff)
            end if
         end if
      !!!
!!

      end subroutine initializeWires

      subroutine initializeAnisotropic()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
         integer :: rank
#endif
      
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init Anisotropic...';  call print11(this%control%layoutnumber,dubuf)
         call InitAnisotropic(this%sgg,this%media,this%thereAre%Anisotropic,this%thereAre%ThinSlot,this%eps0,this%mu0)
         l_auxinput=this%thereAre%Anisotropic.or.this%thereAre%ThinSlot
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_COMM_RANK(SUBCOMM_MPI, rank, ierr)
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif   
         if (l_auxoutput) then
               write (dubuf,*) '----> there are Structured anisotropic elements';  call print11(this%control%layoutnumber,dubuf)
         else
               write(dubuf,*) '----> no Structured anisotropic elements found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializeAnisotropic

      subroutine initializeSGBC()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput
         integer(kind=8) :: sgbcBytes
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

         if (this%control%sgbc)  then
#ifdef CompileWithMPI
              call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
               write(dubuf,*) 'Init Multi sgbc...';  call print11(this%control%layoutnumber,dubuf)
#ifndef CompileWithStochastic
               call estimate_sgbc_memory(this%sgg, this%media, .true., this%control%sgbccrank, &
                                         this%control%sgbcFreq, this%control%sgbcresol, &
                                         this%control%sgbcdepth, this%control%sgbcDispersive, &
                                         this%eps0, this%mu0, sgbcBytes)
               call check_memory_budget(sgbcBytes, 'before SGBC initialization')
#endif
               call Initsgbcs(this%sgg,this%media,Ex,Ey,Ez,Hx,Hy,Hz,IDxe,IDye,IDze,IDxh,IDyh,IDzh, &
                              this%control%layoutnumber,this%control%num_procs, this%g, this%thereAre%sgbcs,this%control%resume, &
                              this%control%sgbccrank,this%control%sgbcFreq,this%control%sgbcresol,this%control%sgbcdepth,this%control%sgbcDispersive, &
                              this%eps0,this%mu0,this%control%simu_devia,this%control%stochastic)

         l_auxinput= this%thereAre%sgbcs
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Structured sgbc elements';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Structured sgbc elements found';  call print11(this%control%layoutnumber,dubuf)
            end if
         end if
      end subroutine initializeSGBC
      
      subroutine initializeMultiports()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput

#ifdef CompileWithNIBC
         if (this%control%mibc)  then
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            write(dubuf,*) 'Init Multiports...';  call print11(this%control%layoutnumber,dubuf)
            call InitMultiports        (this%sgg,this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz,this%media%sggMiHx ,this%media%sggMiHy ,this%media%sggMiHz,this%control%layoutnumber,this%control%num_procs,this%thereAre%Multiports,this%control%resume, &
            Idxe,Idye,Idze,this%control%NOcompomur,this%control%ADE,this%control%cfl,this%eps0,this%mu0)
         l_auxinput= this%thereAre%Multiports
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Structured  multiport elements';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Structured multiport elements found';  call print11(this%control%layoutnumber,dubuf)
         end if
         end if
#endif
      end subroutine initializeMultiports

      subroutine initializeConformal()
         integer(kind=8) :: conformalBytes
#ifdef CompileWithMPI
         integer :: ierr
         call MPI_Barrier(SUBCOMM_MPI, ierr)
#endif
         call estimate_conformal_memory(this%sgg, conformalBytes)
         call check_memory_budget(conformalBytes, 'before conformal initialization')
         call initializeConformalFields(this)
#ifdef CompileWithMPI
         if (this%control%num_procs > 1) call initConformalHalo(this)
#endif
         ! call initializeConformalSurfaceStates(this)
      end subroutine initializeConformal

      subroutine initializeConformalElements()
         character(len=BUFSIZE) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithConformal
         if (input_conformal_flag) then
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI, ierr)
#endif
            write(dubuf,*) 'Init Conformal Elements ...'; call print11(this%control%layoutnumber,dubuf)
            call initialize_memory_FDTD_conf_fields(this%sgg,this%media%sggMiEx, &
               this%media%sggMiEy,this%media%sggMiEz,this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz, &
               Ex,Ey,Ez,Hx,Hy,Hz,this%control%layoutnumber,this%control%num_procs,this%control%verbose)
            l_auxinput = input_conformal_flag
            l_auxoutput = l_auxinput
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call MPI_AllReduce(l_auxinput,l_auxoutput,1_4,MPI_LOGICAL,MPI_LOR,MPI_COMM_WORLD,ierr)
#endif
            if (l_auxoutput) then
               write(dubuf,*) '----> there are conformal elements'; call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no conformal elements found'; call print11(this%control%layoutnumber,dubuf)
            end if
         end if
#endif
      end subroutine initializeConformalElements

      subroutine initializeEDispersives()
         character(len=bufsize) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init EDispersives...';  call print11(this%control%layoutnumber,dubuf)
         call InitEDispersives(this%sgg,this%media,this%thereAre%EDispersives,this%control%resume,this%g%g1,this%g%g2,ex,ey,ez)
         l_auxinput=this%thereAre%EDispersives
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
            if (l_auxoutput) then
               write (dubuf,*) '----> there are Structured Electric dispersive elements';  call print11(this%control%layoutnumber,dubuf)
            else
               write(dubuf,*) '----> no Structured Electric dispersive elements found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializeEDispersives

      subroutine initializeMDispersives()
         character(len=bufsize) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init MDispersives...';  call print11(this%control%layoutnumber,dubuf)
         call InitMDispersives(this%sgg,this%media,this%thereAre%MDispersives,this%control%resume,this%g%gm1,this%g%gm2,hx,hy,hz)
         l_auxinput=this%thereAre%MDispersives
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         if (l_auxoutput) then
             write (dubuf,*) '----> there are Structured Magnetic dispersive elements';  call print11(this%control%layoutnumber,dubuf)
         else
              write(dubuf,*) '----> no Structured Magnetic dispersive elements found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializeMDispersives

      subroutine initializePlanewave()
         character(len=bufsize) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init Multi Plane-Waves...';  call print11(this%control%layoutnumber,dubuf)
         call InitPlaneWave   (this%sgg,this%media,this%control%layoutnumber,this%control%num_procs,this%sinPML_fullsize,this%thereAre%PlaneWaveBoxes,this%control%resume,this%eps0,this%mu0)
         l_auxinput=this%thereAre%PlaneWaveBoxes
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         if (l_auxoutput) then
             write (dubuf,*) '----> there are Plane Wave';  call print11(this%control%layoutnumber,dubuf)
         else
              write(dubuf,*) '----> no Plane waves are found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializePlanewave

      subroutine initializeNodalSources()
         character(len=bufsize) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init Nodal Sources...';  call print11(this%control%layoutnumber,dubuf)
         call InitNodalSources(this%sgg,this%control%layoutnumber,this%sgg%NumNodalSources,this%sgg%NodalSource,this%sgg%Sweep,this%thereAre%NodalE,this%thereAre%NodalH)
         l_auxinput=this%thereAre%NodalH.or.this%thereAre%NodalE
         l_auxoutput=l_auxinput
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         if (l_auxoutput) then
             write (dubuf,*) '----> there are Structured Nodal sources';  call print11(this%control%layoutnumber,dubuf)
         else
              write(dubuf,*) '----> no Structured Nodal sources are found';  call print11(this%control%layoutnumber,dubuf)
         end if

      end subroutine initializeNodalSources

      subroutine initializeObservation()
         character(len=bufsize) :: dubuf
         logical :: l_auxinput, l_auxoutput
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         write(dubuf,*) 'Init Observation...';  call print11(this%control%layoutnumber,dubuf)
         call init_outputs(this%sgg, this%media, this%sinPML_fullsize, this%tag_numbers, this%bounds, &
                           this%control, this%thereAre%Observation, this%thereAre%wires, &
                           eps0_input=this%eps0, mu0_input=this%mu0, farFieldsExists=this%thereAre%FarFields)
         if (this%control%resume) call load_outputs_dft_state(this%control%resume_time)
         l_auxinput=this%thereAre%Observation.or.this%thereAre%FarFields
         l_auxoutput=l_auxinput

#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(l_auxinput, l_auxoutput, 1_4, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
         if (l_auxoutput) then
               write (dubuf,*) '----> there are observation requests';  call print11(this%control%layoutnumber,dubuf)
         else
               write(dubuf,*) '----> no observation requests are found';  call print11(this%control%layoutnumber,dubuf)
         end if
      end subroutine initializeObservation

#ifdef CompileWithMPI
      subroutine initializeMPI()
         character(len=bufsize) :: dubuf      
         integer(kind=4) :: ierr
         call configure_default_openmp_threads(this%control%num_procs)
         if (this%control%num_procs>1) then
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            write(dubuf,*) 'Init MPI MediaMatrix flush...';  call print11(this%control%layoutnumber,dubuf)
            call InitMPI(this%sgg%sweep,this%sgg%alloc)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call InitExtraFlushMPI(this %control%layoutnumber,this%sgg%sweep,this%sgg%alloc,this%sgg%med,this%sgg%nummedia,this%media%sggMiEz,this%media%sggMiHz)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call FlushMPI_H(this%sgg%alloc,this%control%layoutnumber,this%control%num_procs, this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call FlushMPI_E(this%sgg%alloc,this%control%layoutnumber,this%control%num_procs, this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)
         end if

!!!!!!!!!!!!!!!!!!!!!end of playing with fire 210815

      !MPI initialization
         if (this%control%num_procs>1) then
            write(dubuf,*) 'Init MPI Cray...';  call print11(this%control%layoutnumber,dubuf)
            call InitMPI_Cray(this%control%layoutnumber,this%control%num_procs,this%sgg%sweep,this%sgg%alloc, &
            this%sgg%Border%IsDownPeriodic,this%sgg%Border%IsUpPeriodic, &
            Ex,Ey,Ez,Hx,Hy,Hz)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)

         !this modifies the initwires stuff and must be called after initwires (typically at the end)
         !always call it even if there are NO WIRES!!! so it does not hang on terminal threads
            if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
               (trim(adjustl(this%control%wiresflavor))=='transition')) then 
               write(dubuf,*) 'Init MPI Holland Wires...';  call print11(this%control%layoutnumber,dubuf)
               call newInitWiresMPI(this%control%layoutnumber,this%thereAre%wires,this%control%num_procs,this%control%resume,this%sgg%sweep)
               call MPI_Barrier(SUBCOMM_MPI,ierr)
               write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)
            end if

#ifdef CompileWithBerengerWires
            if (trim(adjustl(this%control%wiresflavor))=='berenger') then
               write(dubuf,*) 'Init MPI Multi-Wires...';  call print11(this%control%layoutnumber,dubuf)
               call InitWiresMPI_Berenger(this%control%layoutnumber,this%thereAre%wires,this%control%num_procs,this%control%resume,this%sgg%sweep)
               call MPI_Barrier(SUBCOMM_MPI,ierr)
               write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)
            end if
#endif
         !always call it to force the extra flushes in case of anisotropic or multiport materials
            write(dubuf,*) 'Init Extra Flush MPI...';  call print11(this%control%layoutnumber,dubuf)
            call InitExtraFlushMPI_Cray(this%control%layoutnumber,this%sgg%sweep,this%sgg%alloc,this%sgg%Med,this%sgg%NumMedia,this%media%sggMiez,this%media%sggMiHz, &
            Ex,Ey,Ez,Hx,Hy,Hz,this%thereAre%MURBorders)
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            write(dubuf,*) '[OK]';  call print11(this%control%layoutnumber,dubuf)
         end if

      
      !must be called now in case the MPI has changed the connectivity info
         if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition')) then
            call ReportWireJunctions(this%control%layoutnumber,this%control%num_procs,this%thereAre%wires,this%sgg%Sweep(IHZ)%ZI, this%sgg%Sweep(IHZ)%ZE,this%control%groundwires,this%control%strictOLD,this%control%verbose)
         end if

#ifdef CompileWithBerengerWires
      if (trim(adjustl(this%control%wiresflavor))=='berenger') then
               call ReportWireJunctionsBerenger(this%control%layoutnumber,this%control%num_procs,this%thereAre%wires,this%sgg%Sweep(IHZ)%ZI, this%sgg%Sweep(IHZ)%ZE,this%control%groundwires,this%control%strictOLD,this%control%verbose)
                  !dama did not have the equivalent 050416
      end if
#endif
#ifdef CompileWithSlantedWires
      if ((trim(adjustl(this%control%wiresflavor))=='slanted').or.(trim(adjustl(this%control%wiresflavor))=='semistructured')) then
         continue
      end if
#endif
      
      end subroutine initializeMPI
#endif

#ifdef CompileWithMPI
      subroutine flushMPIdata()
         integer(kind=4) :: ierr
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         !!Flush all the MPI data (needed a initial flush for correct resuming)
         if (this%control%num_procs>1) then
            call MPI_Barrier(SUBCOMM_MPI,ierr)
            call   FlushMPI_H_Cray
         end if
         if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition')) then
            if ((this%control%num_procs>1).and.(this%thereAre%wires))   then
               call newFlushWiresMPI(this%control%layoutnumber,this%control%num_procs)
            end if
#ifdef CompileWithStochastic
            if (this%control%stochastic) then
               call syncstoch_mpi_wires(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
            end if
#endif
         end if

#ifdef CompileWithBerengerWires
         if (trim(adjustl(this%control%wiresflavor))=='berenger') then
            if ((this%control%num_procs>1).and.(this%thereAre%wires))   call FlushWiresMPI_Berenger(this%control%layoutnumber,this%control%num_procs)
         end if
#endif
      end subroutine flushMPIdata
#endif

      subroutine printSimulationStart()
         character(len=bufsize) :: dubuf
         type(time_t) :: time_out2
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         if (this%control%resume) then
            write(dubuf,*)'END PREPROCESSING. RESUMING simulation from n=',this%n
            call print11(this%control%layoutnumber,dubuf)
            write(dubuf,*) SEPARADOR//separador//separador
            call print11(this%control%layoutnumber,dubuf)
         else
            write(dubuf,*)'END PREPROCESSING. STARTING simulation.'
            call print11(this%control%layoutnumber,dubuf)
            write(dubuf,*) SEPARADOR//separador//separador
            call print11(this%control%layoutnumber,dubuf)
#ifdef CompileWithMPI
            call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
            call get_secnds (time_out2)
            write(dubuf,*)  'Start Date/time ', time_out2%fecha(7: 8),'/',&
               &time_out2%fecha(5: 6),'   ',time_out2%hora(1: 2), ':',&
               &time_out2%hora(3: 4),':',time_out2%hora(5: 6)
            call print11(this%control%layoutnumber,dubuf)
            write(dubuf,*) SEPARADOR//separador//separador
            call print11(this%control%layoutnumber,dubuf)
         end if  
      end subroutine printSimulationStart

      subroutine fillMtag(sgg,sggMiEx, sggMiEy, sggMiEz, sggMiHx, sggMiHy, sggMiHz,sggMtag, b, tag_numbers)

         !------------------------>
         type(SGGFDTDINFO_t), intent(in) :: sgg
         type(bounds_t), intent(in) :: b
         integer(kind = IKINDMTAG), dimension(0 : b%sggMiHx%NX-1 , 0 : b%sggMiHy%NY-1 , 0 : b%sggMiHz%NZ-1)  , intent(inout) :: sggMtag
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiHx%NX-1 , 0 : b%sggMiHx%NY-1 , 0 : b%sggMiHx%NZ-1)  , intent(in) :: sggMiHx
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiHy%NX-1 , 0 : b%sggMiHy%NY-1 , 0 : b%sggMiHy%NZ-1)  , intent(in) :: sggMiHy
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiHz%NX-1 , 0 : b%sggMiHz%NY-1 , 0 : b%sggMiHz%NZ-1)  , intent(in) :: sggMiHz
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiEx%NX-1 , 0 : b%sggMiEx%NY-1 , 0 : b%sggMiEx%NZ-1)  , intent(in) :: sggMiEx
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiEy%NX-1 , 0 : b%sggMiEy%NY-1 , 0 : b%sggMiEy%NZ-1)  , intent(in) :: sggMiEy
         integer(kind = INTEGERSIZEOFMEDIAMATRICES), dimension(0 : b%sggMiEz%NX-1 , 0 : b%sggMiEz%NY-1 , 0 : b%sggMiEz%NZ-1)  , intent(in) :: sggMiEz
         type(taglist_t) :: tag_numbers
         !------------------------> Local variables
         integer(kind = 4) :: i, j, k
         integer(kind = INTEGERSIZEOFMEDIAMATRICES) :: medium1,medium2,medium3,medium4,medium5
         logical  :: mediois1,mediois2,mediois3,mediois4
         integer, dimension(3) :: lbx, lby, lbz
         lbx = lbound(tag_numbers%face%x)
         lby = lbound(tag_numbers%face%y)   
         lbz = lbound(tag_numbers%face%z)

         mediois3=.true.; mediois4=.true.
#ifdef CompileWithOpenMP
!$OMP  PARALLEL do  DEFAULT(SHARED) private (i,j,k,medium1,medium2,medium3,medium4,medium5,mediois1,mediois2,mediois3,mediois4)
#endif
         do k=1,b%sweepHx%NZ
            do j=1,b%sweepHx%NY
               do i=1,b%sweepHx%NX
                  medium1 =sggMiEy(i,j,k)
                  medium2 =sggMiEy(i,j,k+1)
                  medium3 =sggMiEz(i,j,k)
                  medium4 =sggMiEz(i,j+1,k)
                  medium5 =sggMiHx(i,j,k)
                  mediois1= (medium5==1).and.(medium1/=1).and.(medium2/=1).and.(medium3==1).and.(medium4==1)
                  mediois2= (medium5==1).and.(medium3/=1).and.(medium4/=1).and.(medium1==1).and.(medium2==1)
                  mediois3= .true. !.not.((medio5==1).and.(((sggMiHx(i-1,j,k)/=1).or.(sggMiHx(i+1,j,k)/=1)))) !this condition does not really detect one-cell slants that, being slots, are couplings of a small hole only in the worst case
                  if ((mediois1.or.mediois2).and.(mediois3))  then
                      !it only does it with vacuum cells because in particular the same sgbc medium with different orientations has different medium indices and it would activate it wrongly if I did it for all media
                      tag_numbers%face%x(i+lbx(1)-1,j+lbx(2)-1,k+lbx(3)-1)=-ibset(iabs(tag_numbers%face%x(i+lbx(1)-1,j+lbx(2)-1,k+lbx(3)-1)),3) 
                      !careful, do not change: it interacts with observation tags 141020 !151020 for mapvtk purposes the sign matters
                  end if
               end do
            end do
         end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
!$OMP  PARALLEL do  DEFAULT(SHARED) private (i,j,k,medium1,medium2,medium3,medium4,medium5,mediois1,mediois2,mediois3,mediois4)
#endif
         do k=1,b%sweepHy%NZ
            do j=1,b%sweepHy%NY
               do i=1,b%sweepHy%NX
                  medium1 =sggMiEz(i,j,k)
                  medium2 =sggMiEz(i+1,j,k)
                  medium3 =sggMiEx(i,j,k)
                  medium4 =sggMiEx(i,j,k+1)
                  medium5 =sggMiHy(i,j,k)
                  mediois1= (medium5==1).and.(medium1/=1).and.(medium2/=1).and.(medium3==1).and.(medium4==1)
                  mediois2= (medium5==1).and.(medium3/=1).and.(medium4/=1).and.(medium1==1).and.(medium2==1)
                  mediois3= .true. !.not.((medio5==1).and.(((sggMiHy(i,j-1,k)/=1).or.(sggMiHy(i,j+1,k)/=1))))
                  if ((mediois1.or.mediois2).and.(mediois3))  then
                     tag_numbers%face%y(i+lby(1)-1,j+lby(2)-1,k+lby(3)-1)=-ibset(iabs(tag_numbers%face%y(i+lby(1)-1,j+lby(2)-1,k+lby(3)-1)),4) 
                  end if
               end do
            end do
         end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
!$OMP  PARALLEL do  DEFAULT(SHARED) private (i,j,k,medium1,medium2,medium3,medium4,medium5,mediois1,mediois2,mediois3,mediois4)
#endif
         do k=1,b%sweepHz%NZ
            do j=1,b%sweepHz%NY
               do i=1,b%sweepHz%NX
                  medium1 =sggMiEx(i,j,k)
                  medium2 =sggMiEx(i,j+1,k)
                  medium3 =sggMiEy(i,j,k)
                  medium4 =sggMiEy(i+1,j,k)
                  medium5 =sggMiHz(i,j,k)
                  mediois1= (medium5==1).and.(medium1/=1).and.(medium2/=1).and.(medium3==1).and.(medium4==1)
                  mediois2= (medium5==1).and.(medium3/=1).and.(medium4/=1).and.(medium1==1).and.(medium2==1)
                  mediois3= .true. !.not.((medio5==1).and.(((sggMiHz(i,j,k-1)/=1).or.(sggMiHz(i,j,k+1)/=1))))
                  if ((mediois1.or.mediois2).and.(mediois3))  then
                     tag_numbers%face%z(i+lbz(1)-1,j+lbz(2)-1,k+lbz(3)-1)=-ibset(iabs(tag_numbers%face%z(i+lbz(1)-1,j+lbz(2)-1,k+lbz(3)-1)),5) 
                  end if
               end do
            end do
         end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif
         return
      end subroutine fillMtag

      subroutine crea_timevector(sgg,lastexecutedtimestep,finaltimestep,lastexecutedtime)
         integer(kind=4) :: lastexecutedtimestep,finaltimestep,i
         real(kind=RKIND_TIME) :: lastexecutedtime
         type(SGGFDTDINFO_t), intent(inout) :: sgg
         allocate (sgg%time(lastexecutedtimestep:finaltimestep+2))
         sgg%time(lastexecutedtimestep)=lastexecutedtime
         do i=lastexecutedtimestep+1,finaltimestep+2
               sgg%time(i)=sgg%time(i-1)+sgg%dt !equally spaced by default !later prescale modifies them
         end do
         return
      end subroutine

   end subroutine solver_init

   subroutine solver_run(this)
      class(solver_t) :: this

      real(kind=rkind), pointer, dimension (:,:,:) :: Ex, Ey, Ez, Hx, Hy, Hz
      real(kind=rkind), pointer, dimension (:) :: Idxe, Idye, Idze, Idxh, Idyh, Idzh, dxe, dye, dze, dxh, dyh, dzh

      type(fields_reference_t) :: fieldReference

      logical :: call_timing, flushFF
      integer :: i
      real(kind=rkind) :: pscale_alpha
      character(len=bufsize) :: dubuf
#ifdef CompileWithConformal
#ifdef CompileWithMPI
      call this%init_MPIConformalProbes()
#endif
#endif
#ifdef CompileWithMPI
      integer(kind=4) :: ierr
#endif
#ifdef CompileWithProfiling
      call nvtxStartRange("Antes del bucle N")
#endif

      this%still_planewave_time=.true. !initialization of the variable
      flushFF = .false.
      pscale_alpha=1.0 !entered with 1.0

      Ex => this%Ex; Ey => this%Ey; Ez => this%Ez
      Hx => this%Hx; Hy => this%Hy; Hz => this%Hz

      Idxe => this%Idxe; Idye => this%Idye; Idze => this%Idze
      Idxh => this%Idxh; Idyh => this%Idyh; Idzh => this%Idzh

      dxe => this%dxe; dye => this%dye; dze => this%dze
      dxh => this%dxh; dyh => this%dyh; dzh => this%dzh

      fieldReference%E%x => this%Ex
      fieldReference%E%y => this%Ey
      fieldReference%E%z => this%Ez

      fieldReference%E%deltax => this%dxe
      fieldReference%E%deltay => this%dye
      fieldReference%E%deltaz => this%dze

      fieldReference%H%x => this%Hx
      fieldReference%H%y => this%Hy
      fieldReference%H%z => this%Hz

      fieldReference%H%deltax => this%dxh
      fieldReference%H%deltay => this%dyh
      fieldReference%H%deltaz => this%dzh

      ciclo_temporal :  do while (this%n <= this%control%finaltimestep)
         call set_log_step(this%n)
         call this%step()
         call updateAndFlush()

         ! n and n_info are identical on every rank (n_info is set through a global
         ! reduction inside Timing), so no reduction or barrier is needed here.
         if(this%n >= this%n_info) then
             call_timing=.true.
         else
             call_timing=.false.
         end if
         
          if (call_timing) then
             call Timing(this%sgg, this%bounds, this%n, this%n_info, this%control%layoutnumber, &
                         this%control%num_procs, this%control%maxCPUtime, this%control%flushsecondsFields, &
                         this%control%flushsecondsData, this%initialtimestep, this%control%finaltimestep, &
                         this%perform, this%parar, .false., Ex, Ey, Ez, this%everflushed, &
                         this%control%nInputRoot, this%control%maxSourceValue, this%control%opcionestotales, &
                         this%control%simu_devia, this%control%dontwritevtk, this%control%permitscaling)

             if (.not. this%parar) then
                if (this%perform%flushFIELDS) then
                   call performFlushField()
                end if

                if (this%perform%isFlush()) then
                   flushFF=this%perform%postprocess
                   if (this%thereAre%FarFields .and. flushFF) then
                      write(dubuf, '(a, i9)') 'INIT OBSERVATION DATA FLUSHING and Near-to-Far field n= ', this%n
                   else
                      write(dubuf, '(a, i9)') 'INIT OBSERVATION DATA FLUSHING n= ', this%n
                   end if
                   if (this%control%layoutnumber == 0) call log_msg(LOG_INFO, 'SOLVER', dubuf)
                   if (this%thereAre%Observation) then
                      call flush_outputs(this%sgg%time, this%n, this%control, fieldReference, this%bounds, flushFF, .TRUE.)
                   end if
                end if

                if (this%control%singlefilewrite .and. this%perform%unpackFlag) call singleUnpack()
                if ((this%control%singlefilewrite .and. this%perform%unpackFlag) .or. this%perform%isFlush()) then
                   write(dubuf, '(a, i9)') 'Continuing simulation at n= ', this%n
                   if (this%control%layoutnumber == 0) call log_msg(LOG_INFO, 'SOLVER', dubuf)
                end if

             end if
          end if
              
         this%control%fatalerror=.false.
         if (this%parar) then
             this%control%fatalerror=.true.
             exit ciclo_temporal
         end if
#ifdef CompileWithPrescale
         if (this%control%permitscaling) then
#ifndef miguelPscaleStandAlone
            if ((this%sgg%time(this%n)>=this%EpsMuTimeScale_input_parameters%tini).and.&
                &(this%sgg%time(this%n)<=this%EpsMuTimeScale_input_parameters%tend)) then
#endif
             call updateconstants(this%sgg,this%n,this%thereare,this%g, & 
                               Idxe,Idye,Idze,Idxh,Idyh,Idzh, &  !needed by  CPML to be updated
                               this%control%sgbc,this%control%mibc,input_conformal_flag, &
                               this%control%wiresflavor, this%control%wirecrank, this%control%fieldtotl,&
                               this%control%sgbcDispersive,this%control%finaltimestep, &
                               this%eps0,this%mu0, &
                               this%control%simu_devia, &
                               this%EpsMuTimeScale_input_parameters,pscale_alpha,this%still_planewave_time &
#ifdef CompileWithMPI
                               ,this%control%layoutnumber,this%control%num_procs &
#endif
                               ,this%control%stochastic,this%control%verbose)
#ifndef miguelPscaleStandAlone
         end if
#endif
      end if
#endif
         this%n=this%n+1 !increase iteration
      end do ciclo_temporal ! End of the time-stepping loop
      call set_log_step(-1_4)
contains

#ifdef CompileWithMPI
      subroutine syncroniceFlushFlags(performFlags, integerError)
         type(perform_t), intent(inout) :: performFlags
         integer, intent(inout) :: integerError
         logical :: logicalAux
         logicalAux=performFlags%flushVTK
         call MPI_AllReduce(logicalAux, performFlags%flushVTK, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, integerError)
         logicalAux=performFlags%flushXdmf
         call MPI_AllReduce(logicalAux, performFlags%flushXdmf, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, integerError)
         logicalAux=performFlags%flushDATA
         call MPI_AllReduce(logicalAux, performFlags%flushDATA, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, integerError)
         logicalAux=performFlags%flushFIELDS
         call MPI_AllReduce(logicalAux, performFlags%flushFIELDS, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, integerError)
         logicalAux=performFlags%postprocess
         call MPI_AllReduce(logicalAux, performFlags%postprocess, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, integerError)
      end subroutine syncroniceFlushFlags
#endif

      subroutine performFlushField()
         integer(kind=8) :: clockStart, clockEnd, clockRate
         real(kind=8) :: elapsedSeconds
         ! Only the root rank reports: every rank runs the flush, but the console would repeat the banner
         if (this%control%layoutnumber == 0) then
            write(dubuf,*)  SEPARADOR,trim(adjustl(this%control%nInputRoot)),SEPARADOR
            call printMessage(this%control%layoutnumber,dubuf)
            write(dubuf,*)  'INIT FLUSHING OF RESTARTING FIELDS n=',this%n
            call printMessage(this%control%layoutnumber,dubuf)
         end if
         call system_clock(clockStart, clockRate)

         call flush_and_save_resume(this%sgg, this%bounds, this%control%layoutnumber, this%control%num_procs, this%control%nInputRoot, this%control%nresumeable2, this%thereare, this%n,this%eps0,this%mu0, this%everflushed,  &
         Ex, Ey, Ez, Hx, Hy, Hz,this%control%wiresflavor,this%control%simu_devia,this%control%stochastic)
         call save_outputs_dft_state(this%sgg%time(this%n))
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif
         call system_clock(clockEnd)
         if (this%control%layoutnumber == 0) then
            elapsedSeconds = real(clockEnd - clockStart, kind=8) / real(clockRate, kind=8)
            write(dubuf,'(a,i0,a,f0.3,a)') 'DONE FLUSHING OF RESTARTING FIELDS n=',this%n, ' (elapsed ', elapsedSeconds, ' s)'
            call printMessageWithSeparator(this%control%layoutnumber, dubuf)
         end if

      end subroutine performFlushField

      subroutine updateAndFlush()
         if (this%n > 0 .and. mod(this%n, outputFlushSteps_g) == 0) then
            if (this%thereAre%Observation) then
               call flush_outputs(this%sgg%time, this%n, this%control, fieldReference, this%bounds, .FALSE., &
                                  mod(this%n, SMALL_PROBE_BUFFER_SIZE) == 0)
            end if
#ifdef CompileWithMPI
            ! Without observations on any rank there is nothing to synchronize.
            if (this%control%num_procs > 1 .and. this%anyObservation) call MPI_Barrier(SUBCOMM_MPI, ierr)
#endif
         end if
         if (this%thereAre%Observation) then
            call update_outputs(this%control, this%sgg%time(this%n), this%n, fieldReference, this%sgg)
         end if
      end subroutine

      subroutine singleUnpack()
         character(len=BUFSIZE) :: dubuf
         logical :: somethingdone, newsomethingdone
         real(kind=RKIND_TIME) :: at
#ifdef CompileWithMPI
         integer(kind=4) :: ierr
#endif
         write(dubuf,'(a,i9)')  ' Unpacking .bin files and prostprocessing them at n= ',this%n
         call printMessageWithSeparator(this%control%layoutnumber, dubuf)

         somethingdone=.false.
         if (this%control%singlefilewrite.and.this%perform%unpackFlag) then
            at=this%n*this%sgg%dt
         end if
#ifdef CompileWithMPI
         call MPI_Barrier(SUBCOMM_MPI,ierr)
         call MPI_AllReduce(somethingdone, newsomethingdone, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, ierr)
         somethingdone=newsomethingdone
#endif
         write(dubuf,'(a,i9)')  ' Done Unpacking .bin files and prostprocessing them at n= ',this%n
         call printMessageWithSeparator(this%control%layoutnumber, dubuf)

      end subroutine singleUnpack


   end subroutine solver_run



   subroutine step(this)
      class(solver_t) :: this

      logical :: planewave_switched_off = .false., thereareplanewave

#ifdef CompileWithMPI
      integer(kind=4) :: ierr
#endif

      call flushPlanewaveOff(planewave_switched_off, this%still_planewave_time, thereareplanewave)
      call this%AdvanceAnisotropicE()
      call this%advanceE()
      call this%advanceConformalE()
#ifdef CompileWithConformal
      if (this%control%input_conformal_flag) call conformal_advance_E()
#endif

      call this%advanceWiresE()
#ifdef CompileWithMTLN
       if (this%mtlnObservationInitialized) call UpdateMTLNObservation(this%n)
#endif
      call this%advancePMLE()
#ifdef CompileWithNIBC
      if (this%thereAre%Multiports.and.(this%control%mibc)) call AdvanceMultiportE(this%sgg%alloc, this%Ex, this%Ey, this%Ez)
#endif
      call this%AdvancesgbcE()
      call this%advanceLumpedE()
      call this%advanceEDispersiveE()
      call this%advancePlaneWaveE()
      call this%advanceNodalE()

#ifdef CompileWithMPI
      ! No global barrier: the halo exchange only involves neighbours and waits on its own requests.
      if (this%control%num_procs>1) then
         call FlushMPI_E_Cray
      end if
#endif

      call this%advanceAnisotropicH()
      call this%advanceH()
      call this%advanceConformalH()
      call this%advancePMLbodyH()
      call this%AdvanceMagneticCPML()
      call this%MinusCloneMagneticPMC()
      call this%CloneMagneticPeriodic()
#ifdef CompileWithConformal
      if (this%control%input_conformal_flag) call conformal_advance_H()
#endif
      call this%AdvancesgbcH()
      call this%AdvanceMDispersiveH()
#ifdef CompileWithNIBC
      if (this%thereAre%Multiports .and.(this%control%mibc))  &
         call AdvanceMultiportH (this%sgg%alloc,this%Hx,this%Hy,this%Hz, & 
                                 this%Ex,this%Ey,this%Ez,& 
                                 this%Idxe,this%Idye,this%Idze, & 
                                 this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz, & 
                                 this%g%gm2,this%sgg%nummedia,this%control%conformalskin)
#endif
      call this%advancePlaneWaveH()
      call this%advanceNodalH()
      call this%advanceWiresH()
      call this%MinusCloneMagneticPMC()
      call this%CloneMagneticPeriodic()

#ifdef CompileWithMPI
      !!Flush all the MPI (this was right at the beginning of the time loop saying it was needed for correct resuming)
      !I moved it here on 16/10/2012 because the farfield needs to have the correct magnetic fields
      !and I suspect the current Block too, going by the following comment
      !I include an initial flush before entering the loop so that resuming is correct
      ! No global barrier: the halo exchange only involves neighbours and waits on its own requests.
      if (this%control%num_procs>1) then
         call FlushMPI_H_Cray
         call flushConformalHalo(this)
      end if
      if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition')) then
         if ((this%control%num_procs>1).and.(this%thereAre%wires)) call newFlushWiresMPI(this%control%layoutnumber,this%control%num_procs)
#ifdef CompileWithStochastic
         if (this%control%stochastic) call syncstoch_mpi_wires(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
#endif
      end if
#ifdef CompileWithBerengerWires
      if (trim(adjustl(this%control%wiresflavor))=='berenger') then
         if ((this%control%num_procs>1).and.(this%thereAre%wires))   call FlushWiresMPI_Berenger(this%control%layoutnumber,this%control%num_procs)
      end if
#endif
#endif

!!!I do not know if the wires - sgbcs sync order matters 150519
#ifdef CompileWithMPI
#ifdef CompileWithStochastic
         if (this%control%stochastic) call syncstoch_mpi_sgbcs(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
#endif    
#endif

#ifdef CompileWithMPI
#ifdef CompileWithStochastic
         if (this%control%stochastic) call syncstoch_mpi_lumped(this%control%simu_devia,this%control%layoutnumber,this%control%num_procs)
#endif    
#endif 
      call this%advanceMagneticMUR()
contains

   subroutine flushPlanewaveOff(pw_switched_off, pw_still_time, pw_thereAre)
      logical, intent(inout) :: pw_switched_off, pw_still_time, pw_thereAre
      logical :: pw_still_time_aux, pw_thereAre_aux
      integer(kind=4) :: ierr
      character(len=bufsize) :: dubuf
      if (.not.pw_switched_off) then
         pw_still_time = pw_still_time.and.this%thereAre%PlaneWaveBoxes
         pw_thereAre = this%thereAre%PlaneWaveBoxes
#ifdef CompileWithMPI
         if (this%control%num_procs>1) then
            pw_still_time_aux = pw_still_time
            call MPI_AllReduce(pw_still_time_aux, pw_still_time, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, ierr)
            pw_thereAre_aux = pw_thereAre
            call MPI_AllReduce(pw_thereAre_aux, pw_thereAre, 1_4, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, ierr)
         end if
#endif
         if (.not.pw_still_time)  then
            pw_switched_off=.true.
            write(dubuf,*) 'Switching plane-wave off at n=', this%n
            if (pw_thereAre) call print11(this%control%layoutnumber,dubuf)
         end if
      end if
   end subroutine 


!       !PML E-field advancing (IT IS IMPORTANT TO FIRST call THE PML ADVANCING ROUTINES, SINCE THE DISPERSIVE
!       !ROUTINES INJECT THE POLARIZATION CURRENTS EVERYWHERE (PML INCLUDED)
!       !SO THAT DISPERSIVE MATERIALS CAN ALSO BE TRUNCATED BY CPML)
   end subroutine step

#ifdef CompileWithMPI
   subroutine init_MPIConformalProbes(this)
      class(solver_t) :: this
      integer(kind=4) :: group_conformalprobes_dummy, ierr
!!!!sgg250424 niapa so that conformal mpi probes work
!all must create the mpi subcommunicator only once
      if (input_conformal_flag) then
         SUBCOMM_MPI_conformal_probes=1   
         MPI_conformal_probes_root=this%control%layoutnumber
      else  
         SUBCOMM_MPI_conformal_probes=0 
         MPI_conformal_probes_root=-1
      end if
      call MPIinitSubcomm(this%control%layoutnumber,this%control%num_procs,SUBCOMM_MPI_conformal_probes,&
                           MPI_conformal_probes_root,group_conformalprobes_dummy)
      ! print *,'-----creating--->',this%control%layoutnumber,SIZE,SUBCOMM_MPI_conformal_probes,MPI_conformal_probes_root
      call MPI_BARRIER(SUBCOMM_MPI, ierr)
      !!!I do not do it but on exit I should later destroy the group call MPI_Group_free(output(ii)%item(i)%MPIgroupindex,ierr)
   end subroutine init_MPIConformalProbes
#endif

   subroutine advanceE(this)
      class(solver_t) :: this
#ifdef CompileWithProfiling
      call nvtxStartRange("Antes del bucle EX")
#endif
      call this%advanceEx(this%media%sggMiEx)
#ifdef CompileWithProfiling
      call nvtxEndRange

      call nvtxStartRange("Antes del bucle EY")
#endif
      call this%advanceEy(this%media%sggMiEy)
      
#ifdef CompileWithProfiling    
      call nvtxEndRange

      call nvtxStartRange("Antes del bucle EZ")
#endif
      call this%advanceEz(this%media%sggMiEz)
#ifdef CompileWithProfiling    
      call nvtxEndRange
#endif
   end subroutine

   subroutine advanceEx(this, sggMiEx)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiEx%NX-1,0:this%bounds%sggMiEx%NY-1,0:this%bounds%sggMiEx%NZ-1), intent(in) :: sggMiEx

      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ex
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hy
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hz
      real(kind=rkind), dimension(:), pointer :: Idyh
      real(kind=rkind), dimension(:), pointer :: Idzh

      real(kind=rkind) :: Idzhk, Idyhj
      integer(kind=4) :: i, j, k
      integer(kind=integersizeofmediamatrices) :: medium

      Ex(0:this%bounds%Ex%NX-1,0:this%bounds%Ex%NY-1,0:this%bounds%Ex%NZ-1) => this%Ex
      Hy(0:this%bounds%Hy%NX-1,0:this%bounds%Hy%NY-1,0:this%bounds%Hy%NZ-1) => this%Hy
      Hz(0:this%bounds%Hz%NX-1,0:this%bounds%Hz%NY-1,0:this%bounds%Hz%NZ-1) => this%Hz

      Idyh(0:this%bounds%dyh%NY-1) => this%Idyh
      Idzh(0:this%bounds%dzh%NZ-1) => this%Idzh

#ifdef CompileWithOpenMP
!$OMP  PARALLEL do DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idzhk,Idyhj) 
#endif
#ifdef CompileWithACC   
!$ACC parallel loop DEFAULT(present) collapse (2) private (i,j,k,medium,Idzhk,Idyhj)  copyin(Ex,sggMiEx,Hy,Hz,Idyh,Idzh,b,G1,G2) copyout(Ex) 
#endif
      do k=1,this%bounds%sweepEx%NZ
         do j=1,this%bounds%sweepEx%NY
            do i=1,this%bounds%sweepEx%NX
               Idzhk=Idzh(k)
               Idyhj=Idyh(j)
               medium =sggMiEx(i,j,k)
               Ex(i,j,k)=this%g%g1(medium)*Ex(i,j,k)+this%g%g2(medium)* &
               ((Hz(i,j,k)-Hz(i,j-1,k))*Idyhj-(Hy(i,j,k)-Hy(i,j,k-1))*Idzhk)
            end do
         end do
      end do
#ifdef CompileWithOpenMP   
!$OMP  END PARALLEL DO
#endif
   end subroutine advanceEx

   subroutine advanceEy(this,sggMiEy)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiEy%NX-1,0:this%bounds%sggMiEy%NY-1,0:this%bounds%sggMiEy%NZ-1), intent(in) :: sggMiEy

      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ey
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hz
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hx
      real(kind=rkind), dimension(:), pointer :: Idzh
      real(kind=rkind), dimension(:), pointer :: Idxh

      real(kind=rkind) :: Idzhk
      integer(kind=4) :: i, j, k
      integer(kind=integersizeofmediamatrices) :: medium

      Ey(0:this%bounds%Ey%NX-1,0:this%bounds%Ey%NY-1,0:this%bounds%Ey%NZ-1) => this%Ey
      Hz(0:this%bounds%Hz%NX-1,0:this%bounds%Hz%NY-1,0:this%bounds%Hz%NZ-1) => this%Hz
      Hx(0:this%bounds%Hx%NX-1,0:this%bounds%Hx%NY-1,0:this%bounds%Hx%NZ-1) => this%Hx

      Idzh(0:this%bounds%dzh%NZ-1) => this%Idzh
      Idxh(0:this%bounds%dxh%NX-1) => this%Idxh

#ifdef CompileWithOpenMP
!$OMP  PARALLEL do DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idzhk)  
#endif
#ifdef CompileWithACC   
!$ACC parallel loop  DEFAULT(present) collapse (2) private (i,j,k,medium,Idzhk)     copyin(Ey,sggMiEy,Hz,Hx,Idzh,Idxh,b,G1,G2) copyout(Ey) 
#endif
      do k=1,this%bounds%sweepEy%NZ
         do j=1,this%bounds%sweepEy%NY
            do i=1,this%bounds%sweepEy%NX
               Idzhk=Idzh(k)
               medium =sggMiEy(i,j,k)
               Ey(i,j,k)=this%g%g1(medium)*Ey(i,j,k)+this%g%g2(medium)*((Hx(i,j,k)-Hx(i,j,k-1))*Idzhk-(Hz(i,j,k)-Hz(i-1,j,k))*Idxh(i))
            end do
         end do
      end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif



      return
   end subroutine advanceEy

   subroutine advanceEz(this,sggMiEz)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiEz%NX-1,0:this%bounds%sggMiEz%NY-1,0:this%bounds%sggMiEz%NZ-1), intent(in) :: sggMiEz

      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ez
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hx
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hy
      real(kind=rkind), dimension(:), pointer :: Idyh
      real(kind=rkind), dimension(:), pointer :: Idxh
      !------------------------> Local variables
      real(kind = RKIND) :: Idyhj
      integer(kind = 4) :: i, j, k
      integer(kind = INTEGERSIZEOFMEDIAMATRICES) :: medium


      Ez(0:this%bounds%Ez%NX-1,0:this%bounds%Ez%NY-1,0:this%bounds%Ez%NZ-1) => this%Ez
      Hx(0:this%bounds%HX%NX-1,0:this%bounds%HX%NY-1,0:this%bounds%HX%NZ-1) => this%Hx
      Hy(0:this%bounds%Hy%NX-1,0:this%bounds%Hy%NY-1,0:this%bounds%Hy%NZ-1) => this%Hy

      Idyh(0:this%bounds%dyh%NY-1) => this%Idyh
      Idxh(0:this%bounds%dxh%NX-1) => this%Idxh

#ifdef CompileWithOpenMP
!$OMP  PARALLEL do  DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idyhj)    
#endif
#ifdef CompileWithACC   
!$ACC parallel loop   DEFAULT(present) collapse (2) private (i,j,k,medium,Idyhj)        copyin(Ez,sggMiEz,Hx,Hy,Idxh,Idyh,b,G1,G2) copyout(Ez) 
#endif
      do k=1,this%bounds%sweepEz%NZ
         do j=1,this%bounds%sweepEz%NY
            do i=1,this%bounds%sweepEz%NX
               Idyhj=Idyh(j)
               medium =sggMiEz(i,j,k)
               Ez(i,j,k)=this%g%g1(medium)*Ez(i,j,k)+this%g%g2(medium)*((Hy(i,j,k)-Hy(i-1,j,k))*Idxh(i)-(Hx(i,j,k)-Hx(i,j-1,k))*Idyhj)
            end do
         end do
      end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif
      return
   end subroutine advanceEz

   subroutine advanceH(this)
      class(solver_t) :: this
#ifdef CompileWithProfiling    
      call nvtxStartRange("Antes del bucle HX")
#endif
      call this%advanceHx(this%media%sggMiHx)
#ifdef CompileWithProfiling    
      call nvtxEndRange
      call nvtxStartRange("Antes del bucle HY")
#endif
      call this%advanceHy(this%media%sggMiHy)
#ifdef CompileWithProfiling    
      call nvtxEndRange
      call nvtxStartRange("Antes del bucle HZ")
#endif
      call this%advanceHz(this%media%sggMiHz)  
#ifdef CompileWithProfiling    
      call nvtxEndRange
#endif
   end subroutine advanceH

   subroutine advanceHx(this, sggMiHx)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiHx%NX-1,0:this%bounds%sggMiHx%NY-1,0:this%bounds%sggMiHx%NZ-1), intent(in) :: sggMiHx

      real(kind=rkind), dimension(:,:,:), pointer, contiguous  :: Hx
      real(kind=rkind), dimension(:,:,:), pointer, contiguous  :: Ey
      real(kind=rkind), dimension(:,:,:), pointer, contiguous  :: Ez
      real(kind=rkind), dimension(:), pointer:: IdyE
      real(kind=rkind), dimension(:), pointer:: IdzE
      real(kind=rkind) :: Idzek, Idyej
      integer(kind=4) :: i, j, k
      integer(kind=integersizeofmediamatrices) :: medium

      Hx(0:this%bounds%Hx%NX-1,0:this%bounds%Hx%NY-1,0:this%bounds%Hx%NZ-1) => this%Hx
      Ey(0:this%bounds%Ey%NX-1,0:this%bounds%Ey%NY-1,0:this%bounds%Ey%NZ-1) => this%Ey
      Ez(0:this%bounds%Ez%NX-1,0:this%bounds%Ez%NY-1,0:this%bounds%Ez%NZ-1) => this%Ez

      IdyE(0:this%bounds%dyE%NY-1) => this%IdyE
      IdzE(0:this%bounds%dzE%NZ-1) => this%IdzE


#ifdef CompileWithOpenMP
!$OMP  PARALLEL do  DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idzek,Idyej)     
#endif
#ifdef CompileWithACC   
!$ACC parallel loop  DEFAULT(present) collapse (2) private (i,j,k,medium,Idzek,Idyej)       copyin(Hx,sggMiHx,Ey,Ez,Idye,Idze,b,GM1,GM2) copyout(Hx) 
#endif
      do k=1,this%bounds%sweepHx%NZ
         do j=1,this%bounds%sweepHx%NY
            do i=1,this%bounds%sweepHx%NX
            Idzek=Idze(k)
            Idyej=Idye(j)
               medium =sggMiHx(i,j,k)
               Hx(i,j,k)=this%g%gm1(medium)*Hx(i,j,k)+this%g%gm2(medium)*((Ey(i,j,k+1)-Ey(i,j,k))*Idzek-(Ez(i,j+1,k)-Ez(i,j,k))*Idyej)
            end do
         end do
      end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif
      return
   end subroutine advanceHx

   subroutine advanceHy(this, sggMiHy)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiHy%NX-1,0:this%bounds%sggMiHy%NY-1,0:this%bounds%sggMiHy%NZ-1), intent(in) :: sggMiHy

      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hy
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ez
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ex
      real(kind=rkind), dimension(:), pointer :: IdzE
      real(kind=rkind), dimension(:), pointer :: IdxE
      real(kind=rkind) :: Idzek
      integer(kind=4) :: i, j, k
      integer(kind=integersizeofmediamatrices) :: medium

      Hy(0:this%bounds%Hy%NX-1,0:this%bounds%Hy%NY-1,0:this%bounds%Hy%NZ-1) => this%Hy
      Ez(0:this%bounds%Ez%NX-1,0:this%bounds%Ez%NY-1,0:this%bounds%Ez%NZ-1) => this%Ez
      Ex(0:this%bounds%Ex%NX-1,0:this%bounds%Ex%NY-1,0:this%bounds%Ex%NZ-1) => this%Ex

      IdzE(0:this%bounds%dzE%NZ-1) => this%IdzE
      IdxE(0:this%bounds%dxE%NX-1) => this%IdxE

#ifdef CompileWithOpenMP
!$OMP  PARALLEL do DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idzek)     
#endif
#ifdef CompileWithACC   
!$ACC parallel loop DEFAULT(present) collapse (2) private (i,j,k,medium,Idzek)         copyin(Hy,sggMiHy,Ez,Ex,Idze,Idxe,b,GM1,GM2) copyout(Hy) 
#endif
      do k=1,this%bounds%sweepHy%NZ
         do j=1,this%bounds%sweepHy%NY
            do i=1,this%bounds%sweepHy%NX
               Idzek=Idze(k)
               medium =sggMiHy(i,j,k)
               Hy(i,j,k)=this%g%gm1(medium)*Hy(i,j,k)+this%g%gm2(medium)*((Ez(i+1,j,k)-Ez(i,j,k))*Idxe(i)-(Ex(i,j,k+1)-Ex(i,j,k))*Idzek)
            end do
         end do
      end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif
      return
   end subroutine advanceHy

   subroutine advanceHz(this, sggMiHz)
      class(solver_t) :: this
      integer(kind=integersizeofmediamatrices), dimension(0:this%bounds%sggMiHz%NX-1,0:this%bounds%sggMiHz%NY-1,0:this%bounds%sggMiHz%NZ-1), intent(in) :: sggMiHz
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Hz
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ex
      real(kind=rkind), dimension(:,:,:), pointer, contiguous :: Ey
      real(kind=rkind), dimension(:), pointer :: IdyE
      real(kind=rkind), dimension(:), pointer :: IdxE

      real(kind = RKIND) :: Idyej
      integer(kind = 4) :: i, j, k
      integer(kind = INTEGERSIZEOFMEDIAMATRICES) :: medium
      Hz(0:this%bounds%Hz%NX-1,0:this%bounds%Hz%NY-1,0:this%bounds%Hz%NZ-1) => this%Hz
      Ex(0:this%bounds%EX%NX-1,0:this%bounds%EX%NY-1,0:this%bounds%EX%NZ-1) => this%Ex
      Ey(0:this%bounds%Ey%NX-1,0:this%bounds%Ey%NY-1,0:this%bounds%Ey%NZ-1) => this%Ey
      IdyE(0:this%bounds%dyE%NY-1) => this%IdyE
      IdxE(0:this%bounds%dxE%NX-1) => this%IdxE

#ifdef CompileWithOpenMP
!$OMP  PARALLEL do DEFAULT(SHARED) collapse (2) private (i,j,k,medium,Idyej)  
#endif
#ifdef CompileWithACC   
!$ACC parallel loop  DEFAULT(present) collapse (2) private (i,j,k,medium,Idyej)       copyin(Hz,sggMiHz,Ex,Ey,Idxe,Idye,b,GM1,GM2) copyout(Hz)
#endif
      do k=1,this%bounds%sweepHz%NZ
         do j=1,this%bounds%sweepHz%NY
            do i=1,this%bounds%sweepHz%NX
               Idyej=Idye(j)
               medium =sggMiHz(i,j,k)
               Hz(i,j,k)=this%g%gm1(medium)*Hz(i,j,k)+this%g%gm2(medium)*((Ex(i,j+1,k)-Ex(i,j,k))*Idyej-(Ey(i+1,j,k)-Ey(i,j,k))*Idxe(i))
            end do
         end do
      end do
#ifdef CompileWithOpenMP
!$OMP  END PARALLEL DO
#endif
      return
   end subroutine advanceHz

   subroutine solver_advanceConformalH(this)
      class(solver_t) :: this
      real (kind = rkind), pointer :: H, E1, E2, E3, E4
      real(kind=rkind) :: id1, id2, corr
      integer(kind=integersizeofmediamatrices) :: med
      integer(kind=4), dimension(3) :: c
      integer :: i, j, k, n

      do n = 1, size(this%conformal_fields%faces)
         ! Faces on an MPI halo plane are advanced by the neighbour and received after the H flush.
         if (.not. this%conformal_fields%face_owned(n)) cycle
         corr = 0.0
         c = this%conformal_fields%faces(n)%cell
         i = c(1); j = c(2); k = c(3)
         select case (this%conformal_fields%faces(n)%direction)
         case (FACE_X); med = this%media%sggMiHx(i, j, k); id1 = this%Idze(k); id2 = this%Idye(j)
         case (FACE_Y); med = this%media%sggMiHy(i, j, k); id1 = this%Idxe(i); id2 = this%Idze(k)
         case (FACE_Z); med = this%media%sggMiHz(i, j, k); id1 = this%Idye(j); id2 = this%Idxe(i)
         end select
         !region 1
         H  => this%conformal_fields%faces(n)%region_I_fields%H
         E1 => this%conformal_fields%faces(n)%region_I_fields%E1
         E2 => this%conformal_fields%faces(n)%region_I_fields%E2
         E3 => this%conformal_fields%faces(n)%region_I_fields%E3
         E4 => this%conformal_fields%faces(n)%region_I_fields%E4
         H = this%g%gm1(med)*H + this%g%gm2(med)*((E2 - E4)*id1 - (E3 - E1)*id2)


         !region 2
         H  => this%conformal_fields%faces(n)%region_II_fields%H
         E1 => this%conformal_fields%faces(n)%region_II_fields%E1
         E2 => this%conformal_fields%faces(n)%region_II_fields%E2
         E3 => this%conformal_fields%faces(n)%region_II_fields%E3
         E4 => this%conformal_fields%faces(n)%region_II_fields%E4

         corr = computeFaceRegionIICorrection(this%conformal_fields%faces(n))
         H = this%g%gm1(med)*H + this%g%gm2(med)*corr*((E2 - E4)*id1 - (E3 - E1)*id2)

      end do

      ! The grid E of full edges outside the surface may have been modified after the conformal
      ! update (planewave injection, boundaries...). Their own copy is resynchronised with it.
      do n = 1, size(this%conformal_fields%edges)
         c = this%conformal_fields%edges(n)%cell
         i = c(1); j = c(2); k = c(3)
         if (this%conformal_fields%edges(n)%edge_region == EDGE_REGION_I) then 
            select case (this%conformal_fields%edges(n)%direction)
               case (EDGE_X); this%conformal_fields%edges(n)%region_I_fields%E = this%Ex(i,j,k)
               case (EDGE_Y); this%conformal_fields%edges(n)%region_I_fields%E = this%Ey(i,j,k)
               case (EDGE_Z); this%conformal_fields%edges(n)%region_I_fields%E = this%Ez(i,j,k)
            end select
         else if (this%conformal_fields%edges(n)%edge_region == EDGE_REGION_II) then 
            select case (this%conformal_fields%edges(n)%direction)
               case (EDGE_X); this%conformal_fields%edges(n)%region_II_fields%E = this%Ex(i,j,k)
               case (EDGE_Y); this%conformal_fields%edges(n)%region_II_fields%E = this%Ey(i,j,k)
               case (EDGE_Z); this%conformal_fields%edges(n)%region_II_fields%E = this%Ez(i,j,k)
            end select
         end if
      end do
   end subroutine

   subroutine solver_advanceConformalE(this)
      class(solver_t) :: this
      real (kind = rkind), pointer :: E, H1, H2, H3, H4
      real (kind = rkind) :: E_eff

      real(kind=rkind) :: id1, id2, corr
      integer(kind=integersizeofmediamatrices) :: med
      integer(kind=4), dimension(3) :: c
      integer :: i, j, k, n
      do n = 1, size(this%conformal_fields%edges)
         corr = 0.0
         E_eff = 0.0
         c = this%conformal_fields%edges(n)%cell
         i = c(1); j = c(2); k = c(3)
         select case (this%conformal_fields%edges(n)%direction)
         case (EDGE_X); med = this%media%sggMiEx(i, j, k); id1 = this%Idze(k); id2 = this%Idye(j)
         case (EDGE_Y); med = this%media%sggMiEy(i, j, k); id1 = this%Idxe(i); id2 = this%Idze(k)
         case (EDGE_Z); med = this%media%sggMiEz(i, j, k); id1 = this%Idye(j); id2 = this%Idxe(i)
         end select
         !region 1
         if (this%conformal_fields%edges(n)%edge_region == EDGE_REGION_I .or. &
             this%conformal_fields%edges(n)%edge_region == EDGE_REGION_CONFORMAL) then 
            E  => this%conformal_fields%edges(n)%region_I_fields%E
            H1 => this%conformal_fields%edges(n)%region_I_fields%H1
            H2 => this%conformal_fields%edges(n)%region_I_fields%H2
            H3 => this%conformal_fields%edges(n)%region_I_fields%H3
            H4 => this%conformal_fields%edges(n)%region_I_fields%H4
            E = this%g%g1(med)*E + this%g%g2(med)*((H1 - H3)*id2 - (H4-H2)*id1)
            E_eff = E

         end if
         !region 2
         if (this%conformal_fields%edges(n)%edge_region == EDGE_REGION_II .or. &
             this%conformal_fields%edges(n)%edge_region == EDGE_REGION_CONFORMAL) then 
            E  => this%conformal_fields%edges(n)%region_II_fields%E
            H1 => this%conformal_fields%edges(n)%region_II_fields%H1
            H2 => this%conformal_fields%edges(n)%region_II_fields%H2
            H3 => this%conformal_fields%edges(n)%region_II_fields%H3
            H4 => this%conformal_fields%edges(n)%region_II_fields%H4

            corr = computeEdgeRegionIICorrection(this%conformal_fields%edges(n))
            E = this%g%g1(med)*E + this%g%g2(med)*corr*((H1 - H3)*id2 - (H4-H2)*id1)
            E_eff = E_eff + E

         end if
         select case (this%conformal_fields%edges(n)%direction)
         case (EDGE_X); this%Ex(i,j,k) = E_eff
         case (EDGE_Y); this%Ey(i,j,k) = E_eff
         case (EDGE_Z); this%Ez(i,j,k) = E_eff
         end select

      end do

   end subroutine

   subroutine initializeConformalFields(this)
      class(solver_t) :: this
      type(face_t), pointer :: face, face_of_edge
      type(edge_t), pointer :: edge
      type(edge_t), dimension(:), allocatable :: aux_edges
      type(conformal_maps_t) :: conformal_maps
      type(map_key_t), dimension(4) :: edges_on_face, faces_on_edge
      type(conformal_ownership_t) :: ownership
      integer(kind=4), dimension(3) :: cell
      logical :: face_is_owned
      integer :: i,j,k,n

      n = 0
      do i = 1, this%sgg%NumMedia
         if (isConformalSurface(this%sgg%Med(i))) n = n + 1
      end do
      if (n == 0) then 
         allocate(this%conformal_fields%faces(0))
         allocate(this%conformal_fields%edges(0))
         allocate(this%conformal_fields%face_owned(0))
         return 
      end if

      do i = 1, this%sgg%NumMedia
         if (.not. (isConformalSurface(this%sgg%Med(i)))) cycle
         call addConformalFaces(this%conformal_fields%faces, this%sgg%Med(i)%ConformalFace)
         call addConformalEdges(this%conformal_fields%edges, this%sgg%Med(i)%ConformalEdge)
      end do

      ownership = buildConformalOwnership(this)
      call filterConformalFeatures(this%conformal_fields, ownership)

      call buildConformalMaps(conformal_maps%face_map, & 
                              conformal_maps%edge_map, & 
                              this%conformal_fields%faces, &
                              this%conformal_fields%edges)

      call addAdditionalConformalFeatures(conformal_maps, &
                                          this%conformal_fields%edges, ownership)

      do i = 1, size(conformal_maps%face_map%keys)
         face => conformal_maps%face_map%getFace(conformal_maps%face_map%keys(i)%key)
         allocate(face%region_I_fields%H)
         face%region_I_fields%H = 0.0
         allocate(face%region_II_fields%H)
         face%region_II_fields%H = 0.0
         if (.not. face%is_two_sided) cycle
         face_is_owned = classifyConformalFace(face%cell, face%direction, ownership) == CONFORMAL_FACE_OWNED
         edges_on_face = buildEdgesOnFace(face%cell, face%direction)
         do j = 1, size(edges_on_face)
            ! Ghost faces also touch edges owned by the neighbour, which are not stored here.
            if (.not. conformal_maps%edge_map%hasKey(edges_on_face(j)%key)) cycle
            edge => conformal_maps%edge_map%getEdge(edges_on_face(j)%key)
            if (face_is_owned) then
               if (.not. edge%is_two_sided) then 
                  call assignEdgeFieldsOnFace(this%Ex, this%Ey, this%Ez, face, edges_on_face(j), j)
               else
                  call assignSplitEdgeFieldsOnFace(face, edge, j)
               end if
            end if

            faces_on_edge = buildFacesOnEdge(edge%cell, edge%direction)
            do k = 1, size(faces_on_edge)
               if (.not. conformal_maps%face_map%hasKey(faces_on_edge(k)%key)) then 
                  cell = faces_on_edge(k)%key(1:3)
                  call assignFaceFieldsOnEdge(this%Hx,this%Hy,this%Hz, edge, k, cell)
               else
                  face_of_edge => conformal_maps%face_map%getFace(faces_on_edge(k)%key)
                  call assignSplitFaceFieldsOnEdge(face_of_edge, edge, k)
               end if
            end do

         end do
      end do
   
   end subroutine

   function buildConformalOwnership(this) result(ownership)
      ! z planes of the conformal features advanced by this rank. Interior MPI cuts follow the
      ! sweep of each field component; the outer ends of the domain keep the serial behaviour.
      class(solver_t), intent(in) :: this
      type(conformal_ownership_t) :: ownership
      integer(kind=4), dimension(3), parameter :: edge_fields = [IEX, IEY, IEZ], face_fields = [IHX, IHY, IHZ]
      integer :: d
      if (this%control%num_procs <= 1) return
      do d = 1, 3
         if (this%control%layoutnumber > 0) then
            ownership%edge_z(1, d) = this%sgg%Sweep(edge_fields(d))%ZI
            ownership%face_z(1, d) = this%sgg%Sweep(face_fields(d))%ZI
         end if
         if (this%control%layoutnumber < this%control%num_procs - 1) then
            ownership%edge_z(2, d) = this%sgg%Sweep(edge_fields(d))%ZE
            ownership%face_z(2, d) = this%sgg%Sweep(face_fields(d))%ZE
         end if
      end do
      if (this%control%layoutnumber > 0) ownership%ghost_below = this%sgg%Sweep(IHX)%ZI - 1
      if (this%control%layoutnumber < this%control%num_procs - 1) ownership%ghost_above = this%sgg%Sweep(IHX)%ZE + 1
   end function buildConformalOwnership

#ifdef CompileWithMPI
   subroutine initConformalHalo(this)
      ! Lists the split x/y faces shared with each MPI neighbour: the faces this rank advances on
      ! its first and last H planes are sent, the ghost copies on its halo planes are received.
      ! Both sides must list the same faces in the same order, which is checked once here.
      class(solver_t), intent(inout) :: this
      type(conformal_ownership_t) :: ownership
      integer(kind=4) :: first_plane, last_plane
      integer(kind=4), dimension(4) :: counts_up_out, counts_up_in, counts_down_out, counts_down_in
      integer(kind=4), dimension(:), allocatable :: keys_up_out, keys_up_in, keys_down_out, keys_down_in
      logical :: consistent, all_consistent
      integer(kind=4) :: layout, nprocs, ierr

      layout = this%control%layoutnumber
      nprocs = this%control%num_procs
      ownership = buildConformalOwnership(this)
      first_plane = this%sgg%Sweep(IHX)%ZI
      last_plane = this%sgg%Sweep(IHX)%ZE
      associate (fields => this%conformal_fields)
         fields%send_up = selectHaloFaces(.true., last_plane, layout < nprocs - 1)
         fields%recv_up = selectHaloFaces(.false., ownership%ghost_above, layout < nprocs - 1)
         fields%send_down = selectHaloFaces(.true., first_plane, layout > 0)
         fields%recv_down = selectHaloFaces(.false., ownership%ghost_below, layout > 0)

         ! A face sent up is received as a ghost by the upper neighbour, and the other way round.
         counts_up_out = [size(fields%send_up), size(fields%recv_up), 0, 0]
         counts_down_out = [size(fields%send_down), size(fields%recv_down), 0, 0]
         counts_up_in = [size(fields%recv_up), size(fields%send_up), 0, 0]
         counts_down_in = [size(fields%recv_down), size(fields%send_down), 0, 0]
         call exchange_z_neighbours(counts_up_out, counts_up_in, counts_down_out, counts_down_in, layout, nprocs, 31_4)
         consistent = counts_up_in(1) == size(fields%recv_up) .and. counts_up_in(2) == size(fields%send_up) .and. &
                      counts_down_in(1) == size(fields%recv_down) .and. counts_down_in(2) == size(fields%send_down)
         call MPI_AllReduce(consistent, all_consistent, 1_4, MPI_LOGICAL, MPI_LAND, SUBCOMM_MPI, ierr)
         if (.not. all_consistent) call log_msg(LOG_FATAL, 'MPI', &
            'Conformal two-sided faces differ across an MPI cut: neighbouring ranks list different numbers of faces')

         keys_up_out = faceKeys(fields%send_up)
         keys_down_out = faceKeys(fields%send_down)
         allocate(keys_up_in(4*size(fields%recv_up)), keys_down_in(4*size(fields%recv_down)))
         call exchange_z_neighbours(keys_up_out, keys_up_in, keys_down_out, keys_down_in, layout, nprocs, 33_4)
         consistent = all(keys_up_in == faceKeys(fields%recv_up)) .and. all(keys_down_in == faceKeys(fields%recv_down))
         call MPI_AllReduce(consistent, all_consistent, 1_4, MPI_LOGICAL, MPI_LAND, SUBCOMM_MPI, ierr)
         if (.not. all_consistent) call log_msg(LOG_FATAL, 'MPI', &
            'Conformal two-sided faces differ across an MPI cut: neighbouring ranks list different faces')
      end associate
   contains
      function selectHaloFaces(owned, plane, has_neighbour) result(indices)
         logical, intent(in) :: owned, has_neighbour
         integer(kind=4), intent(in) :: plane
         integer(kind=4), dimension(:), allocatable :: indices
         integer(kind=4) :: n
         allocate(indices(0))
         if (.not. has_neighbour) return
         associate (faces => this%conformal_fields%faces, face_owned => this%conformal_fields%face_owned)
            do n = 1, size(faces)
               if (faces(n)%direction == FACE_Z) cycle
               if (faces(n)%cell(3) /= plane) cycle
               if (face_owned(n) .neqv. owned) cycle
               indices = [indices, n]
            end do
            call sortFaceIndicesByKey(faces, indices)
         end associate
      end function

      function faceKeys(indices) result(keys)
         integer(kind=4), dimension(:), intent(in) :: indices
         integer(kind=4), dimension(:), allocatable :: keys
         integer :: m
         allocate(keys(4*size(indices)))
         do m = 1, size(indices)
            keys(4*m-3:4*m-1) = this%conformal_fields%faces(indices(m))%cell
            keys(4*m) = this%conformal_fields%faces(indices(m))%direction
         end do
      end function
   end subroutine initConformalHalo

   subroutine flushConformalHalo(this)
      ! Copies the region I and II magnetic fields of the split faces advanced by each neighbour
      ! into the local ghost faces. Called right after the H halo flush, so that the next E update
      ! sees the same face fields as a serial run.
      class(solver_t), intent(inout) :: this
      real(kind=RKIND), dimension(:), allocatable :: send_up, recv_up, send_down, recv_down
      if (.not. allocated(this%conformal_fields%send_up)) return
      associate (fields => this%conformal_fields)
         if (size(fields%send_up) + size(fields%recv_up) + size(fields%send_down) + size(fields%recv_down) == 0) return
         send_up = packFaceFields(fields%send_up)
         send_down = packFaceFields(fields%send_down)
         allocate(recv_up(2*size(fields%recv_up)), recv_down(2*size(fields%recv_down)))
         call exchange_z_neighbours(send_up, recv_up, send_down, recv_down, &
                                    this%control%layoutnumber, this%control%num_procs, 35_4)
         call unpackFaceFields(fields%recv_up, recv_up)
         call unpackFaceFields(fields%recv_down, recv_down)
      end associate
   contains
      function packFaceFields(indices) result(buffer)
         integer(kind=4), dimension(:), intent(in) :: indices
         real(kind=RKIND), dimension(:), allocatable :: buffer
         integer :: m
         allocate(buffer(2*size(indices)))
         do m = 1, size(indices)
            buffer(2*m-1) = this%conformal_fields%faces(indices(m))%region_I_fields%H
            buffer(2*m) = this%conformal_fields%faces(indices(m))%region_II_fields%H
         end do
      end function

      subroutine unpackFaceFields(indices, buffer)
         integer(kind=4), dimension(:), intent(in) :: indices
         real(kind=RKIND), dimension(:), intent(in) :: buffer
         integer :: m
         do m = 1, size(indices)
            this%conformal_fields%faces(indices(m))%region_I_fields%H = buffer(2*m-1)
            this%conformal_fields%faces(indices(m))%region_II_fields%H = buffer(2*m)
         end do
      end subroutine
   end subroutine flushConformalHalo
#endif

   logical function isConformalSurface(medium)
      type(MediaData_t), intent(in) :: medium
      isConformalSurface = medium%Is%ConformalPEC .and. & 
                           medium%Is%Surface .and. &
                           .not. medium%is%pml
   end function

   subroutine solver_advanceEDispersiveE(this)
      class(solver_t) :: this
      if (this%thereAre%Edispersives) call AdvanceEDispersiveE(this%sgg)
   end subroutine

   subroutine solver_advanceMDispersiveH(this)
      class(solver_t) :: this
      if (this%thereAre%Mdispersives) call AdvanceMDispersiveH(this%sgg)
   end subroutine

   subroutine solver_advanceLumpedE(this)
      class(solver_t) :: this
      if (this%thereAre%Lumpeds) call AdvanceLumpedE(this%sgg,this%n,this%control%simu_devia,this%control%stochastic)
   end subroutine


   subroutine solver_advancePlaneWaveE(this)
      class(solver_t) :: this
      if (this%thereAre%PlaneWaveBoxes.and.this%still_planewave_time) then 
         if(.not.this%control%simu_devia) call AdvancePlaneWaveE(this%sgg,this%n, this%bounds,this%g%G2, &
                                                                 this%Idxh,this%Idyh,this%Idzh, & 
                                                                 this%Ex,this%Ey,this%Ez, & 
                                                                 this%still_planewave_time)
      end if
   end subroutine

   subroutine solver_advancePlaneWaveH(this)
      class(solver_t) :: this
      if (this%thereAre%PlaneWaveBoxes.and.this%still_planewave_time)  then
         if (.not.this%control%simu_devia) call AdvancePlaneWaveH(this%sgg,this%n, this%bounds, this%g%GM2, & 
                                                                  this%Idxe, this%Idye, this%Idze, & 
                                                                  this%Hx, this%Hy, this%Hz, & 
                                                                  this%still_planewave_time)
      end if
   end subroutine

   subroutine solver_advanceNodalE(this)
      class(solver_t) :: this
         if (this%thereAre%NodalE) then 
            call advanceNodalE(this%sgg,this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz,& 
                               this%sgg%NumMedia,this%n, this%bounds, this%g%G2,& 
                               this%Idxh,this%Idyh,this%Idzh,&
                               this%Ex,this%Ey,this%Ez,&
                               this%control%simu_devia)
         end if
   end subroutine

   subroutine solver_advanceNodalH(this)
      class(solver_t) :: this
      if (this%thereAre%NodalH) then 
         call AdvanceNodalH(this%sgg,this%media%sggMiHx,this%media%sggMiHy,this%media%sggMiHz,&
                            this%sgg%NumMedia,this%n, this%bounds,this%g%GM2, & 
                            this%Idxe,this%Idye,this%Idze, & 
                            this%Hx,this%Hy,this%Hz,&
                            this%control%simu_devia)
      end if
   end subroutine

   subroutine solver_advanceAnisotropicE(this)
      class(solver_t) :: this
      if (this%thereAre%Anisotropic) call AdvanceAnisotropicE(this%sgg%alloc,this%ex,this%ey,this%ez, & 
                                                             this%hx, this%hy, this%hz, & 
                                                             this%Idxe, this%Idye, this%Idze, & 
                                                             this%Idxh, this%Idyh, this%Idzh)
   end subroutine

   subroutine solver_advanceAnisotropicH(this)
      class(solver_t) :: this
      if (this%thereAre%Anisotropic) call AdvanceAnisotropicH(this%sgg%alloc, this%ex, this%ey, this%ez, & 
                                                              this%hx, this%hy, this%hz, & 
                                                              this%Idxe, this%Idye, this%Idze, &
                                                              this%Idxh, this%Idyh, this%Idzh)
   end subroutine

   subroutine solver_advancePMLbodyH(this)
      class(solver_t) :: this
      if (this%thereAre%PMLbodies) call AdvancePMLbodyH()
   end subroutine

   subroutine solver_advanceMagneticCPML(this)
      class(solver_t) :: this
      if (this%thereAre%PMLBorders) call advanceMagneticCPML(this%sgg%numMedia, this%bounds, & 
                                                             this%media%sggMiHx, this%media%sggMiHy, this%media%sggMiHz, & 
                                                             this%g%gm2, this%Hx, this%Hy, this%Hz, & 
                                                             this%Ex, this%Ey, this%Ez)
   end subroutine

   subroutine solver_MinusCloneMagneticPMC(this)
      class(solver_t) :: this
      if (this%thereAre%PMCBorders) call MinusCloneMagneticPMC(this%sgg%alloc,this%sgg%border,this%Hx,this%Hy,this%Hz,this%sgg%sweep, & 
                                                               this%control%layoutnumber,this%control%num_procs)
   end subroutine

   subroutine solver_CloneMagneticPeriodic(this)
      class(solver_t) :: this
      if (this%thereAre%PeriodicBorders) call CloneMagneticPeriodic(this%sgg%alloc,this%sgg%border,this%Hx,this%Hy,this%Hz,this%sgg%sweep,& 
                                                                    this%control%layoutnumber,this%control%num_procs)
   end subroutine


   subroutine solver_advancePMLE(this)
      class(solver_t) :: this
      if (this%thereAre%PMLbodies) then !waveport absorbers
         call AdvancePMLbodyE()
      end if
      if (this%thereAre%PMLBorders) then
         call AdvanceelectricCPML(this%sgg%numMedia, this%bounds,this%media%sggMiEx,this%media%sggMiEy,this%media%sggMiEz, & 
                                  this%g%G2, this%Ex, this%Ey, this%Ez, this%Hx, this%Hy, this%Hz)
      end if
   end subroutine

   subroutine solver_advancesgbcE(this)
      class(solver_t) :: this
      if (this%thereAre%sgbcs.and.(this%control%sgbc)) then 
         call AdvancesgbcE(real(this%sgg%dt,RKIND),this%control%sgbcDispersive, & 
                                this%control%simu_devia,this%control%stochastic)
      end if
   end subroutine

   subroutine solver_advancesgbcH(this)
      class(solver_t) :: this
      if (this%thereAre%sgbcs.and.(this%control%sgbc)) call AdvancesgbcH()
   end subroutine

   subroutine solver_advanceWiresE(this)
      class(solver_t) :: this
      character(len=bufsize) :: buff

#ifdef CompileWithMTLN
      if (trim(adjustl(this%control%wiresflavor))=='mtln') then
         call AdvanceWiresE_mtln(this%sgg,this%Idxh,this%Idyh,this%Idzh,this%eps0,this%mu0)
      end if
#endif

      if (( (trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition'))) then
         if (this%thereAre%Wires) then
            if (this%control%wirecrank) then
               call AdvanceWiresEcrank(this%sgg, this%n, this%control%layoutnumber,this%control%wiresflavor,this%control%simu_devia,this%control%stochastic)
            else
               call AdvanceWiresE(this%sgg,this%n, this%control%layoutnumber,this%control%wiresflavor,this%control%simu_devia,this%control%stochastic,this%control%experimentalVideal,this%control%wirethickness,this%eps0,this%mu0)
            end if
         end if
      end if
#ifdef CompileWithBerengerWires
      if (trim(adjustl(this%control%wiresflavor))=='berenger') then
         if (this%thereAre%Wires) call AdvanceWiresE_Berenger(this%sgg,this%n)
      end if
#endif
#ifdef CompileWithSlantedWires
      if((trim(adjustl(this%control%wiresflavor))=='slanted').or.(trim(adjustl(this%control%wiresflavor))=='semistructured')) then
         call AdvanceWiresE_Slanted(this%sgg,this%n)
      end if
#endif

   end subroutine

   subroutine solver_advancewiresH(this)
      class(solver_t) :: this
      if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
            (trim(adjustl(this%control%wiresflavor))=='transition')) then
         if (this%thereAre%Wires) then
            if (this%control%wirecrank) then
               continue
            else
               call AdvanceWiresH(this%sgg, this%n, this%control%layoutnumber, &
               this%control%wiresflavor, this%control%simu_devia, this%control%stochastic, &
               this%control%experimentalVideal, this%control%wirethickness, this%eps0, this%mu0)
            end if
         end if
      end if

   end subroutine

   subroutine solver_advanceMagneticMUR(this)
      class(solver_t) :: this
#ifdef CompileWithMPI
      integer(kind=4) :: ierr
#endif
      if (this%thereAre%MURBorders) then
         call AdvanceMagneticMUR(this%bounds, this%sgg, & 
                                 this%media%sggMiHx, this%media%sggMiHy, this%media%sggMiHz, &
                                 this%Hx, this%Hy, this%Hz, & 
                                 this%control%mur_second)
#ifdef CompileWithMPI
         if (this%control%mur_second) then
            if (this%control%num_procs>1) then
               call MPI_Barrier(SUBCOMM_MPI,ierr)
               call FlushMPI_H_Cray
            end if
         end if
#endif
      end if
   end subroutine


   subroutine solver_end(this)
      class(solver_t) :: this

      real(kind=rkind), pointer, dimension(:,:,:) :: Ex, Ey, Ez, Hx, Hy, Hz
      real(kind=rkind), pointer, dimension(:) :: dxe, dye, dze, dxh, dyh, dzh
      integer(kind=4) :: ndummy
      logical :: dummylog
      character(len=bufsize) :: dubuf

      type(fields_reference_t) :: fieldReference


#ifdef CompileWithMPI
      integer(kind=4) :: ierr
#endif
      Ex => this%Ex; Ey => this%Ey; Ez => this%Ez; Hx => this%Hx; Hy => this%Hy; Hz => this%Hz;
      dxe => this%dxe; dye => this%dye; dze => this%dze; dxh => this%dxh; dyh => this%dyh; dzh => this%dzh

      fieldReference%E%x => this%Ex
      fieldReference%E%y => this%Ey
      fieldReference%E%z => this%Ez

      fieldReference%E%deltax => this%dxe
      fieldReference%E%deltay => this%dye
      fieldReference%E%deltaz => this%dze

      fieldReference%H%x => this%Hx
      fieldReference%H%y => this%Hy
      fieldReference%H%z => this%Hz

      fieldReference%H%deltax => this%dxh
      fieldReference%H%deltay => this%dyh
      fieldReference%H%deltaz => this%dzh

#ifdef CompileWithProfiling
      call nvtxEndRange
#endif      

#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif

      if (this%n>this%control%finaltimestep) this%n = this%control%finaltimestep !readjust n since after finishing it is increased
      this%control%finaltimestep = this%n
      this%lastexecutedtime=this%sgg%time(this%control%finaltimestep)
      !it is called with dummylog so as not to lose the stop flags
      call Timing(this%sgg,this%bounds,this%n,ndummy,this%control%layoutnumber, this%control%num_procs, & 
                  this%control%maxCPUtime,this%control%flushsecondsFields, this%control%flushsecondsData, &
                  this%initialtimestep, this%control%finaltimestep,this%d_perform,dummylog,.FALSE., &
                  Ex,Ey,Ez,this%everflushed,this%control%nInputRoot,this%control%maxSourceValue, & 
                  this%control%opcionestotales,this%control%simu_devia,this%control%dontwritevtk,this%control%permitscaling)

      write(dubuf,*)'END FDTD time stepping. Beginning posprocessing at n= ',this%n
      call print11(this%control%layoutnumber,dubuf)

      if ((this%control%flushsecondsFields/=0).or.this%perform%flushFIELDS) then
         write(dubuf,'(a,i9)')  ' INIT FINAL FLUSHING OF RESTARTING FIELDS n= ',this%n
         call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
         call flush_and_save_resume(this%sgg, this%bounds, this%control%layoutnumber, this%control%num_procs, this%control%nInputRoot, this%control%nresumeable2, this%thereare, this%n,this%eps0,this%mu0, this%everflushed,  &
         Ex, Ey, Ez, Hx, Hy, Hz,this%control%wiresflavor,this%control%simu_devia,this%control%stochastic)
         call save_outputs_dft_state(this%sgg%time(this%n))
         write(dubuf,'(a,i9)')  ' DONE FINAL FLUSHING OF RESTARTING FIELDS N=',this%n
         call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
         call print11(this%control%layoutnumber,dubuf)
         call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
      end if

      if (this%thereAre%FarFields) then
          write(dubuf,'(a,i9)')  ' INIT FINAL OBSERVATION DATA FLUSHING and Near-to-Far field  n= ',this%n
      else
          write(dubuf,'(a,i9)')  ' INIT FINAL OBSERVATION DATA FLUSHING n= ',this%n
      end if
      call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
      call print11(this%control%layoutnumber,dubuf)
      call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
      if (this%thereAre%Observation) then
         call flush_outputs(this%sgg%time, this%n, this%control, fieldReference, this%bounds, .TRUE., .TRUE.)
      end if
#ifdef CompileWithMTLN
      if (this%mtlnObservationInitialized) call CloseMTLNObservation()
#endif
      if (this%thereAre%Observation) call close_outputs()
      if (this%thereAre%FarFields) then
         write(dubuf,'(a,i9)')   ' DONE FINAL OBSERVATION DATA FLUSHED and Near-to-Far field  n= ',this%n
      else
         write(dubuf,'(a,i9)')    ' DONE FINAL OBSERVATION  DATA FLUSHED n= ',this%n
      end if
      call print11(this%control%layoutnumber,SEPARADOR//separador//separador)
      call print11(this%control%layoutnumber,dubuf)
      call print11(this%control%layoutnumber,SEPARADOR//separador//separador)

#ifdef CompileWithMPI
      call MPI_Barrier(SUBCOMM_MPI,ierr)
#endif

      call Timing(this%sgg,this%bounds,this%n,ndummy,this%control%layoutnumber, &
                  this%control%num_procs, this%control%maxCPUtime,this%control%flushsecondsFields, &
                  this%control%flushsecondsData,this%initialtimestep, &
                  this%control%finaltimestep,this%perform,this%parar,.FALSE., &
                  Ex,Ey,Ez,this%everflushed,this%control%nInputRoot,this%control%maxSourceValue,this%control%opcionestotales, & 
                  this%control%simu_devia,this%control%dontwritevtk,this%control%permitscaling)
      write(dubuf,*)'END FINAL POSTPROCESSING at n= ',this%n
      call print11(this%control%layoutnumber,dubuf)
      this%finishedwithsuccess=.true.
      return

   end subroutine

   !the sggmixx are destroyed in main because they are allocated there
   subroutine Destroy_All_exceptSGGMxx(sgg,Ex, Ey, Ez, Hx, Hy, Hz,G1,G2,GM1,GM2,dxe  ,dye  ,dze  ,Idxe ,Idye ,Idze ,dxh  ,dyh  ,dzh  ,Idxh ,Idyh ,Idzh,thereare,wiresflavor)
      character(len=*) , intent(in) :: wiresflavor
      type(logic_control_t), intent(in) :: thereare
      type(SGGFDTDINFO_t), intent(inout) :: sgg
      real(kind=RKIND), intent(inout)     , pointer, dimension(: , : , :) :: Ex,Ey,Ez,Hx,Hy,Hz
      real(kind=RKIND), intent(inout)     , pointer, dimension(:) :: G1,G2,GM1,GM2,dxe  ,dye  ,dze  ,Idxe ,Idye ,Idze ,dxh  ,dyh  ,dzh  ,Idxh ,Idyh ,Idzh

      call DestroyNodal(sgg)
      call DestroyIlumina(sgg)
#ifdef CompileWithNIBC
      call DestroyMultiports(sgg)
#endif

      call destroysgbcs(sgg) !!all must destroy because they allocate based on sgg, not on whether they contain these materials which is controlled by therearesgbcs. What was there was if ((this%thereAre%sgbcs).and.(sgbc))
      call destroyLumped(sgg)
      call DestroyEDispersives(sgg)
      call DestroyMDispersives(sgg)
      if ((trim(adjustl(wiresflavor))=='holland') .or. &
          (trim(adjustl(wiresflavor))=='transition')) then
         call DestroyWires(sgg)
      end if
#ifdef CompileWithBerengerWires
      if (trim(adjustl(wiresflavor))=='berenger') then
         call DestroyWires_Berenger(sgg)
      end if
#endif
#ifdef CompileWithSlantedWires
      if((trim(adjustl(wiresflavor))=='slanted').or.(trim(adjustl(wiresflavor))=='semistructured')) then
         call DestroyWires_Slanted(sgg)
      end if
#endif      

      call DestroyCPMLBorders
      call DestroyPMLbodies(sgg)
      call DestroyMURBorders
      !Destroy the remaining
      deallocate(sgg%Med,sgg%LineX,sgg%LineY,sgg%LineZ,sgg%DX,sgg%DY,sgg%DZ,sgg%time)
      deallocate(G1,G2,GM1,GM2)
      deallocate(Ex, Ey, Ez, Hx, Hy, Hz)
      deallocate(dxe  ,dye  ,dze  ,Idxe ,Idye ,Idze ,dxh  ,dyh  ,dzh  ,Idxh ,Idyh ,Idzh)
      return
   end subroutine Destroy_All_exceptSGGMxx

   subroutine destroy_and_deallocate(this)
      class(solver_t) :: this

      call DestroyNodal(this%sgg)
      call DestroyIlumina(this%sgg)
#ifdef CompileWithNIBC
      call DestroyMultiports(this%sgg)
#endif

      call destroysgbcs(this%sgg) !!all must destroy because they allocate based on this%sgg, not on whether they contain these materials which is controlled by therearesgbcs. What was there was if ((this%thereAre%sgbcs).and.(sgbc))
      call destroyLumped(this%sgg)
      call DestroyEDispersives(this%sgg)
      call DestroyMDispersives(this%sgg)
      if ((trim(adjustl(this%control%wiresflavor))=='holland') .or. &
          (trim(adjustl(this%control%wiresflavor))=='transition')) then
         call DestroyWires(this%sgg)
      end if
#ifdef CompileWithBerengerWires
      if (trim(adjustl(this%control%wiresflavor))=='berenger') then
         call DestroyWires_Berenger(this%sgg)
      end if
#endif
#ifdef CompileWithSlantedWires
      if((trim(adjustl(this%control%wiresflavor))=='slanted').or.(trim(adjustl(this%control%wiresflavor))=='semistructured')) then
         call DestroyWires_Slanted(this%sgg)
      end if
#endif      

      call DestroyCPMLBorders
      call DestroyPMLbodies(this%sgg)
      call DestroyMURBorders
      !Destroy the remaining
      deallocate(this%sgg%Med,this%sgg%LineX,this%sgg%LineY,this%sgg%LineZ,this%sgg%DX,this%sgg%DY,this%sgg%DZ,this%sgg%time)
      call this%g%destroy()
      deallocate(this%Ex, this%Ey, this%Ez, this%Hx, this%Hy, this%Hz)
      deallocate(this%dxe, this%dye, this%dze, this%Idxe, this%Idye, this%Idze, this%dxh, this%dyh, this%dzh, this%Idxh, this%Idyh, this%Idzh)
      return
   end subroutine destroy_and_deallocate

   subroutine reportmedia(sgg)
      type(SGGFDTDINFO_t), intent(in) :: sgg
      integer(kind=4) :: j
      character(len=BUFSIZE) :: buff

      do j = 0, sgg%NumMedia
         write(buff,*) '_____________________________'
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'MEDIO :  ', j
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Priority ', sgg%Med(j)%Priority
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Epr ', sgg%Med(j)%Epr
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Sigma ', sgg%Med(j)%Sigma
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Mur ', sgg%Med(j)%Mur
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'SigmaM ', sgg%Med(j)%SigmaM
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is PML ', sgg%Med(j)%Is%PML
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is PEC ', sgg%Med(j)%Is%PEC
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is ThinWIRE ', sgg%Med(j)%Is%ThinWire
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is MULTIWIRE ', sgg%Med(j)%Is%Multiwire
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is SlantedWIRE ', sgg%Med(j)%Is%SlantedWire
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is EDispersive ', sgg%Med(j)%Is%EDispersive
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is EDispersiveaANIS', sgg%Med(j)%Is%EDispersiveANIS
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is MDispersive ', sgg%Med(j)%Is%MDispersive
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is MDispersiveANIS ', sgg%Med(j)%Is%MDispersiveANIS
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is ThinSlot ', sgg%Med(j)%Is%ThinSlot
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is SGBC ', sgg%Med(j)%Is%SGBC
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Lossy ', sgg%Med(j)%Is%Lossy
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Multiport ', sgg%Med(j)%Is%multiport
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is AnisMultiport ', sgg%Med(j)%Is%anismultiport
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is MultiportPadding ', sgg%Med(j)%Is%multiportpadding
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Dielectric ', sgg%Med(j)%Is%DIELECTRIC
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is ThinSlot ', sgg%Med(j)%Is%ThinSlot
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Anisotropic ', sgg%Med(j)%Is%Anisotropic
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Needed ', sgg%Med(j)%Is%Needed
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is already_YEEadvanced_byconformal ', sgg%Med(j)%Is%already_YEEadvanced_byconformal
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Iss split_and_useless ', sgg%Med(j)%Is%split_and_useless
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Volume ', sgg%Med(j)%Is%Volume
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Surface ', sgg%Med(j)%Is%Surface
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) 'Is Line ', sgg%Med(j)%Is%Line
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
         write(buff,*) '_____________________________'
         call log_msg(LOG_INFO, 'MEDIA', Trim(buff))
      end do
      return
   end subroutine reportmedia

end module
