module smbjson_testingTools_m
   use NFDETypes_extension_m
#ifdef CompileWithMTLN
   use mtln_types_m
   use mtln_build_m, only: build_mtln
#endif
   implicit none

#ifdef SMBJSON_TEST_DATA_PATH
   character(len=*), parameter :: PATH_TO_TEST_DATA = SMBJSON_TEST_DATA_PATH
#else
   character(len=*), parameter :: PATH_TO_TEST_DATA = 'testData/'
#endif
   character(len=*), parameter :: INPUT_EXAMPLES='input_examples/'

contains
   subroutine expect_eq_int(err, ex, pr, msg)
      integer, intent(inout) :: err
      integer, intent(in) :: ex, pr
      character(len=*), intent(in), optional :: msg
      if (ex /= pr) call testFails(err, msg)
   end subroutine

   subroutine expect_eq(err, ex, pr, ignoreRegions)
      integer, intent(inout) :: err
      type(Parseador_t), intent(in) :: ex, pr
      logical, optional, intent(in) :: ignoreRegions
      logical :: checkRegions

      if (.not. present(ignoreRegions)) then
         checkRegions = .true.
      else
         if (ignoreRegions) then
            checkRegions = .false.
         else
            checkRegions = .true.
         end if
      end if
      ! Basics
      if (.not. ex%general == pr%general) call testFails(err, 'Expected and read "general" do not match')
      if (.not. ex%matriz == pr%matriz)   call testFails(err, 'Expected and read "media matrix" do not match')
      if (.not. ex%despl == pr%despl)     call testFails(err, 'Expected and read "grid" do not match')
      if (.not. ex%front == pr%front)     call testFails(err, 'Expected and read "boundary" do not match')

      ! Materials
      if (.not. ex%Mats == pr%Mats)       call testFails(err, 'Expected and read "materials" do not match')
      if (checkRegions) then
         if (.not. ex%pecRegs == pr%pecRegs) call testFails(err, 'Expected and read "pec regions" do not match')
         if (.not. ex%pmcRegs == pr%pmcRegs) call testFails(err, 'Expected and read "pmc regions" do not match')
         if (.not. ex%dielRegs == pr%dielRegs) call testFails(err, 'Expected and read "dielectric regions" do not match')
         if (.not. ex%lossyThinSurfs == pr%lossyThinSurfs) call testFails(err, 'Expected and read "lossy thin surfaces" do not match')
      end if

      ! Sources
      if (.not. ex%plnSrc == pr%plnSrc) call testFails(err, 'Expected and read "planewave sources" do not match')
      if (.not. ex%nodSrc == pr%nodSrc) call testFails(err, 'Expected and read "nodal sources" do not match')

      ! Probes
      if (.not. ex%oldSONDA == pr%oldSonda)   call testFails(err, 'Expected and read "old probes" do not match')
      if (.not. ex%sonda == pr%sonda)         call testFails(err, 'Expected and read "new probes" do not match')
      if (.not. ex%BloquePrb == pr%BloquePrb) call testFails(err, 'Expected and read "block probes" do not match')
      if (.not. ex%VolPrb == pr%VolPrb)       call testFails(err, 'Expected and read "vol probes" do not match')

      ! Thin elements
      if (.not. ex%tSlots == pr%tSlots) call testFails(err, 'Expected and read "thin slots" do not match')
      if (.not. ex%tWires == pr%tWires) call testFails(err, 'Expected and read "thin wires" do not match')
#ifdef CompileWithMTLN
      if (.not. ex%mtln == pr%mtln) call testFails(err, 'Expected and read mtln types do not match')
#endif
      if (err == 0) write(*,*) "Read and expected inputs are equal."
   end subroutine

   subroutine testFails(err, msg)
      integer, intent(inout) :: err
      character(len=*), intent(in), optional :: msg
      err = err + 1
      if (present(msg)) write(*, *)  "FAIL: "// msg
   end subroutine

   logical function expect_near(a, b, tol)
      real, intent(in) :: a, b, tol

      expect_near = abs(a - b) < tol
   end function

#ifdef CompileWithMTLN
   ! Builds the MTLN problem from the parsed MTLN description, as the solver
   ! does after parsing.
   subroutine buildParsedMTLN(problem)
      type(Parseador_t), intent(inout) :: problem
      problem%mtln = build_mtln(problem%mtlnInput, problem%despl)
   end subroutine

   subroutine initializeCablePULParameters(cable, n)
      class(cable_t), pointer, intent(inout) :: cable
      integer :: dimValue = 1
      integer, optional, intent(in) :: n
      if (present(n)) dimValue = n
      select type(cable)
      type is(shielded_multiwire_t)
         allocate(cable%inductance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%capacitance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%resistance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%conductance_per_meter(dimValue,dimValue), source = 0.0_rkind)
      type is (unshielded_multiwire_t)
         allocate(cable%cell_inductance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%cell_capacitance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%resistance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%conductance_per_meter(dimValue,dimValue), source = 0.0_rkind)
         allocate(cable%multipolar_expansion(0))
      end select
      end subroutine
#endif
end module
