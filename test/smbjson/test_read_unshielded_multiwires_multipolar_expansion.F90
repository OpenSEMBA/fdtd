integer function test_read_unshielded_multiwires_multipolar_expansion() bind (C) result(err)
   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*),parameter :: FILENAME = &
      PATH_TO_TEST_DATA//INPUT_EXAMPLES//'unshielded_multiwires_multipolar_expansion.fdtd.json'
   type(Parseador_t) :: pr, ex
   type(parser_t) :: parser
   logical :: areSame
   err = 0

   ex = expectedProblemDescription()
   parser = parser_t(filename)
   pr = parser%readProblemDescription()
   call buildParsedMTLN(pr)
   
   call expect_eq(err, ex, pr, ignoreRegions=.true.)
   
   if (err == 0) write(*,*) "Read and expected inputs are equal."   
   
contains
   function expectedProblemDescription() result (ex)
      type(Parseador_t) :: ex
      class(cable_t), pointer :: ptr
      integer :: i

      call initializeProblemDescription(ex)

      ! Expected general info.
      ex%general%dt = 3e-11_RKIND
      ex%general%nmax = 1100

      ! Expected media matrix.
      ex%matriz%totalX = 31
      ex%matriz%totalY = 31
      ex%matriz%totalZ = 31

      ! Expected grid.
      ex%despl%nX = 1
      ex%despl%nY = 1
      ex%despl%nZ = 1

      allocate(ex%despl%desX(1:1))
      allocate(ex%despl%desY(1:1))
      allocate(ex%despl%desZ(1:1))
      ex%despl%desX = 0.2_RKIND
      ex%despl%desY = 0.2_RKIND
      ex%despl%desZ = 0.2_RKIND
      ex%despl%mx1 = 0
      ex%despl%mx2 = 30
      ex%despl%my1 = 0
      ex%despl%my2 = 30
      ex%despl%mz1 = 0
      ex%despl%mz2 = 30

      ! Expected boundaries.
      ex%front%boundaryType(:) = F_PML
      ex%front%propiedadesPML(:)%numLayers = 8
      ex%front%propiedadesPML(:)%orden = 2
      ex%front%propiedadesPML(:)%refl = 0.001_RKIND

      ! Expected material regions.
      ex%pecRegs%nSurfs = 1
      ex%pecRegs%nSurfs_max = 1
      allocate(ex%pecRegs%Surfs(1))
      ! -- specific surfs not included do NOT use comparison --

      ! ex sources.
      allocate(ex%plnSrc%collection(1))
      ex%plnSrc%collection(1)%sourceFileName = "unshielded_50ns.exc"
      ex%plnSrc%collection(1)%atributo = "LOCKED"
      ex%plnSrc%collection(1)%coor1 = [1, 1, 1]
      ex%plnSrc%collection(1)%coor2 = [28, 28, 28]
      ex%plnSrc%collection(1)%theta = 1.5708_RKIND
      ex%plnSrc%collection(1)%phi = 0.0_RKIND
      ex%plnSrc%collection(1)%alpha = 0.0_RKIND
      ex%plnSrc%collection(1)%beta = 0.0_RKIND
      ex%plnSrc%collection(1)%isRC=.false.
      ex%plnSrc%collection(1)%nummodes=1
      ex%plnSrc%collection(1)%INCERTMAX=0.0_RKIND
      ex%plnSrc%nc = 1
      ex%plnSrc%nC_max = 1

      ! ex mtln type
      ! ex%mtln%has_multiwires = .true.
      ex%mtln%time_step = 3e-11_RKIND
      ex%mtln%number_of_steps = 1100
      deallocate(ex%mtln%cables)
      allocate(ex%mtln%cables(1))
      
      allocate(unshielded_multiwire_t :: ex%mtln%cables(1)%ptr)
      call initializeCablePULParameters(ex%mtln%cables(1)%ptr, 2)
      ptr => ex%mtln%cables(1)%ptr
      select type(ptr)
      type is(unshielded_multiwire_t)
      ! cable 1 - wire
         ptr%name = "unshielded_pair"

         deallocate(ptr%multipolar_expansion)
         allocate(ptr%multipolar_expansion(1))
         ptr%multipolar_expansion(1)%inner_region%minBound = &
            [-0.0265000002_RKIND, -0.0310000002_RKIND] 
         ptr%multipolar_expansion(1)%inner_region%maxBound =  &
            [ 0.03550000020000001_RKIND, 0.0310000002_RKIND] 
         allocate(ptr%multipolar_expansion(1)%electric(2))
         ! First conductor.
         allocate(ptr%multipolar_expansion(1)%electric(1)%conductor_potentials(2))
         ptr%multipolar_expansion(1)%electric(1)%conductor_potentials = [ 1.0_RKIND, 0.5909272203987278_RKIND ]
         ptr%multipolar_expansion(1)%electric(1)%expansion_center = [ -0.004970886788455953_RKIND, 6.610694092023349e-07_RKIND ]
         ptr%multipolar_expansion(1)%electric(1)%inner_region_average_potential = 0.5608636261599323_RKIND
         allocate(ptr%multipolar_expansion(1)%electric(1)%ab(1))
         ptr%multipolar_expansion(1)%electric(1)%ab(1)%a = 0.9488836986256424_RKIND
         ptr%multipolar_expansion(1)%electric(1)%ab(1)%b = 0.0_RKIND
         ! Second conductor
         allocate(ptr%multipolar_expansion(1)%electric(2)%conductor_potentials(2))
         ptr%multipolar_expansion(1)%electric(2)%conductor_potentials = [  0.8497110567446987_RKIND, 1.0_RKIND ]
         ptr%multipolar_expansion(1)%electric(2)%expansion_center = [ 0.009920513440028656_RKIND, 6.949869591535922e-07_RKIND ]
         ptr%multipolar_expansion(1)%electric(2)%inner_region_average_potential = 0.8070848243572611_RKIND
         allocate(ptr%multipolar_expansion(1)%electric(2)%ab(1))
         ptr%multipolar_expansion(1)%electric(2)%ab(1)%a = 1.3644011168458479_RKIND
         ptr%multipolar_expansion(1)%electric(2)%ab(1)%b = 0.0_RKIND
         
         allocate(ptr%multipolar_expansion(1)%magnetic(2))
         ptr%multipolar_expansion(1)%magnetic = &
            ptr%multipolar_expansion(1)%electric

         allocate(ptr%step_size(15))
         ptr%step_size(:) =  0.2_RKIND

         allocate(ptr%segments(15))
         ptr%segments(:)%x = 2
         ptr%segments(:)%y = 11
         do i = 1, 15
            ptr%segments(i)%z = 6+i
            ptr%segments(i)%orientation = DIRECTION_Z_POS
         end do


         ptr%initial_connector => null()
         ptr%end_connector => null()
      end select
      ! Expected Probe
      deallocate(ex%mtln%probes)
      allocate(ex%mtln%probes(1))
      ex%mtln%probes(1)%attached_to_cable => ex%mtln%cables(1)%ptr
      ex%mtln%probes(1)%elementIndex = 8
      ex%mtln%probes(1)%probe_type = PROBE_TYPE_CURRENT
      ex%mtln%probes(1)%probe_name = "test"
      ex%mtln%probes(1)%probe_position = [2,11,14]


      ! networks
      deallocate(ex%mtln%networks)
      allocate(ex%mtln%networks(2))

      allocate(ex%mtln%networks(1)%connections(2))
      allocate(ex%mtln%networks(1)%connections(1)%nodes(1))
      allocate(ex%mtln%networks(1)%connections(2)%nodes(1))
      ex%mtln%networks(1)%connections(1)%nodes(1)%conductor_in_cable = 1
      ex%mtln%networks(1)%connections(1)%nodes(1)%side = TERMINAL_NODE_SIDE_INI
      ex%mtln%networks(1)%connections(1)%nodes(1)%belongs_to_cable =>  ex%mtln%cables(1)%ptr
      ex%mtln%networks(1)%connections(1)%nodes(1)%termination%termination_type = TERMINATION_OPEN
      ex%mtln%networks(1)%connections(2)%nodes(1)%conductor_in_cable = 2
      ex%mtln%networks(1)%connections(2)%nodes(1)%side = TERMINAL_NODE_SIDE_INI
      ex%mtln%networks(1)%connections(2)%nodes(1)%belongs_to_cable =>  ex%mtln%cables(1)%ptr
      ex%mtln%networks(1)%connections(2)%nodes(1)%termination%termination_type = TERMINATION_OPEN

      allocate(ex%mtln%networks(2)%connections(2))
      allocate(ex%mtln%networks(2)%connections(1)%nodes(1))
      allocate(ex%mtln%networks(2)%connections(2)%nodes(1))
      ex%mtln%networks(2)%connections(1)%nodes(1)%conductor_in_cable = 1
      ex%mtln%networks(2)%connections(1)%nodes(1)%side = TERMINAL_NODE_SIDE_END
      ex%mtln%networks(2)%connections(1)%nodes(1)%belongs_to_cable =>  ex%mtln%cables(1)%ptr
      ex%mtln%networks(2)%connections(1)%nodes(1)%termination%termination_type = TERMINATION_OPEN
      ex%mtln%networks(2)%connections(2)%nodes(1)%conductor_in_cable = 2
      ex%mtln%networks(2)%connections(2)%nodes(1)%side = TERMINAL_NODE_SIDE_END
      ex%mtln%networks(2)%connections(2)%nodes(1)%belongs_to_cable =>  ex%mtln%cables(1)%ptr
      ex%mtln%networks(2)%connections(2)%nodes(1)%termination%termination_type = TERMINATION_OPEN


   end function
end function

