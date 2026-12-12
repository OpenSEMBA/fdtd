module mtln_types_m
   use FDETYPES_m, only: direction_t, BUFSIZE, RKIND, RKIND_TIME
   implicit none

   integer(kind=4), parameter :: TERMINATION_UNDEFINED  = -1
   integer(kind=4), parameter :: TERMINATION_SHORT      =  1
   integer(kind=4), parameter :: TERMINATION_OPEN       =  2
   integer(kind=4), parameter :: TERMINATION_SERIES     =  3
   integer(kind=4), parameter :: TERMINATION_PARALLEL   =  4
   integer(kind=4), parameter :: TERMINATION_RSLCP      =  5
   integer(kind=4), parameter :: TERMINATION_RLSCP      =  6
   integer(kind=4), parameter :: TERMINATION_LSRCP      =  7
   integer(kind=4), parameter :: TERMINATION_CSLRP      =  8
   integer(kind=4), parameter :: TERMINATION_RCSLP      =  9
   integer(kind=4), parameter :: TERMINATION_LCSRP      =  10
   integer(kind=4), parameter :: TERMINATION_CIRCUIT    =  11
   integer(kind=4), parameter :: TERMINATION_NETWORK    =  12

   integer(kind=4), parameter :: TERMINAL_NODE_SIDE_UNDEFINED = -1
   integer(kind=4), parameter :: TERMINAL_NODE_SIDE_INI       =  1
   integer(kind=4), parameter :: TERMINAL_NODE_SIDE_END       =  2

   integer(kind=4), parameter :: TRANSFER_IMPEDANCE_DIRECTION_UNDEFINED   =  -1
   integer(kind=4), parameter :: TRANSFER_IMPEDANCE_DIRECTION_INWARDS     =   1
   integer(kind=4), parameter :: TRANSFER_IMPEDANCE_DIRECTION_OUTWARDS    =   2
   integer(kind=4), parameter :: TRANSFER_IMPEDANCE_DIRECTION_BOTH        =   3

   integer(kind=4), parameter :: PROBE_TYPE_UNDEFINED = -1
   integer(kind=4), parameter :: PROBE_TYPE_VOLTAGE   =  1
   integer(kind=4), parameter :: PROBE_TYPE_CURRENT   =  2

   integer(kind=4), parameter :: SOURCE_TYPE_UNDEFINED = -1
   integer(kind=4), parameter :: SOURCE_TYPE_VOLTAGE   =  1
   integer(kind=4), parameter :: SOURCE_TYPE_CURRENT   =  2

   integer(kind=4), parameter :: DIRECTION_X_POS   =  1
   integer(kind=4), parameter :: DIRECTION_X_NEG   =  -1
   integer(kind=4), parameter :: DIRECTION_Y_POS   =  2
   integer(kind=4), parameter :: DIRECTION_Y_NEG   =  -2
   integer(kind=4), parameter :: DIRECTION_Z_POS   =  3
   integer(kind=4), parameter :: DIRECTION_Z_NEG   =  -3

   integer(kind=4), parameter :: CABLE_TYPE_UNDEFINED             = -1
   integer(kind=4), parameter :: CABLE_TYPE_WIRE                  =  1
   integer(kind=4), parameter :: CABLE_TYPE_UNSHIELDED_MULTIWIRE  =  2
   integer(kind=4), parameter :: CABLE_TYPE_SHIELDED_MULTIWIRE    =  3


   type parsed_generator_t
      character(len=256) :: path_to_excitation = ""
      integer(kind=4) :: generator_type = SOURCE_TYPE_UNDEFINED
      type(cable_t), pointer :: attached_to_cable => null()
      real(kind=rkind) :: resistance = 0.0
      integer(kind=4) :: elementIndex = -1, conductor = -1
      real(kind=rkind) :: sim_final_time
   contains
      private
      procedure :: wire_source_eq
      generic, public :: operator(==) => wire_source_eq
   end type

   type node_source_t
      character(len=256) :: path_to_excitation = ""
      integer(kind=4) :: source_type = SOURCE_TYPE_UNDEFINED
      real(kind=rkind) :: resistance
      real(kind=rkind) :: sim_final_time
   end type

   type terminal_circuit_t
      character(len=256) :: file = ""
      character(len=256) :: name = ""
   end type

   type, public :: termination_t
      integer(kind=4) :: termination_type = TERMINATION_UNDEFINED
      real(kind=rkind) :: resistance = 0.0_rkind
      real(kind=rkind) :: inductance = 0.0_rkind
      real(kind=rkind) :: capacitance = 1e22_rkind
      type(node_source_t) :: source
      type(terminal_circuit_t) :: model
      integer(kind=4) :: networkCircuitNode = -1
   contains
      private
      procedure :: termination_eq
      generic, public :: operator(==) => termination_eq
   end type

   type :: terminal_node_t
      class(cable_t), pointer :: belongs_to_cable => null()
      integer(kind=4) :: conductor_in_cable
      integer(kind=4) :: side = TERMINAL_NODE_SIDE_UNDEFINED
      type(termination_t) :: termination
   contains
      private
      procedure :: terminal_node_eq
      generic, public :: operator(==) => terminal_node_eq
   end type


   type :: network_circuit_t
      character(len=256) :: model_file = ""
      character(len=256) :: model_name = ""
      character(len=256) :: circuit_name = ""
      integer(kind=4) :: number_of_nodes = -1
      integer(kind=4) :: nodeId = -1
   end type

   type :: terminal_connection_t
      type(terminal_node_t), dimension(:), allocatable :: nodes
      type(network_circuit_t) :: network_circuit
   contains
      private
      procedure :: terminal_connection_eq
      generic, public :: operator(==) => terminal_connection_eq
      procedure, public :: add_node => terminal_connection_add_node
   end type

   type :: terminal_network_t
      type(terminal_connection_t), dimension(:), allocatable :: connections
   contains
      private
      procedure :: terminal_network_eq
      generic, public :: operator(==) => terminal_network_eq
      procedure, public :: add_connection => terminal_network_add_connection
   end type

   type, public :: transfer_impedance_per_meter_t
      real(kind=rkind) :: inductive_term = 0.0_rkind
      real(kind=rkind) :: resistive_term = 0.0_rkind
      complex, dimension(:), allocatable :: poles, residues ! poles and residues
      integer(kind=4) :: direction = TRANSFER_IMPEDANCE_DIRECTION_UNDEFINED
   contains
      private
      procedure :: transfer_impedance_per_meter_eq
      generic, public :: operator(==) => transfer_impedance_per_meter_eq
      procedure, public :: has_transfer_impedance
   end type

   type :: connector_t
      integer(kind=4) :: id
      real(kind=rkind), dimension(:), allocatable :: resistances
      type(transfer_impedance_per_meter_t), dimension(:), allocatable :: transfer_impedances_per_meter
   contains
      private
      procedure :: connector_eq
      generic, public :: operator(==) => connector_eq
   end type

   type, public :: multipolar_coefficient_t
      ! Coefficients are assumed to be provided in natural units.
      ! To use them as a charge they must be multiplied by epsilon_0.
      ! To use them as a current they must be divided by mu_0.
      real(kind=rkind) :: a, b
   contains
      private
      procedure :: multipolar_coefficient_eq
      generic, public :: operator(==) => multipolar_coefficient_eq
   end type

   type, public :: field_reconstruction_t
      ! This data allows reconstructing the potential for a set of conductors
      ! in which each conductor has a different potential.

      ! Average potential within the inner region.
      real(kind=rkind) :: inner_region_average_potential
      ! Expansion center for the field reconstruction using the multipolar expansion
      real(kind=rkind), dimension(2) :: expansion_center
      ! Multipolar expansion coefficients. Size of the multipolar expansion order.
      type(multipolar_coefficient_t), dimension(:), allocatable :: ab
      ! Potentials on each conductor. size of the number of conductors.
      real(kind=rkind), dimension(:), allocatable :: conductor_potentials
   contains
      private
      procedure :: field_reconstruction_eq
      generic, public :: operator(==) => field_reconstruction_eq
   end type

   type, public :: box_2d_t
      real(kind=rkind), dimension(2) :: minBound, maxBound
   contains
      private
      procedure :: box_2d_eq
      generic, public :: operator(==) => box_2d_eq
   end type

   type, public :: multipolar_expansion_t
      ! Inner region is assumed to be in meters.
      ! A 2D box defining the inner region which contains all the conductors.
      type(box_2d_t) :: inner_region

      ! Size of the number of conductors.
      type(field_reconstruction_t), dimension(:), allocatable :: electric, magnetic

   contains
      private
      procedure :: multipolar_expansion_eq
      generic, public :: operator(==) => multipolar_expansion_eq
   end type

   type, extends(direction_t) :: segment_t
      type(box_2d_t) :: dualBox
      real(kind=rkind) :: d1, d2
   end type


   type, public :: cable_t
      character(len=:), allocatable :: name
      real(kind=rkind), allocatable, dimension(:) :: step_size
      type(segment_t), dimension(:), allocatable :: segments
      type(connector_t), pointer :: initial_connector => null()
      type(connector_t), pointer :: end_connector => null()
      character(len=bufsize) :: tag
      integer(kind=4) :: n_segments
   contains
      private
      procedure :: cable_eq
      generic, public :: operator(==) => cable_eq
   end type

   type, extends(cable_t), public :: unshielded_multiwire_t 
      real(kind=rkind), allocatable, dimension(:,:) :: cell_inductance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: cell_capacitance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: resistance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: conductance_per_meter
      real(kind=rkind) :: radius = 0.0_rkind
      ! should multipolar expansion be always present, instead of allocatable,  
      ! but check if it is being used using the size of the field_reconstruction?
      type(multipolar_expansion_t), dimension(:), allocatable :: multipolar_expansion
   end type

   type, extends(cable_t), public :: shielded_multiwire_t 
      real(kind=rkind), allocatable, dimension(:,:) :: resistance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: conductance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: inductance_per_meter
      real(kind=rkind), allocatable, dimension(:,:) :: capacitance_per_meter
      type(transfer_impedance_per_meter_t) :: transfer_impedance
      class(cable_t), pointer :: parent_cable => null()
      integer(kind=4) :: conductor_in_parent = -1
   end type

   type :: probe_t
      class(cable_t), pointer :: attached_to_cable => null()
      integer(kind=4) :: elementIndex
      integer(kind=4) :: probe_type = PROBE_TYPE_UNDEFINED
      character(len=:), allocatable :: probe_name
      real(kind=rkind), dimension(3) :: probe_position
   contains
      private
      procedure :: probe_eq
      generic, public :: operator(==) => probe_eq
   end type

   type, public :: cable_abstract_t
      class(cable_t), pointer :: ptr
   end type

   type, public :: mtln_t
      type(cable_abstract_t), dimension(:), allocatable :: cables
      type(terminal_network_t), dimension(:), allocatable :: networks
      type(probe_t), dimension(:), allocatable :: probes
      type(parsed_generator_t), dimension(:), allocatable :: wireGenerators
      type(connector_t), dimension(:), pointer :: connectors
      real(kind=RKIND_TIME) :: time_step = 0.0
      integer(kind=4) :: number_of_steps = 0
      integer(kind=4) :: n_sh = 0, n_unsh = 0
   contains
      private
      procedure :: mtln_eq
      generic, public :: operator(==) => mtln_eq
   end type

   ! Input types: the MTLN description as read from the input file, before
   ! it is turned into an mtln_t by mtln_build_m. They hold plain values and
   ! refer to each other through mesh element and connector ids instead of
   ! pointers. Geometry is already given in cell coordinates.

   ! One end of one conductor of a cable.
   type, public :: conductor_end_input_t
      type(termination_t) :: termination
      ! Mesh coordinate id and relative position of the end point. Ends with
      ! the same position belong to the same network, and ends with the same
      ! coordinate id belong to the same connection.
      integer(kind=4) :: coordinate_id = -1
      real(kind=rkind), dimension(3) :: position = 0.0_rkind
   end type

   type, public :: cable_input_t
      character(len=:), allocatable :: name
      integer(kind=4) :: cable_type = CABLE_TYPE_UNDEFINED
      ! Mesh element id of the polyline of each conductor.
      integer(kind=4), dimension(:), allocatable :: element_ids
      ! Path of the first conductor, one entry per cell edge.
      type(direction_t), dimension(:), allocatable :: linels
      integer(kind=4) :: contained_within_element_id = -1
      integer(kind=4) :: initial_connector_id = -1
      integer(kind=4) :: end_connector_id = -1
      ! Per unit length matrices. For unshielded cables the inductance and
      ! capacitance are the in-cell values.
      real(kind=rkind), dimension(:,:), allocatable :: inductance_per_meter
      real(kind=rkind), dimension(:,:), allocatable :: capacitance_per_meter
      real(kind=rkind), dimension(:,:), allocatable :: resistance_per_meter
      real(kind=rkind), dimension(:,:), allocatable :: conductance_per_meter
      ! Allocated only when the association overrides the resistance per
      ! meter with a total resistance for each conductor.
      real(kind=rkind), dimension(:), allocatable :: total_resistance
      type(transfer_impedance_per_meter_t) :: transfer_impedance
      real(kind=rkind) :: radius = 0.0_rkind
      type(multipolar_expansion_t), dimension(:), allocatable :: multipolar_expansion
      ! One entry per conductor.
      type(conductor_end_input_t), dimension(:), allocatable :: initial_ends, final_ends
   end type

   type, public :: wire_probe_input_t
      character(len=:), allocatable :: name
      integer(kind=4) :: probe_type = PROBE_TYPE_UNDEFINED
      real(kind=rkind), dimension(3) :: position = 0.0_rkind
      ! Polyline of the probed cable and index of the probed segment on it.
      integer(kind=4) :: element_id = -1
      integer(kind=4) :: segment_index = -1
   end type

   type, public :: wire_generator_input_t
      character(len=256) :: path_to_excitation = ""
      integer(kind=4) :: generator_type = SOURCE_TYPE_UNDEFINED
      real(kind=rkind) :: resistance = 0.0
      ! Polyline of the conductor which holds the generator, position of that
      ! conductor in its cable and index of the segment on the polyline.
      integer(kind=4) :: element_id = -1
      integer(kind=4) :: conductor = -1
      integer(kind=4) :: segment_index = -1
   end type

   type, public :: mtln_input_t
      ! Cables in input order.
      type(cable_input_t), dimension(:), allocatable :: cables
      type(connector_t), dimension(:), allocatable :: connectors
      type(wire_probe_input_t), dimension(:), allocatable :: probes
      type(wire_generator_input_t), dimension(:), allocatable :: generators
      real(kind=RKIND_TIME) :: time_step = 0.0
      integer(kind=4) :: number_of_steps = 0
   end type


contains

   logical function mtln_eq(a,b)
      class(mtln_t), intent(in) :: a,b
      integer(kind=4) :: i

      if (a%time_step /= b%time_step) then 
         mtln_eq = .false.
         return
      end if
      if (a%number_of_steps /= b%number_of_steps) then 
         mtln_eq = .false.
         return
      end if

      if (size(a%cables) /= size(b%cables)) then
         mtln_eq = .false.
         return
      end if
      do i = 1, size(a%cables)
         if (.not. a%cables(i)%ptr == b%cables(i)%ptr) then
            mtln_eq = .false.
            return
         end if
      end do

      if (size(a%probes) /= size(b%probes)) then
         mtln_eq = .false.
         return
      end if
      do i = 1, size(a%probes)
         if (.not. a%probes(i) == b%probes(i)) then
            mtln_eq = .false.
            return
         end if
      end do

      if (size(a%networks) /= size(b%networks)) then
         mtln_eq = .false.
         return
      end if
      do i = 1, size(a%networks)
         if (.not. a%networks(i) == b%networks(i)) then
            mtln_eq = .false.
            return
         end if
      end do

      mtln_eq = .true.
   end function

   elemental logical function transfer_impedance_per_meter_eq(a,b)
      class(transfer_impedance_per_meter_t), intent(in) :: a, b
      transfer_impedance_per_meter_eq = &
         (a%inductive_term == b%inductive_term) .and. &
         (a%resistive_term == b%resistive_term) .and. &
         all(a%poles == b%poles) .and. &
         all(a%residues == b%residues) .and. &
         (a%direction == b%direction)
   end function

   elemental function multipolar_coefficient_eq(a, b) result(res)
      class(multipolar_coefficient_t), intent(in) :: a, b
      logical :: res
      res = .true.
      res = res .and. (a%a == b%a)
      res = res .and. (a%b == b%b)
   end function

   elemental function field_reconstruction_eq(lhs, rhs) result (res)
      class(field_reconstruction_t), intent(in) :: lhs, rhs
      logical :: res

      res = .true.
      res = res .and. &
         lhs%inner_region_average_potential == rhs%inner_region_average_potential

      res = res .and. all(lhs%expansion_center == rhs%expansion_center)
      res = res .and. (allocated(lhs%ab) .and. allocated(rhs%ab))
      res = res .and. all(lhs%ab == rhs%ab)
      res = res .and. (allocated(lhs%conductor_potentials) .and. allocated(rhs%conductor_potentials))
      res = res .and. all(lhs%conductor_potentials == rhs%conductor_potentials)

   end function

   elemental logical function box_2d_eq(a, b) result(res)
      class(box_2d_t), intent(in) :: a, b
      res = all(a%minBound == b%minBound) .and. all(a%maxBound == b%maxBound)
   end function

   elemental function multipolar_expansion_eq(a, b) result(res)
      class(multipolar_expansion_t), intent(in) :: a, b
      logical :: res
      
      res = .true.

      res = res .and. (a%inner_region == b%inner_region)
      res = res .and. allocated(a%electric) .and. allocated(b%electric)
      res = res .and. all(a%electric == b%electric)
      res = res .and. allocated(a%magnetic) .and. allocated(b%magnetic)
      res = res .and. all(a%magnetic == b%magnetic)
   end function
   
   recursive logical function cable_eq(a,b)
      class(cable_t), intent(in) :: a, b
      integer(kind=4) :: i
      cable_eq = .true.
      cable_eq = cable_eq .and.  (a%name == b%name)
      cable_eq = cable_eq .and.  all(a%step_size == b%step_size)
      cable_eq = cable_eq .and.  size(a%segments) == size(b%segments)
      do i = 1, size(a%segments)
         cable_eq = cable_eq .and.  a%segments(i) == b%segments(i)
      end do

      if (associated(a%initial_connector) .and. associated(b%initial_connector)) then
         cable_eq = cable_eq .and. (a%initial_connector == b%initial_connector)
      else if (.not. associated(a%initial_connector) .and. .not. associated(b%initial_connector)) then
         cable_eq = cable_eq .and. .true.
      else
         cable_eq = cable_eq .and. .false.
      end if
      if (associated(a%end_connector) .and. associated(b%end_connector)) then
         cable_eq = cable_eq .and. (a%end_connector == b%end_connector)
      else if (.not. associated(a%end_connector) .and. .not. associated(b%end_connector)) then
         cable_eq = cable_eq .and. .true.
      else
         cable_eq = cable_eq .and. .false.
      end if

      select type(a)
      type is(shielded_multiwire_t)
         select type(b)
         type is(shielded_multiwire_t)
            cable_eq = cable_eq .and.  all(a%inductance_per_meter == b%inductance_per_meter)
            cable_eq = cable_eq .and.  all(a%capacitance_per_meter == b%capacitance_per_meter)
            cable_eq = cable_eq .and.  all(a%resistance_per_meter == b%resistance_per_meter)
            cable_eq = cable_eq .and.  all(a%conductance_per_meter == b%conductance_per_meter)
            cable_eq = cable_eq .and.  (a%transfer_impedance == b%transfer_impedance)
            cable_eq = cable_eq .and.  (a%conductor_in_parent == b%conductor_in_parent)
            
            if (associated(a%parent_cable) .and. associated(b%parent_cable)) then
               cable_eq = cable_eq .and. (a%parent_cable == b%parent_cable)
            else if (.not. associated(a%parent_cable) .and. .not. associated(b%parent_cable)) then
               cable_eq = cable_eq .and. .true.
            else
               cable_eq = cable_eq .and. .false.
            end if
         type is(unshielded_multiwire_t)
            cable_eq = .false.
         end select
      type is(unshielded_multiwire_t)
         select type(b)
         type is(unshielded_multiwire_t)
            cable_eq = cable_eq .and.  all(a%multipolar_expansion == b%multipolar_expansion)
            cable_eq = cable_eq .and.  all(a%cell_inductance_per_meter == b%cell_inductance_per_meter)
            cable_eq = cable_eq .and.  all(a%cell_capacitance_per_meter == b%cell_capacitance_per_meter)
         type is(shielded_multiwire_t)
            cable_eq = .false.
         end select
      end select


   end function

   elemental logical function connector_eq(a,b)
      class(connector_t), intent(in) :: a, b
      connector_eq = &
         (a%id == b%id) .and. &
         all((a%resistances == b%resistances)) .and. &
         all((a%transfer_impedances_per_meter == b%transfer_impedances_per_meter))
   end function


   logical function wire_source_eq(a,b)
      class(parsed_generator_t), intent(in) :: a, b
      wire_source_eq = &
         (a%path_to_excitation == b%path_to_excitation) .and. &
         (a%generator_type == b%generator_type) .and. &
         (a%resistance == b%resistance) .and. &
         (a%elementIndex == b%elementIndex)
      if (.not. associated(a%attached_to_cable) .or. .not. associated(b%attached_to_cable)) then 
         wire_source_eq = wire_source_eq .and. .false.
      else 
         wire_source_eq = wire_source_eq .and. (a%attached_to_cable == b%attached_to_cable)
      end if

   end function

   elemental logical function termination_eq(a, b)
      class(termination_t), intent(in) :: a
      type(termination_t), intent(in) :: b
      termination_eq = &
         (a%termination_type == b%termination_type) .and. &
         (a%resistance == b%resistance) .and. &
         (a%inductance == b%inductance) .and. &
         (a%capacitance == b%capacitance) .and. &
         a%source%path_to_excitation == b%source%path_to_excitation .and. &
         a%source%source_type == b%source%source_type
   end function

   logical function probe_eq(a,b)
      class(probe_t), intent(in) :: a,b
      probe_eq = &
         (a%elementIndex == b%elementIndex) .and. &
         (a%probe_type == b%probe_type) .and. &
         (a%probe_name == b%probe_name) .and. &
         all(a%probe_position == b%probe_position)


      if (.not. associated(a%attached_to_cable) .and. .not. associated(b%attached_to_cable)) then
         probe_eq = probe_eq .and. .true.
      else if ((associated(a%attached_to_cable) .and. .not. associated(b%attached_to_cable)) .or. &
         (.not. associated(a%attached_to_cable) .and. associated(b%attached_to_cable))) then
         probe_eq = probe_eq .and. .false.
      else
         probe_eq = probe_eq .and. (a%attached_to_cable == b%attached_to_cable)
      end if
   end function

   logical function terminal_node_eq(a, b)
      class(terminal_node_t), intent(in) :: a, b

      terminal_node_eq = &
         (a%conductor_in_cable == b%conductor_in_cable) .and. &
         (a%side == b%side) .and. &
         (a%termination == b%termination)

      if (.not. associated(a%belongs_to_cable) .and. .not. associated(b%belongs_to_cable)) then
         terminal_node_eq = terminal_node_eq .and. .true.
      else if ((associated(a%belongs_to_cable) .and. .not. associated(b%belongs_to_cable)) .or. &
         (.not. associated(a%belongs_to_cable) .and. associated(b%belongs_to_cable))) then
         terminal_node_eq = terminal_node_eq .and. .false.
      else
         terminal_node_eq = terminal_node_eq .and. (a%belongs_to_cable == b%belongs_to_cable)
      end if

   end function

   logical function terminal_connection_eq(a,b)
      class(terminal_connection_t), intent(in) :: a,b
      integer(kind=4) :: i
      if (size(a%nodes) /= size(b%nodes)) then
         terminal_connection_eq = .false.
         return
      end if
      do i = 1, size(a%nodes)
         if (.not. (a%nodes(i) == b%nodes(i))) then
            terminal_connection_eq = .false.
            return
         end if
      end do
      terminal_connection_eq = .true.
   end function

   logical function terminal_network_eq(a,b)
      class(terminal_network_t), intent(in) :: a,b
      integer(kind=4) :: i
      if (size(a%connections) /= size(b%connections)) then
         terminal_network_eq = .false.
         return
      end if
      do i = 1, size(a%connections)
         if (.not. (a%connections(i) == b%connections(i))) then
            terminal_network_eq = .false.
            return
         end if
      end do
      terminal_network_eq = .true.
   end function


   subroutine terminal_connection_add_node(this, node)
      class(terminal_connection_t) :: this
      type(terminal_node_t) :: node
      type(terminal_node_t), dimension(:), allocatable :: newNodes
      integer(kind=4) :: newNodesSize

      if (.not. allocated(this%nodes))  allocate(this%nodes(0))

      allocate(newNodes(size(this%nodes) + 1))
      newNodesSize = size(newNodes)
      newNodes(1:newNodesSize-1) = this%nodes
      newNodes(newNodesSize) = node
      call MOVE_ALLOC(from=newNodes, to=this%nodes)

   end subroutine

   function has_transfer_impedance(this) result(res)
      class(transfer_impedance_per_meter_t) :: this
      logical :: res
      res = (this%resistive_term /= 0) .or. (this%inductive_term /= 0) .or. &
         (size(this%poles) /= 0) .or. (size(this%residues) /= 0)
   end function

   subroutine terminal_network_add_connection(this, connection)
      class(terminal_network_t) :: this
      type(terminal_connection_t) :: connection
      type(terminal_connection_t), dimension(:), allocatable :: newConnections
      integer(kind=4) :: newConnectionsSize

      if (.not. allocated(this%connections))  allocate(this%connections(0))

      allocate(newConnections(size(this%connections) + 1))
      newConnectionsSize = size(newConnections)
      newConnections(1:newConnectionsSize-1) = this%connections
      newConnections(newConnectionsSize) = connection
      call MOVE_ALLOC(from=newConnections, to=this%connections)
   end subroutine

end module
