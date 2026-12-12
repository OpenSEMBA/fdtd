module mtln_build_m
   ! Builds the MTLN problem (mtln_t) from the MTLN description read from the
   ! input file (mtln_input_t). This is the initialization work which does not
   ! belong to the parser: cable segments and step sizes from the grid,
   ! links between cables, connectors, probes and generators, and the grouping
   ! of conductor ends into terminal networks.

   use FDETYPES_m, only: RKIND, BUFSIZE
   use NFDETypes_m, only: Desplazamiento_t
   use mtln_types_m
   use Report_m, only: log_msg, LOG_ERROR
   use fhash, only: fhash_tbl_t, key => fhash_key

   implicit none

   private

   public :: build_mtln

   ! Grid steps of each axis, indexed from 0 to the number of cells - 1.
   type :: grid_steps_t
      real(kind=RKIND), dimension(:), allocatable :: x, y, z
   end type

   ! A conductor end while ends are grouped into networks.
   type :: network_node_t
      type(terminal_node_t) :: node
      integer :: cId
      real(kind=RKIND), dimension(3) :: position
   end type

contains

   function build_mtln(input, grid) result(mtln)
      type(mtln_input_t), intent(in) :: input
      type(Desplazamiento_t), intent(in) :: grid
      type(mtln_t) :: mtln

      type(fhash_tbl_t) :: elemIdToPosition, elemIdToCable, connIdToConnector
      type(grid_steps_t) :: steps
      class(cable_t), pointer :: ptr
      integer :: i

      allocate(mtln%connectors(size(input%connectors)))
      do i = 1, size(input%connectors)
         mtln%connectors(i) = input%connectors(i)
         call connIdToConnector%set(key(input%connectors(i)%id), i)
      end do

      if (size(input%cables) == 0) then
         mtln%time_step = 0
         mtln%number_of_steps = 0
         allocate(mtln%cables(0))
         allocate(mtln%probes(0))
         allocate(mtln%networks(0))
         return
      end if

      mtln%n_unsh = count(input%cables%cable_type == CABLE_TYPE_UNSHIELDED_MULTIWIRE .or. &
                         input%cables%cable_type == CABLE_TYPE_WIRE)
      mtln%n_sh = count(input%cables%cable_type == CABLE_TYPE_SHIELDED_MULTIWIRE)

      mtln%time_step = input%time_step
      mtln%number_of_steps = input%number_of_steps

      steps = buildGridSteps(grid)

      allocate(mtln%cables(size(input%cables)))
      do i = 1, size(input%cables)
         mtln%cables(i)%ptr => buildCable(input%cables(i))
         call addElemIdToCableMap(elemIdToCable, input%cables(i)%element_ids, i)
         call addElemIdToPositionMap(elemIdToPosition, input%cables(i)%element_ids)
      end do
      do i = 1, size(input%cables)
         ptr => mtln%cables(i)%ptr
         select type(ptr)
         type is(shielded_multiwire_t)
            ptr%parent_cable => findParentCable(input%cables(i))
            ptr%conductor_in_parent = findConductorInParent(input%cables(i))
         end select
      end do

      mtln%wireGenerators = buildWireGenerators()
      mtln%probes = buildProbes()
      mtln%networks = buildNetworks()

   contains

      function buildCable(input_cable) result(res)
         type(cable_input_t), intent(in) :: input_cable
         class(cable_t), pointer :: res
         character(len=BUFSIZE) :: tagLabel
         type(segment_t), dimension(:), allocatable :: cable_segments
         real(kind=RKIND), dimension(:), allocatable :: cable_step_size
         real(kind=RKIND) :: totalLength

         cable_segments = buildSegments(input_cable%linels)
         cable_step_size = buildStepSize(cable_segments)
         totalLength = sum(cable_step_size)
         select case (input_cable%cable_type)
         case (CABLE_TYPE_SHIELDED_MULTIWIRE)
            allocate(shielded_multiwire_t :: res)
            select type(res)
            type is(shielded_multiwire_t)
               res%transfer_impedance = input_cable%transfer_impedance
               res%inductance_per_meter = input_cable%inductance_per_meter
               res%capacitance_per_meter = input_cable%capacitance_per_meter
               res%resistance_per_meter = input_cable%resistance_per_meter
               res%conductance_per_meter = input_cable%conductance_per_meter
               if (allocated(input_cable%total_resistance)) then
                  res%resistance_per_meter = diagonalMatrix(input_cable%total_resistance / totalLength)
               end if
            end select
         case (CABLE_TYPE_UNSHIELDED_MULTIWIRE, CABLE_TYPE_WIRE)
            allocate(unshielded_multiwire_t :: res)
            select type(res)
            type is(unshielded_multiwire_t)
               if (allocated(input_cable%inductance_per_meter)) then
                  res%cell_inductance_per_meter = input_cable%inductance_per_meter
               end if
               if (allocated(input_cable%capacitance_per_meter)) then
                  res%cell_capacitance_per_meter = input_cable%capacitance_per_meter
               end if
               if (allocated(input_cable%multipolar_expansion)) then
                  res%multipolar_expansion = input_cable%multipolar_expansion
               end if
               res%radius = input_cable%radius
               res%resistance_per_meter = input_cable%resistance_per_meter
               res%conductance_per_meter = input_cable%conductance_per_meter
               if (allocated(input_cable%total_resistance)) then
                  res%resistance_per_meter = diagonalMatrix(input_cable%total_resistance / totalLength)
               end if
               write(tagLabel, '(i10)') input_cable%element_ids(1)
               res%tag = trim(adjustl(tagLabel))
            end select
         case default
            call log_msg(LOG_ERROR, 'MTLN', "Error building cable: cable type is not valid")
         end select
         res%initial_connector => findConnectorWithId(input_cable%initial_connector_id)
         res%end_connector => findConnectorWithId(input_cable%end_connector_id)
         res%name = input_cable%name
         res%segments = cable_segments
         res%n_segments = size(cable_segments)
         res%step_size = cable_step_size
      end function

      function buildSegments(linels) result(res)
         type(direction_t), dimension(:), intent(in) :: linels
         type(segment_t), dimension(:), allocatable :: res
         integer :: i, prevOr

         prevOr = 0
         allocate(res(size(linels)))
         do i = 1, size(linels)
            res(i)%x = linels(i)%x
            res(i)%y = linels(i)%y
            res(i)%z = linels(i)%z
            res(i)%orientation = linels(i)%orientation
            if (prevOr == abs(res(i)%orientation)) then
               res(i)%dualBox = res(i-1)%dualBox
               res(i)%d1 = res(i-1)%d1
               res(i)%d2 = res(i-1)%d2
            else
               select case(abs(res(i)%orientation))
               case(DIRECTION_X_POS)
                  res(i)%dualBox = getDualBoxYZ(res(i))
                  res(i)%d1 = steps%y(res(i)%y-1)
                  res(i)%d2 = steps%z(res(i)%z-1)
               case(DIRECTION_Y_POS)
                  res(i)%dualBox = getDualBoxZX(res(i))
                  res(i)%d1 = steps%z(res(i)%z-1)
                  res(i)%d2 = steps%x(res(i)%x-1)
               case(DIRECTION_Z_POS)
                  res(i)%dualBox = getDualBoxXY(res(i))
                  res(i)%d1 = steps%x(res(i)%x-1)
                  res(i)%d2 = steps%y(res(i)%y-1)
               end select
            end if
            prevOr = abs(res(i)%orientation)
         end do
      end function

      function getDualBoxYZ(segment) result(res)
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: y0, y1, z0, z1

         y0 = clip(segment%y-1, 0, size(steps%y)-1)
         y1 = clip(segment%y,   0, size(steps%y)-1)
         z0 = clip(segment%z-1, 0, size(steps%z)-1)
         z1 = clip(segment%z,   0, size(steps%z)-1)

         res%minBound = [-0.5 * steps%y(y0), -0.5 * steps%z(z0)]
         res%maxBound = [ 0.5 * steps%y(y1),  0.5 * steps%z(z1)]
      end function

      function getDualBoxXY(segment) result(res)
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: x0, x1, y0, y1

         x0 = clip(segment%x-1, 0, size(steps%x)-1)
         x1 = clip(segment%x,   0, size(steps%x)-1)
         y0 = clip(segment%y-1, 0, size(steps%y)-1)
         y1 = clip(segment%y,   0, size(steps%y)-1)

         res%minBound = [-0.5 * steps%x(x0), -0.5 * steps%y(y0)]
         res%maxBound = [ 0.5 * steps%x(x1),  0.5 * steps%y(y1)]
      end function

      function getDualBoxZX(segment) result(res)
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: z0, z1, x0, x1

         z0 = clip(segment%z-1, 0, size(steps%z)-1)
         z1 = clip(segment%z,   0, size(steps%z)-1)
         x0 = clip(segment%x-1, 0, size(steps%x)-1)
         x1 = clip(segment%x,   0, size(steps%x)-1)

         res%minBound = [-0.5 * steps%z(z0), -0.5 * steps%x(x0)]
         res%maxBound = [ 0.5 * steps%z(z1),  0.5 * steps%x(x1)]
      end function

      function buildStepSize(segments) result(res)
         type(segment_t), dimension(:), intent(in) :: segments
         real(kind=RKIND), dimension(:), allocatable :: res
         integer :: i
         allocate(res(size(segments)))
         do i = 1, size(segments)
            select case(abs(segments(i)%orientation))
            case(DIRECTION_X_POS)
               res(i) = steps%x(segments(i)%x)
            case(DIRECTION_Y_POS)
               res(i) = steps%y(segments(i)%y)
            case(DIRECTION_Z_POS)
               res(i) = steps%z(segments(i)%z)
            end select
         end do
      end function

      function findConnectorWithId(conn_id) result(res)
         integer, intent(in) :: conn_id
         type(connector_t), pointer :: res
         integer :: conn_index, stat
         res => null()
         if (conn_id == -1) return
         call connIdToConnector%get(key(conn_id), value=conn_index, stat=stat)
         if (stat == 0) res => mtln%connectors(conn_index)
      end function

      function findParentCable(input_cable) result(res)
         type(cable_input_t), intent(in) :: input_cable
         class(cable_t), pointer :: res
         integer :: cable_index, stat

         res => null()
         if (input_cable%contained_within_element_id == -1) return
         call elemIdToCable%get(key(input_cable%contained_within_element_id), value=cable_index, stat=stat)
         if (stat == 0) res => mtln%cables(cable_index)%ptr
      end function

      function findConductorInParent(input_cable) result(res)
         type(cable_input_t), intent(in) :: input_cable
         integer :: res
         integer :: stat

         res = 0
         if (input_cable%contained_within_element_id == -1) return
         call elemIdToPosition%get(key(input_cable%contained_within_element_id), value=res, stat=stat)
         if (stat /= 0) res = 0
      end function

      function cableOfElement(elemId) result(ptr)
         integer, intent(in) :: elemId
         class(cable_t), pointer :: ptr
         integer :: cable_index, stat
         ptr => null()
         call elemIdToCable%get(key(elemId), value=cable_index, stat=stat)
         if (stat == 0) ptr => mtln%cables(cable_index)%ptr
      end function

      function simulationFinalTime() result(t)
         real(kind=RKIND) :: t
         t = mtln%time_step*mtln%number_of_steps
      end function

      function buildWireGenerators() result(gens)
         type(parsed_generator_t), dimension(:), allocatable :: gens
         integer :: i
         allocate(gens(size(input%generators)))
         do i = 1, size(input%generators)
            gens(i)%generator_type = input%generators(i)%generator_type
            gens(i)%resistance = input%generators(i)%resistance
            gens(i)%path_to_excitation = input%generators(i)%path_to_excitation
            gens(i)%sim_final_time = simulationFinalTime()
            gens(i)%conductor = input%generators(i)%conductor
            gens(i)%elementIndex = input%generators(i)%segment_index
            gens(i)%attached_to_cable => cableOfElement(input%generators(i)%element_id)
         end do
      end function

      function buildProbes() result(probes)
         type(probe_t), dimension(:), allocatable :: probes
         class(cable_t), pointer :: cable_ptr, aux_ptr
         logical :: parent_cable_found
         integer :: i

         allocate(probes(size(input%probes)))
         do i = 1, size(input%probes)
            probes(i)%probe_name = input%probes(i)%name
            probes(i)%probe_type = input%probes(i)%probe_type
            probes(i)%probe_position = input%probes(i)%position
            probes(i)%elementIndex = input%probes(i)%segment_index

            ! Probes are attached to the outermost cable which contains the probed one.
            cable_ptr => cableOfElement(input%probes(i)%element_id)
            parent_cable_found = .false.
            do while (.not. parent_cable_found)
               select type(cable_ptr)
               type is(shielded_multiwire_t)
                  if (associated(cable_ptr%parent_cable)) then
                     aux_ptr => cable_ptr%parent_cable
                  else
                     parent_cable_found = .true.
                  end if
               type is(unshielded_multiwire_t)
                  parent_cable_found = .true.
               end select
               if (.not. parent_cable_found) then
                  cable_ptr => aux_ptr
               end if
            end do
            probes(i)%attached_to_cable => cable_ptr
         end do
      end function

      function buildNetworks() result(networks)
         type(terminal_network_t), dimension(:), allocatable :: networks
         type(network_node_t), dimension(:), allocatable :: nodes
         real(kind=RKIND), dimension(:,:), allocatable :: positions
         integer, parameter :: CABLE_TYPES_IN_NETWORK_ORDER(3) = &
            [CABLE_TYPE_UNSHIELDED_MULTIWIRE, CABLE_TYPE_SHIELDED_MULTIWIRE, CABLE_TYPE_WIRE]
         integer :: i, j, t

         allocate(nodes(0))
         allocate(positions(3, 0))
         do t = 1, size(CABLE_TYPES_IN_NETWORK_ORDER)
            do i = 1, size(input%cables)
               if (input%cables(i)%cable_type /= CABLE_TYPES_IN_NETWORK_ORDER(t)) cycle
               associate(c => input%cables(i))
                  do j = 1, size(c%element_ids)
                     nodes = [nodes, buildNode(c%initial_ends(j), TERMINAL_NODE_SIDE_INI, j, c%element_ids(j))]
                     nodes = [nodes, buildNode(c%final_ends(j), TERMINAL_NODE_SIDE_END, j, c%element_ids(j))]
                     call updateListOfNetworksPositions(positions, c%initial_ends(j)%position, c%final_ends(j)%position)
                  end do
               end associate
            end do
         end do

         allocate(networks(size(positions, 2)))
         do i = 1, size(positions, 2)
            networks(i) = buildNetwork(positions(:, i), nodes, i)
         end do
      end function

      function buildNode(conductor_end, side, conductor, elemId) result(res)
         type(conductor_end_input_t), intent(in) :: conductor_end
         integer, intent(in) :: side, conductor, elemId
         type(network_node_t) :: res

         res%node%termination = conductor_end%termination
         if (res%node%termination%source%source_type /= SOURCE_TYPE_UNDEFINED) then
            res%node%termination%source%sim_final_time = simulationFinalTime()
         end if
         res%node%side = side
         res%node%conductor_in_cable = conductor
         res%node%belongs_to_cable => cableOfElement(elemId)
         res%cId = conductor_end%coordinate_id
         res%position = conductor_end%position
      end function

   end function

   function buildGridSteps(grid) result(res)
      type(Desplazamiento_t), intent(in) :: grid
      type(grid_steps_t) :: res
      call copyAndEnlargeSteps(res%x, grid%desX, grid%mX2)
      call copyAndEnlargeSteps(res%y, grid%desY, grid%mY2)
      call copyAndEnlargeSteps(res%z, grid%desZ, grid%mZ2)
   end function

   subroutine copyAndEnlargeSteps(copy, d, n)
      real(kind=RKIND), dimension(:), allocatable, intent(out) :: copy
      real(kind=RKIND), dimension(:), pointer, intent(in) :: d
      integer, intent(in) :: n
      allocate(copy(0:n-1))
      if (size(d) == 1) then
         copy(:) = d(1)
      else
         copy(:) = d
      end if
   end subroutine

   pure integer function clip(i, lo, hi)
      integer, intent(in) :: i, lo, hi
      clip = max(lo, min(i, hi))
   end function clip

   function diagonalMatrix(vector) result(res)
      real(kind=RKIND), dimension(:), intent(in) :: vector
      real(kind=RKIND), dimension(:, :), allocatable :: res
      integer :: i
      allocate(res(size(vector), size(vector)), source = 0.0_RKIND)
      do i = 1, size(vector)
         res(i,i) = vector(i)
      end do
   end function

   subroutine addElemIdToCableMap(map, elemIds, cable_index)
      type(fhash_tbl_t), intent(inout) :: map
      integer, dimension(:), intent(in) :: elemIds
      integer, intent(in) :: cable_index
      integer :: i
      do i = 1, size(elemIds)
         call map%set(key(elemIds(i)), cable_index)
      end do
   end subroutine

   subroutine addElemIdToPositionMap(map, elemIds)
      type(fhash_tbl_t), intent(inout) :: map
      integer, dimension(:), intent(in) :: elemIds
      integer :: i
      do i = 1, size(elemIds)
         call map%set(key(elemIds(i)), i)
      end do
   end subroutine

   ! Appends the end points of a conductor to the list of network positions
   ! if they are not in it yet.
   subroutine updateListOfNetworksPositions(positions, position_ini, position_end)
      real(kind=RKIND), dimension(:,:), allocatable, intent(inout) :: positions
      real(kind=RKIND), dimension(3), intent(in) :: position_ini, position_end
      logical :: found_ini, found_end
      integer :: i

      found_ini = .false.
      found_end = .false.
      do i = 1, size(positions, 2)
         if (all(positions(:, i) == position_ini)) found_ini = .true.
         if (all(positions(:, i) == position_end)) found_end = .true.
      end do

      if (.not. found_ini) positions = reshape([positions, position_ini], [3, size(positions, 2) + 1])
      if (.not. found_end) positions = reshape([positions, position_end], [3, size(positions, 2) + 1])
   end subroutine

   function buildNetwork(network_position, nodes, network_index) result(res)
      real(kind=RKIND), dimension(3), intent(in) :: network_position
      type(network_node_t), dimension(:), intent(in) :: nodes
      integer, intent(in) :: network_index
      type(terminal_network_t) :: res
      type(network_circuit_t), dimension(:), allocatable :: network_circuits
      type(network_node_t), dimension(:), allocatable :: network_nodes
      integer, dimension(:), allocatable :: node_ids
      integer :: i

      network_nodes = filterNetworkNodesByPosition(nodes, network_position)
      node_ids = buildListOfNodeIds(network_nodes)

      network_circuits = buildNetworkCircuits(network_nodes, node_ids, network_index)

      do i = 1, size(node_ids)
         call res%add_connection(buildConnection(node_ids(i), network_nodes, network_circuits))
      end do
   end function

   function buildNetworkCircuits(nodes, node_ids, network_index) result(res)
      type(network_node_t), dimension(:), intent(in) :: nodes
      integer, dimension(:), intent(in) :: node_ids
      integer, intent(in) :: network_index
      type(network_circuit_t), dimension(:), allocatable :: res
      type(network_node_t), dimension(:), allocatable :: subckt_filtered_nodes, id_filtered_nodes
      character(20) :: elementIndex
      integer :: i, n

      n = 0
      subckt_filtered_nodes = filterNetworkNodesByNetworkCircuit(nodes)
      do i = 1, size(node_ids)
         id_filtered_nodes = filterNetworkNodesById(subckt_filtered_nodes, node_ids(i))
         if (size(id_filtered_nodes) /= 0) n = n + 1
      end do
      write(elementIndex, '(I0)') network_index

      allocate(res(n))
      n = 1
      do i = 1, size(node_ids)
         id_filtered_nodes = filterNetworkNodesById(subckt_filtered_nodes, node_ids(i))
         if (size(id_filtered_nodes) /= 0) then
            res(n)%nodeId = id_filtered_nodes(1)%cId
            res(n)%model_name = trim(id_filtered_nodes(1)%node%termination%model%name)
            res(n)%model_file = trim(id_filtered_nodes(1)%node%termination%model%file)
            res(n)%circuit_name =  'subckt_' // trim(res(n)%model_file)//'_'// trim(adjustl(elementIndex))
            res(n)%number_of_nodes = readNumberOfNodes(res(n)%model_file,res(n)%model_name)
            if (res(n)%number_of_nodes == 0) call log_msg(LOG_ERROR, 'MTLN', 'Problem in network model. No ports detected')
            n = n + 1
         end if
      end do
   end function

   ! Number of ports of the .subckt called model_name in the SPICE file
   ! model_file, or 0 if it cannot be found.
   function readNumberOfNodes(model_file, model_name) result(res)
      character(len=*), intent(in) :: model_file
      character(len=*), intent(in) :: model_name
      integer :: res

      character(len=BUFSIZE) :: line
      character(len=:), allocatable :: line_trim
      character(len=BUFSIZE), allocatable, dimension(:) :: words
      integer :: io
      res = 0
      open(unit=1, file = model_file, status='old', action='read', iostat=io)
      if (io /= 0) return
      do
         read(1, '(A)', iostat=io) line
         if (io /= 0) exit
         line_trim = adjustl(line)
         if (len_trim(line_trim) == 0) cycle
         if (line_trim(1:1) == '*') cycle
         call splitLineIntoWords(line_trim, words)
         if (size(words) >= 2) then
            if (to_upper(words(1)) == '.SUBCKT' .and. &
                trim(words(2)) == trim(model_name)) then
                  res = size(words) -2
                  exit
            end if
         end if
      end do
      close(1)
   end function

   subroutine splitLineIntoWords(line, words)
      character(len=*), intent(in) :: line
      character(len=BUFSIZE), allocatable, dimension(:), intent(out) :: words

      integer :: lenstr, i, start, nwords, wlen

      lenstr = len_trim(line)
      nwords = 0
      i = 1
      ! First pass: count words
      do while (i <= lenstr)
         do while (i <= lenstr .and. (line(i:i) == ' ' .or. line(i:i) == achar(9)))
            i = i + 1
         end do
         if (i > lenstr) exit
         nwords = nwords + 1
         do while (i <= lenstr .and. (line(i:i) /= ' ' .and. line(i:i) /= achar(9)))
            i = i + 1
         end do
      end do

      if (nwords == 0) then
         allocate(words(0))
         return
      end if

      allocate(words(nwords))
      i = 1
      start = 1
      nwords = 0
      do while (i <= lenstr)
         do while (i <= lenstr .and. (line(i:i) == ' ' .or. line(i:i) == achar(9)))
            i = i + 1
         end do
         if (i > lenstr) exit
         start = i
         do while (i <= lenstr .and. (line(i:i) /= ' ' .and. line(i:i) /= achar(9)))
            i = i + 1
         end do
         wlen = i - start
         nwords = nwords + 1
         words(nwords) = line(start:start+wlen-1)
      end do
   end subroutine

   pure function to_upper(str) result(res)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: res
      integer :: i
      res = str
      do i = 1, len(str)
         if (res(i:i) >= 'a' .and. res(i:i) <= 'z') then
            res(i:i) = achar(iachar(res(i:i)) - 32)
         end if
      end do
   end function

   function buildListOfNodeIds(network_nodes) result(res)
      type(network_node_t), dimension(:), intent(in) :: network_nodes
      integer, dimension(:), allocatable :: res
      integer :: i
      allocate(res(0))
      do i = 1, size(network_nodes)
         if (findloc(res, network_nodes(i)%cId, 1) == 0) res = [res, network_nodes(i)%cId]
      end do
   end function

   function filterNetworkNodesByPosition(nodes, network_position) result(res)
      type(network_node_t), dimension(:), intent(in) :: nodes
      real(kind=RKIND), dimension(3), intent(in) :: network_position
      type(network_node_t), dimension(:), allocatable :: res
      integer :: i, n
      n = 0
      do i = 1, size(nodes)
         if (all(nodes(i)%position == network_position)) then
            n = n + 1
         end if
      end do
      allocate(res(n))
      n = 1
      do i = 1, size(nodes)
         if (all(nodes(i)%position == network_position)) then
            res(n) = nodes(i)
            n = n + 1
         end if
      end do
   end function

   function filterNetworkNodesById(nodes, cId) result(res)
      type(network_node_t), dimension(:), intent(in) :: nodes
      integer, intent(in) :: cId
      type(network_node_t), dimension(:), allocatable :: res
      integer :: i, n
      n = 0
      do i = 1, size(nodes)
         if (nodes(i)%cId == cId) then
            n = n + 1
         end if
      end do
      allocate(res(n))
      n = 1
      do i = 1, size(nodes)
         if (nodes(i)%cId == cId) then
            res = nodes(i)
            n = n + 1
         end if
      end do
   end function

   function filterNetworkNodesByNetworkCircuit(nodes) result(res)
      type(network_node_t), dimension(:), intent(in) :: nodes
      type(network_node_t), dimension(:), allocatable :: res
      integer :: i, n
      n = 0
      do i = 1, size(nodes)
         if (nodes(i)%node%termination%termination_type == TERMINATION_NETWORK) then
            n = n + 1
         end if
      end do
      allocate(res(n))
      n = 1
      do i = 1, size(nodes)
         if (nodes(i)%node%termination%termination_type == TERMINATION_NETWORK) then
            res = nodes(i)
            n = n + 1
         end if
      end do
   end function

   function buildConnection(node_id, network_nodes, network_circuits) result (res)
      integer, intent(in) :: node_id
      type(network_node_t), dimension(:), intent(in) :: network_nodes
      type(network_circuit_t), dimension(:), intent(in) :: network_circuits
      type(terminal_connection_t) :: res
      integer :: i
      do i = 1, size(network_nodes)
         if (network_nodes(i)%cId == node_id) then
            call res%add_node(network_nodes(i)%node)
         end if
      end do
      do i = 1, size(network_circuits)
         if (network_circuits(i)%nodeId == node_id) then
            res%network_circuit = network_circuits(i)
         end if
      end do
   end function

end module mtln_build_m
