module smbjson_m

#ifdef CompileWithSMBJSON
   use NFDETypes_m
#ifdef CompileWithMTLN
   use mtln_types_m
#endif

   use NFDETypes_extension_m
   use smbjson_labels_m
   use mesh_m
   use parser_tools_m
   use idchildtable_m

   use Report_m

   use json_module
   use json_kinds

   use conformal_types_m
   use conformal_m, only: validateConformalSurface, validateConformalVolume, validateClosedSurfaceTopology

   use, intrinsic :: iso_fortran_env , only: error_unit

   implicit none

   integer, private, parameter :: MAX_LINE = BUFSIZE
   character(len=*), parameter :: TAG_MATERIAL = 'material'
   character(len=*), parameter :: TAG_LAYER = 'layer'

   type, public :: parser_t
      private
      character(len=:), allocatable :: filename
      type(json_file), pointer :: jsonfile => null()
      type(json_core), pointer :: core => null()
      type(json_value), pointer :: root => null()
      type(mesh_t) :: mesh
      type(IdChildTable_t) :: matTable, elementTable
      logical, public :: isInitialized = .false.

   contains
      procedure :: readProblemDescription
      procedure :: readMesh

#ifdef CompileWithMTLN
      procedure :: readMTLN
#endif

      ! private
      procedure, private :: readAdditionalArguments
      procedure, private :: readGeneral
      procedure, private :: readGrid
      procedure, private :: readMediaMatrix
      procedure, private :: readBackgroundMaterial
      procedure, private :: readPECRegions
      procedure, private :: readPMCRegions
      procedure, private :: readDielectricRegions
      procedure, private :: readDispersiveMaterials
      procedure, private :: readLossyThinSurfaces
      procedure, private :: readBoundary
      procedure, private :: readPlanewaves
      procedure, private :: readNodalSources
      procedure, private :: readProbes
      procedure, private :: readMoreProbes
      procedure, private :: readBlockProbes
      procedure, private :: readVolumicProbes
      procedure, private :: readThinWires
      procedure, private :: readThinSlots
      procedure, private :: readConformalRegions
      !
      !
      procedure, private :: getLogicalAt
      procedure, private :: getIntAt
      procedure, private :: getIntsAt
      procedure, private :: getRealAt
      procedure, private :: getRealsAt
      procedure, private :: getMatrixAt
      procedure, private :: getStrAt
      procedure, private :: existsAt
      procedure, private :: dimensionAt
      procedure, private :: getDomain
      procedure, private :: buildPECPMCRegions
      procedure, private :: getMaterialAssociations
      procedure, private :: parseMaterialAssociation
      procedure, private :: matAssToCoords
      procedure, private :: buildTagName
      procedure, private :: jsonValueFilterByKeyValue
      procedure, private :: jsonValueFilterByKeyValues
      procedure, private :: getSingleVolumeInElementsIds
   end type
   interface parser_t
      module procedure parser_ctor
   end interface

   type, private :: thinwiretermination_t
      integer :: terminationType
      real(kind=RKIND) :: r, l, c
   end type

   type, private :: generator_description_t
      character(:), allocatable :: srctype, srcfile
      real :: multiplier
   end type

   type, private :: materialAssociation_t
      ! Common fields
      character(:), allocatable :: name
      integer :: materialId
      integer, dimension(:), allocatable :: elementIds
      character(len=:), allocatable :: matAssType
      ! Cable specific fields.
      integer :: initialTerminalId = -1
      integer :: endTerminalId = -1
      integer :: initialConnectorId = -1
      integer :: endConnectorId = -1
      integer :: containedWithinElementId = -1
      ! Optional total resistance override (replaces resistancePerMeter from material).
      real(kind=RKIND), dimension(:), allocatable :: totalResistance
      logical :: hasTotalResistance = .false.
   end type

   type, private :: domain_t
      real(kind=RKIND) :: tstart = 0.0_RKIND, tstop = 0.0_RKIND, tstep = 0.0_RKIND
      real(kind=RKIND) :: fstart = 0.0_RKIND, fstop = 0.0_RKIND
      real(kind=RKIND) :: fstep = 0.0_RKIND
      ! integer :: fstep = 0
      character(len=:), allocatable :: filename
      integer :: type1 = NP_T1_PLAIN, type2 = NP_T2_TIME
      logical :: isLogarithmicFrequencySpacing = .false.
   end type
contains
   function parser_ctor(filename) result(res)
      type(parser_t) :: res
      character(len=*), intent(in) :: filename
      res%filename = filename

      allocate(res%jsonfile)
      call res%jsonfile%initialize()
      if (res%jsonfile%failed()) then
         call log_msg(LOG_FATAL, 'SMBJSON', "Failed to initialize JSONfile")
      end if

      call res%jsonfile%load(filename = res%filename)
      if (res%jsonfile%failed()) then
         call log_msg(LOG_FATAL, 'SMBJSON', "Failed to load JSON file: "//res%filename)
      end if

      allocate(res%core)
      call res%jsonfile%get_core(res%core)
      call res%jsonfile%get('.', res%root)

      res%isInitialized = .true.
   end function

   function readProblemDescription(this) result (res)
      class(parser_t) :: this
      type(Parseador_t) :: res
      integer :: stat 

      if (.not. this%isInitialized .or. .not. associated(this%core) .or. .not. associated(this%root)) then
         call log_msg(LOG_FATAL, 'SMBJSON', 'smbjson: parser is not initialized for input file: '//this%filename)
      end if

      this%mesh = this%readMesh()
      this%matTable = IdChildTable_t(this%core, this%root, J_MATERIALS)
      this%elementTable = IdChildTable_t(this%core, this%root, J_MESH//'.'//J_ELEMENTS)

      call initializeProblemDescription(res)

      res%switches = this%readAdditionalArguments()

      ! Basics
      res%general = this%readGeneral()
      res%matriz = this%readMediaMatrix()
      res%despl = this%readGrid()
      res%front = this%readBoundary()

      ! Materials
      call this%readBackgroundMaterial(res%mats)
      res%pecRegs = this%readPECRegions()
      res%pmcRegs = this%readPMCRegions()
      res%dielRegs = this%readDielectricRegions()
      res%lossyThinSurfs = this%readLossyThinSurfaces()
      res%frqDepMats = this%readDispersiveMaterials()

      ! Sources
      res%plnSrc = this%readPlanewaves()
      res%nodSrc = this%readNodalSources()

      ! Probes
      res%oldSonda = this%readProbes()
      res%sonda = this%readMoreProbes()
      res%BloquePrb = this%readBlockProbes()
      res%VolPrb = this%readVolumicProbes()

      ! Conformal elements
      res%conformalRegs = this%readConformalRegions()

      ! Thin elements
#ifdef CompileWithMTLN
      res%mtln = this%readMTLN()
#else
      call this%readThinWires(res%tWires, res%sonda)
#endif
      res%tSlots = this%readThinSlots()


   end function

   function readMesh(this) result(res)
      class(parser_t) :: this
      type(Mesh_t) :: res
      call addCoordinates(res)
      call addElements(res)

   contains
      subroutine addCoordinates(mesh)
          type(mesh_t), intent(inout) :: mesh
          type(json_value), pointer :: jcs, jc
          integer :: id, i
          real, dimension(:), allocatable :: pos
          type(coordinate_t) :: c
          integer :: numberOfCoordinates
          logical :: found

          call this%core%get(this%root, J_MESH//'.'//J_COORDINATES, jcs, found=found)
          if (found) then
             numberOfCoordinates = this%core%count(jcs)
             call res%allocateCoordinates(100*numberOfCoordinates)
             do i = 1, numberOfCoordinates
                call this%core%get_child(jcs, i, jc)
                id = this%getIntAt(jc, J_ID)
                pos = this%getRealsAt(jc, J_COORDINATE_POS)
                c%position = pos
                call mesh%addCoordinate(id, c)
             end do
          end if
      end subroutine

      subroutine addElements(mesh)
         type(mesh_t), intent(inout) :: mesh
         character(len=:), allocatable :: elementType
         type(json_value), pointer :: jes, je
         integer :: id, i
         type(node_t) :: node
         type(polyline_t) :: polyline
         integer, dimension(:), allocatable :: coordIds
         integer :: numberOfElements
         logical :: found

         call this%core%get(this%root, J_MESH//'.'//J_ELEMENTS, jes, found=found)
         numberOfElements = this%core%count(jes)
         call res%allocateElements(100*numberOfElements)

         if (found) then
            do i = 1, numberOfElements
               call this%core%get_child(jes, i, je)
               id = this%getIntAt(je, J_ID)
               elementType = this%getStrAt(je, J_TYPE)
               select case (elementType)
               case (J_ELEM_TYPE_NODE)
                  coordIds = this%getIntsAt(je, J_COORDINATE_IDS)
                  node%coordIds = coordIds
                  call mesh%addElement(id, node)
               case (J_ELEM_TYPE_POLYLINE)
                  coordIds = this%getIntsAt(je, J_COORDINATE_IDS)
                  polyline%coordIds = coordIds
                  call mesh%addElement(id, polyline)
               case (J_ELEM_TYPE_CELL)
                  block
                     type(json_value), pointer :: conformalEntry
                     type(cell_region_t) :: cR                   
                     cR%intervals = readCellIntervals(je, J_CELL_INTERVALS)
                     call mesh%addCellRegion(id, cR)
                  end block
               case (J_ELEM_TYPE_CONFORMAL)
                  call mesh%addConformalRegion(id, readConformalRegion(je, id))
               case default
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Invalid element type')
               end select
            end do
          end if
      end subroutine

      function readCellIntervals(place, path) result(res)
         type(json_value), pointer, intent(in) :: place
         character(len=*), intent(in) :: path
         type(cell_interval_t), dimension(:), allocatable :: res

         type(json_value), pointer :: intervalsPlace, interval
         integer :: i, nIntervals
         real, dimension(:), allocatable :: cellStart, cellEnd
         logical :: containsInterval

         call this%core%get(place, path, intervalsPlace, found=containsInterval)
         if (.not. containsInterval) then
            allocate(res(0))
            return
         end if
         nIntervals = this%core%count(intervalsPlace)
         allocate(res(nIntervals))
         do i = 1, nIntervals
            call this%core%get_child(intervalsPlace, i, interval)
            cellStart = this%getRealsAt(interval, '(1)')
            cellEnd = this%getRealsAt(interval, '(2)')
            res(i)%startNode%cell = cellStart(1:3)
            res(i)%endNode%cell = cellEnd(1:3)
         end do
      end function

      function readTriangles(place, path, elementId) result(res)
         type(json_value), pointer, intent(in) :: place
         character(len=*), intent(in) :: path
         integer, intent(in) :: elementId
         type(triangle_t), dimension(:), allocatable :: res

         type(json_value), pointer :: triangles, triangle_ptr
         integer, dimension(:), allocatable :: triangle
         integer :: i, j, nTriangles
         character(len=256) :: message

         logical :: containsTriangles
         call this%core%get(place, path, triangles, found=containsTriangles)
         if (.not. containsTriangles) then
            allocate(res(0))
            return
         end if
         nTriangles = this%core%count(triangles)
         allocate(res(nTriangles))
         do i = 1, nTriangles
            call this%core%get_child(triangles, i, triangle_ptr)
            call this%core%get(triangle_ptr, triangle)
            if (.not. allocated(triangle)) then
               write(message, '(A,I0,A,I0,A)') 'Conformal element ', elementId, &
                  ': triangle ', i, ' must contain exactly three coordinate ids.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            if (size(triangle) /= 3) then
               write(message, '(A,I0,A,I0,A)') 'Conformal element ', elementId, &
                  ': triangle ', i, ' must contain exactly three coordinate ids.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            do j = 1, 3
               res(i)%vertices(j)%id = triangle(j)
            end do
         end do


      end function

      subroutine readConformalCoordinates(place, elementId, coordinates, found)
         type(json_value), pointer, intent(in) :: place
         integer, intent(in) :: elementId
         type(coordinate_table_t), intent(out) :: coordinates
         logical, intent(out) :: found

         type(json_value), pointer :: jcs, jc
         integer :: id, i, nCoordinates
         real, dimension(:), allocatable :: pos
         type(coordinate_t) :: c
         character(len=256) :: message

         found = .false.
         call this%core%get(place, J_COORDINATES, jcs, found=found)
         if (.not. found) return

         nCoordinates = this%core%count(jcs)
         if (nCoordinates == 0) then
            found = .false.
            return
         end if

         call coordinates%allocate(100*nCoordinates)
         do i = 1, nCoordinates
            call this%core%get_child(jcs, i, jc)
            id = this%getIntAt(jc, J_ID)
            if (coordinates%check(id) == 0) then
               write(message, '(A,I0,A,I0,A)') 'Conformal element ', elementId, &
                  ': duplicate local coordinate id ', id, '.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            pos = this%getRealsAt(jc, J_COORDINATE_POS)
            if (.not. allocated(pos)) then
               write(message, '(A,I0,A,I0,A)') 'Conformal element ', elementId, &
                  ': local coordinate ', id, ' is missing relativePosition.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            if (size(pos) /= 3) then
               write(message, '(A,I0,A,I0,A)') 'Conformal element ', elementId, &
                  ': local coordinate ', id, ' must contain three relativePosition values.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            c%position = pos(1:3)
            call coordinates%add(id, c)
         end do
      end subroutine

      function readConformalRegion(place, elementId) result(res)
         type(json_value), pointer, intent(in) :: place
         integer, intent(in) :: elementId
         type(conformal_region_t) :: res

         type(coordinate_table_t) :: coordinates
         type(coordinate_t) :: c
         integer :: j, k
         logical :: coordinatesFound, coordinateFound
         character (len=:), allocatable :: subtype
         character(len=256) :: message

         res%triangles = readTriangles(place, J_CONF_VOLUME_TRIANGLES, elementId)
         if (isFatalError()) return
         if (size(res%triangles) > 0) then
            call readConformalCoordinates(place, elementId, coordinates, coordinatesFound)
            if (isFatalError()) return
            if (.not. coordinatesFound) then
               write(message, '(A,I0,A)') 'Conformal element ', elementId, &
                  ": 'triangles' require an element-local 'coordinates' array; " // &
                  'references to mesh.coordinates are no longer supported.'
               call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
               return
            end if
            do k = 1, size(res%triangles)
               do j = 1, 3
                  c = coordinates%get(res%triangles(k)%vertices(j)%id, coordinateFound)
                  if (.not. coordinateFound) then
                     write(message, '(A,I0,A,I0,A,I0,A,I0,A)') 'Conformal element ', elementId, &
                        ', triangle ', k, ', vertex ', j, ': coordinate id ', &
                        res%triangles(k)%vertices(j)%id, ' not found in element-local coordinates.'
                     call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
                     return
                  end if
                  res%triangles(k)%vertices(j)%position(1:3) = c%position(1:3)
               end do
            end do
         end if
         call readConformalIntervals(place, res%intervals, res%triangles)
         subtype = this%getStrAt(place, J_SUBTYPE)

         if (subtype == J_CONF_SUBTYPE_VOLUME) then
            res%typename = REGION_TYPE_VOLUME
         else if (subtype == J_CONF_SUBTYPE_SURFACE) then
            res%typename = REGION_TYPE_SURFACE
         else
            call log_msg(LOG_ERROR, 'SMBJSON', 'Invalid conformal subtype label: ' // subtype // '. Expected "surface" or "volume".')
            return
         end if
      end function

      subroutine readConformalIntervals(place, structured, triangles)
         type(json_value), pointer, intent(in) :: place
         type(cell_interval_t), dimension(:), allocatable, intent(out) :: structured
         type(triangle_t), dimension(:), allocatable, intent(inout) :: triangles

         type(json_value), pointer :: intervalsPlace, interval
         real, dimension(:), allocatable :: ini, fin
         real, dimension(3) :: delta
         integer :: i, j, k, nIntervals, nStructured, varying, normal, first, second
         integer :: generatedId, minId
         logical :: found, integral

         call this%core%get(place, J_CELL_INTERVALS, intervalsPlace, found=found)
         if (.not. found) then
            allocate(structured(0))
            return
         end if

         nIntervals = this%core%count(intervalsPlace)
         allocate(structured(nIntervals))
         nStructured = 0
         minId = -1000000
         do k = 1, size(triangles)
            do j = 1, 3
               minId = min(minId, triangles(k)%vertices(j)%id)
            end do
         end do
         generatedId = minId - 1
         do i = 1, nIntervals
            call this%core%get_child(intervalsPlace, i, interval)
            ini = this%getRealsAt(interval, '(1)')
            fin = this%getRealsAt(interval, '(2)')
            delta = fin(1:3) - ini(1:3)
            varying = count(abs(delta) > 1.0e-5)
            integral = all(abs(ini(1:3)-anint(ini(1:3))) < 1.0e-5) .and. &
                       all(abs(fin(1:3)-anint(fin(1:3))) < 1.0e-5)

            select case (varying)
            case (1)
               if (.not. integral) then
                  call invalidConformalInterval(i, 'lines must be grid-aligned and use integer coordinates')
                  return
               end if
               nStructured = nStructured + 1
               structured(nStructured)%startNode%cell = nint(ini(1:3))
               structured(nStructured)%endNode%cell = nint(fin(1:3))
            case (2)
               normal = minloc(abs(delta), 1)
               first = mod(normal, 3) + 1
               second = mod(normal + 1, 3) + 1
               if (abs(ini(normal)-anint(ini(normal))) < 1.0e-5) then
                  if (.not. integral) then
                     call invalidConformalInterval(i, 'grid-face surfaces must use integer coordinates')
                     return
                  end if
                  if ((delta(first) < 0.0) .neqv. (delta(second) < 0.0)) then
                     call invalidConformalInterval(i, 'surface spans cannot have mixed-sign directions')
                     return
                  end if
                  nStructured = nStructured + 1
                  structured(nStructured)%startNode%cell = nint(ini(1:3))
                  structured(nStructured)%endNode%cell = nint(fin(1:3))
               else
                  if (abs(fin(normal)-ini(normal)) > 1.0e-5 .or. &
                      abs(ini(first)-anint(ini(first))) >= 1.0e-5 .or. &
                      abs(ini(second)-anint(ini(second))) >= 1.0e-5 .or. &
                      abs(fin(first)-anint(fin(first))) >= 1.0e-5 .or. &
                      abs(fin(second)-anint(fin(second))) >= 1.0e-5) then
                     call invalidConformalInterval(i, 'mid-cell surfaces require integer in-plane bounds')
                     return
                  end if
                  if ((delta(first) < 0.0) .neqv. (delta(second) < 0.0)) then
                     call invalidConformalInterval(i, 'surface spans cannot have mixed-sign directions')
                     return
                  end if
                  call tessellateConformalPanel(ini(1:3), fin(1:3), normal, triangles, generatedId)
               end if
            case (0)
               call invalidConformalInterval(i, 'points are not supported')
               return
            case default
               call invalidConformalInterval(i, 'must define a line or rectangular surface')
               return
            end select
         end do
         structured = structured(:nStructured)

      end subroutine

      subroutine invalidConformalInterval(index, detail)
         integer, intent(in) :: index
         character(len=*), intent(in) :: detail
         character(len=256) :: message
         write(message, '(A,I0,A,A)') 'Invalid conformal interval ', index, ': ', trim(detail)
         call log_msg(LOG_ERROR, 'SMBJSON', trim(message))
      end subroutine

      subroutine tessellateConformalPanel(firstPoint, secondPoint, normal, output, nextId)
         real, dimension(3), intent(in) :: firstPoint, secondPoint
         integer, intent(in) :: normal
         type(triangle_t), dimension(:), allocatable, intent(inout) :: output
         integer, intent(inout) :: nextId
         integer :: a, b, ia, ib, a0, a1, b0, b1
         real, dimension(3) :: p00, p10, p11, p01
         type(triangle_t) :: firstTriangle, secondTriangle

         a = mod(normal, 3) + 1
         b = mod(normal + 1, 3) + 1
         a0 = nint(min(firstPoint(a), secondPoint(a)))
         a1 = nint(max(firstPoint(a), secondPoint(a)))
         b0 = nint(min(firstPoint(b), secondPoint(b)))
         b1 = nint(max(firstPoint(b), secondPoint(b)))
         do ia = a0, a1 - 1
            do ib = b0, b1 - 1
               p00 = firstPoint; p00(a) = ia;   p00(b) = ib
               p10 = firstPoint; p10(a) = ia+1; p10(b) = ib
               p11 = firstPoint; p11(a) = ia+1; p11(b) = ib+1
               p01 = firstPoint; p01(a) = ia;   p01(b) = ib+1
               call setGeneratedTriangle(firstTriangle, p00, p10, p11, nextId)
               call setGeneratedTriangle(secondTriangle, p00, p11, p01, nextId)
               if (secondPoint(a) < firstPoint(a)) then
                  firstTriangle%vertices = [firstTriangle%vertices(1), firstTriangle%vertices(3), firstTriangle%vertices(2)]
                  secondTriangle%vertices = [secondTriangle%vertices(1), secondTriangle%vertices(3), secondTriangle%vertices(2)]
               end if
               call appendConformalTriangle(output, firstTriangle)
               call appendConformalTriangle(output, secondTriangle)
            end do
         end do
      end subroutine

      subroutine setGeneratedTriangle(triangle, p1, p2, p3, nextId)
         type(triangle_t), intent(out) :: triangle
         real, dimension(3), intent(in) :: p1, p2, p3
         integer, intent(inout) :: nextId
         triangle%vertices(1)%position = p1; triangle%vertices(1)%id = nextId; nextId = nextId - 1
         triangle%vertices(2)%position = p2; triangle%vertices(2)%id = nextId; nextId = nextId - 1
         triangle%vertices(3)%position = p3; triangle%vertices(3)%id = nextId; nextId = nextId - 1
      end subroutine

      subroutine appendConformalTriangle(output, triangle)
         type(triangle_t), dimension(:), allocatable, intent(inout) :: output
         type(triangle_t), intent(in) :: triangle
         type(triangle_t), dimension(:), allocatable :: expanded
         allocate(expanded(size(output)+1))
         expanded(:size(output)) = output
         expanded(size(expanded)) = triangle
         call move_alloc(expanded, output)
      end subroutine

   end function

   function readAdditionalArguments(this) result (res)
      class(parser_t) :: this
      character(len=BUFSIZE) :: res
      res = this%getStrAt(this%root, J_GENERAL//'.'//J_GEN_ADDITIONAL_ARGUMENTS, default = '')
   end function

   function readGeneral(this) result (res)
      class(parser_t) :: this
      type(NFDEGeneral_t) :: res
      res%dt = this%getRealAt(this%root, J_GENERAL//'.'//J_GEN_TIME_STEP, default = 0.0_RKIND)
      if (res%dt < 0) call log_msg(LOG_ERROR, 'SMBJSON', 'timStep cannot be negative')
      res%nmax = this%getRealAt(this%root, J_GENERAL//'.'//J_GEN_NUMBER_OF_STEPS)
      if (res%nmax <=0) call log_msg(LOG_ERROR, 'SMBJSON', 'numberOfSteps has to be positive')
      res%mtlnProblem = this%getLogicalAt(this%root, J_GENERAL//'.'//J_GEN_MTLN_PROBLEM, default = .false.)
      res%restartFlushMinutes = this%getIntAt(this%root, J_GENERAL//'.'//J_GEN_RESTART_FLUSH_MINUTES, default = 0)
      if (res%restartFlushMinutes < 0) call log_msg(LOG_FATAL, 'SMBJSON', 'restartFlushMinutes cannot be negative')
   end function

   function readMediaMatrix(this) result(res)
      class(parser_t) :: this
      type(MatrizMedios_t) :: res
      character(len=*), parameter :: P = J_MESH//'.'//J_GRID//'.'//J_GRID_NUMBER_OF_CELLS
      res%totalX = this%getIntAt(this%root, P//'(1)') + 1
      res%totalY = this%getIntAt(this%root, P//'(2)') + 1
      res%totalZ = this%getIntAt(this%root, P//'(3)') + 1
   end function

   function readGrid(this) result (res)
      class(parser_t) :: this
      type(Desplazamiento_t) :: res
      real, dimension(:), allocatable :: vec
      integer :: nX, nY, nZ

      character(len=*), parameter :: P = J_MESH//'.'//J_GRID

      nX = this%getIntAt(this%root, P//'.'//J_GRID_NUMBER_OF_CELLS//'(1)')
      nY = this%getIntAt(this%root, P//'.'//J_GRID_NUMBER_OF_CELLS//'(2)')
      nZ = this%getIntAt(this%root, P//'.'//J_GRID_NUMBER_OF_CELLS//'(3)')

      res%nX = nX
      res%nY = nY
      res%nZ = nZ

      call assignDes(P//'.'//J_GRID_STEPS//'.x', res%desX, res%nX)
      call assignDes(P//'.'//J_GRID_STEPS//'.y', res%desY, res%nY)
      call assignDes(P//'.'//J_GRID_STEPS//'.z', res%desZ, res%nZ)

      res%originx = this%getRealAt(this%root, P//'.'//J_GRID_ORIGIN//'(1)', default=0.0_RKIND)
      res%originy = this%getRealAt(this%root, P//'.'//J_GRID_ORIGIN//'(2)', default=0.0_RKIND)
      res%originz = this%getRealAt(this%root, P//'.'//J_GRID_ORIGIN//'(3)', default=0.0_RKIND)

      res%mx1 = 0
      res%my1 = 0
      res%mz1 = 0
      res%mx2 = nX
      res%my2 = nY
      res%mz2 = nZ


   contains
      subroutine assignDes(path, dest, n)
         character(kind=CK, len=*) :: path
         real(kind=RKIND), dimension(:), pointer :: dest
         real(kind=RKIND), dimension(:), allocatable :: vec
         integer(kind=4), intent(inout) :: n
         logical :: found = .false.

         vec = this%getRealsAt(this%root, path, found)

         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading grid: steps not found.')
         end if
         if (size(vec) /= 1 .and. size(vec) /= n) then
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading grid: steps must be arrays of size 1 (for regular grids) or size equal to the number of cells.')
         end if

         if (size(vec) == 1) then
            n = 1
            allocate(dest(1:1))
            dest(1) = vec(1)
         else
            allocate(dest(0 : n-1))
            dest = vec
         end if
      end subroutine
   end function

   subroutine readBackgroundMaterial(this, mats)
      class(parser_t) :: this
      type(Materials_t), intent(inout) :: mats
      logical :: found
      real(kind=RKIND) :: val

      val = this%getRealAt(this%root, J_BACKGROUND//'.'//J_BKG_ABS_PERMITTIVITY, found=found)
      if (found) mats%mats(1)%eps = val

      val = this%getRealAt(this%root, J_BACKGROUND//'.'//J_BKG_ABS_PERMEABILITY, found=found)
      if (found) mats%mats(1)%mu = val
   end subroutine

   function readBoundary(this) result (res)
      class(parser_t) :: this
      type(Frontera_t) :: res
      character(len=:), allocatable :: bdrType
      type(json_value), pointer :: bdrs
      logical :: found
      character(len=*), parameter :: ERRORMSGINIT = "ERROR reading boundary: "
      
      call this%core%get(this%root, J_BOUNDARY, bdrs, found)
      if (.not. found) then
         call log_msg(LOG_ERROR, 'SMBJSON', "Error reading boundary: " // J_BOUNDARY // " not found.")
      end if

      block
         bdrType = this%getStrAt(bdrs, J_BND_ALL//'.'//J_TYPE, found)
         if (found) then
            res%boundaryType(:) = labelToBoundaryType(bdrType)
            if (all(res%boundaryType == F_PML)) then
               res%propiedadesPML(:) = readPMLProperties(J_BOUNDARY//"."//J_BND_ALL)
            end if
            return
         end if
      end block

      block
         character(len=*), dimension(6), parameter :: PLACELABELS = &
            [J_BND_XL, J_BND_XU, J_BND_YL, J_BND_YU, J_BND_ZL, J_BND_ZU]
         integer :: i, j
         do i = 1, 6
            bdrType = this%getStrAt(bdrs, PLACELABELS(i)//"."//J_TYPE, found)
            if (.not. found) then
               call log_msg(LOG_ERROR, 'SMBJSON', ERRORMSGINIT // PLACELABELS(i) // " or " // J_BND_ALL // " not found.")
            end if
            j = labelToBoundaryPlace(PLACELABELS(i))
            res%boundaryType(j) = labelToBoundaryType(bdrType)
            if (res%boundaryType(j) == F_PML) then
               res%propiedadesPML(j) = readPMLProperties(J_BOUNDARY//"."//PLACELABELS(i))
            end if
         end do
      end block

   contains
      function readPMLProperties(p) result(res)
         type(FronteraPML_t) :: res
         character(len=*), intent(in) :: p
         res%numLayers = this%getIntAt(this%root, p//'.'//J_BND_PML_LAYERS, default=8)
         res%orden = this%getRealAt(this%root, p//'.'//J_BND_PML_ORDER, default=2.0_RKIND)
         res%refl = this%getRealAt(this%root, p//'.'//J_BND_PML_REFLECTION, default=0.001_RKIND)
      end function

      function labelToBoundaryPlace(str) result (place)
         character(len=*), intent(in) :: str
         integer :: place
         select case (str)
            case (J_BND_XL)
               place = F_XL
            case (J_BND_XU)
               place = F_XU
            case (J_BND_YL)
               place = F_YL
            case (J_BND_YU)
               place = F_YU
            case (J_BND_ZL)
               place = F_ZL
            case (J_BND_ZU)
               place = F_ZU
         end select
      end function

      function labelToBoundaryType(str) result (bdrType)
         character(len=:), allocatable, intent(in) :: str
         integer :: bdrType
         select case (str)
          case (J_BND_TYPE_PEC)
            bdrType = F_PEC
          case (J_BND_TYPE_PMC)
            bdrType = F_PMC
          case (J_BND_TYPE_PERIODIC)
            bdrType = F_PER
          case (J_BND_TYPE_MUR)
            bdrType = F_MUR
          case (J_BND_TYPE_PML)
            bdrType = F_PML
         end select
      end function
   end function

   function readPECRegions(this) result (res)
      class(parser_t), intent(in) :: this
      type(PECRegions_t) :: res
      res = this%buildPECPMCRegions(J_MAT_TYPE_PEC)
   end function

   function readPMCRegions(this) result (res)
      class(parser_t), intent(in) :: this
      type(PECRegions_t) :: res
      res = this%buildPECPMCRegions(J_MAT_TYPE_PMC)
   end function

   function buildPECPMCRegions(this, matType) result(res)
      class(parser_t) :: this
      character(len=*), intent(in) :: matType
      type(PECRegions_t) :: res
      type(materialAssociation_t), dimension(:), allocatable :: mAs
      type(coords_t), dimension(:), pointer :: cs
      integer :: i

      ! Conformal elements may contribute grid-aligned intervals.  Those intervals
      ! are handled by this standard structured-material path.
      mAs = this%getMaterialAssociations([matType])
      block
         type(coords_t), dimension(:), pointer :: emptyCoords
         if (size(mAs) == 0) then
            allocate(emptyCoords(0))
            call appendRegion(res%lins,  res%nLins,  res%nLins_max,  emptyCoords)
            call appendRegion(res%surfs, res%nSurfs, res%nSurfs_max, emptyCoords)
            call appendRegion(res%vols,  res%nVols,  res%nVols_max,  emptyCoords)
            return
         end if
      end block

      do i = 1, size(mAs)
         call this%matAssToCoords(cs, mAs(i), CELL_TYPE_LINEL)
         call appendRegion(res%lins,  res%nLins,  res%nLins_max, cs)
         call this%matAssToCoords(cs, mAs(i), CELL_TYPE_SURFEL)
         call appendRegion(res%surfs, res%nSurfs, res%nSurfs_max, cs)
         call this%matAssToCoords(cs, mAs(i), CELL_TYPE_VOXEL)
         call appendRegion(res%vols,  res%nVols,  res%nVols_max, cs)
         deallocate(cs)
      end do

   contains
      subroutine appendRegion(resCoords, resNCoords, resNCoordsMax, cs)
         type(coords_t), dimension(:), pointer :: resCoords
         integer, intent(out) :: resNCoords, resNCoordsMax
         type(coords_t), dimension(:), pointer, intent(in) :: cs
         type(coords_t) , dimension(:), allocatable :: auxCs
         integer :: i

         if (.not. associated(resCoords)) then
            allocate(resCoords(size(cs)))
            do i = 1, size(cs) ! Use do loop to prevent stack overflow in large cs
                resCoords(i) = cs(i)
            end do
            resNCoords = size(cs)
            resNCoordsMax = size(cs)
         else
            allocate(auxCs(size(resCoords)))
            do i = 1, size(resCoords)
                auxCs(i) = resCoords(i)
            end do
            deallocate(resCoords)

            allocate(resCoords(size(auxCs) + size(cs)))
            resNCoords = size(resCoords)
            resNCoordsMax = size(resCoords)
            do i = 1, size(auxCs)
                resCoords(i) = auxCs(i)
            end do
            do i = 1, size(cs)
                resCoords(i + size(auxCs)) = cs(i)
            end do
         end if
      end subroutine
   end function

   function readConformalRegions(this) result(res)
      class(parser_t) :: this
      type(ConformalPECRegions_t) :: res
      type(materialAssociation_t), dimension(:), allocatable :: mAs
      type(conformal_region_t) :: cR
      type(triangle_t), dimension(:), allocatable :: aux_tris
      character(len=:), allocatable :: tagName
      integer :: i, j
      logical :: found

      call validateConformalMaterialAssociations()
      if (isFatalError()) return

      ! Put the longest label first so the Fortran character constructor does not
      ! truncate "surface" to the length of "volume".
      mAs = this%getMaterialAssociations([J_MAT_TYPE_PEC], [J_CONF_SUBTYPE_SURFACE, J_CONF_SUBTYPE_VOLUME])

      do i = 1, size(mAs)
         do j = 1, size(mAs(i)%elementIds)
            cR = this%mesh%getConformalRegion(mAs(i)%elementIds(j), found)
            if (found) then
               if (size(cR%triangles) == 0) cycle
               tagName = this%buildTagName(mAs(i)%materialId, mAs(i)%elementIds(j))
               if (cR%typeName == REGION_TYPE_VOLUME) then
                  call appendRegion(res%volumes, cR, tagName)
               else if (cR%typeName == REGION_TYPE_SURFACE) then
                  call appendRegion(res%surfaces, cR, tagName)
               end if
            end if
         end do
      end do

   contains
      subroutine validateConformalMaterialAssociations()
         type(json_value), pointer :: allAssociations, association
         type(materialAssociation_t) :: materialAssociation
         type(json_value_ptr_t) :: element, material
         integer :: associationIndex, elementIndex
         logical :: associationsFound

         call this%core%get(this%root, J_MATERIAL_ASSOCIATIONS, allAssociations, found=associationsFound)
         if (.not. associationsFound) return
         do associationIndex = 1, this%core%count(allAssociations)
            call this%core%get_child(allAssociations, associationIndex, association)
            materialAssociation = this%parseMaterialAssociation(association)
            material = this%matTable%getId(materialAssociation%materialId)
            do elementIndex = 1, size(materialAssociation%elementIds)
               element = this%elementTable%getId(materialAssociation%elementIds(elementIndex))
               if (this%getStrAt(element%p, J_TYPE, default='') /= J_ELEM_TYPE_CONFORMAL) cycle
               if (this%getStrAt(material%p, J_TYPE) == J_MAT_TYPE_MULTILAYERED_SURFACE) then
                  if (this%getStrAt(element%p, J_SUBTYPE, default='') /= J_CONF_SUBTYPE_SURFACE) then
                     call log_msg(LOG_ERROR, 'SMBJSON', 'Conformal multilayeredSurface materials require subtype surface.')
                     return
                  end if
               else if (this%getStrAt(material%p, J_TYPE) /= J_MAT_TYPE_PEC) then
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Conformal elements only support PEC or multilayeredSurface materials.')
                  return
               end if
            end do
         end do
      end subroutine

      subroutine appendRegion(regions, region, tagName)
         type(ConformalPECElements_t), dimension(:), pointer :: regions
         type(ConformalPECElements_t) :: validation_region
         type(conformal_region_t), intent(in) :: region
         character(len=:), allocatable, intent(in) :: tagName

         type(ConformalPECElements_t), dimension(:), allocatable :: aux
         integer :: i
         logical :: is_valid
         character(len=256) :: validation_message
         if (.not. associated(regions)) then
            validation_region%triangles = region%triangles
            validation_region%intervals = cell_intervals_to_intervals(region%intervals)
            call validateRegion(validation_region, region%typename, tagName, is_valid, validation_message)
            if (is_valid) then 
               allocate(regions(1))
               regions(1)%triangles = region%triangles
               regions(1)%intervals = cell_intervals_to_intervals(region%intervals)
               ! allocate(regions(1)%intervals(0))
               regions(1)%tag = tagName
            end if
         else
            validation_region%triangles = region%triangles
            validation_region%intervals = cell_intervals_to_intervals(region%intervals)
            if (is_valid) then 
               allocate(aux(size(regions) + 1))
               do i = 1, size(regions)
                  aux(i) = regions(i)
               end do
               aux(size(regions) + 1)%triangles = region%triangles
               aux(size(regions) + 1)%intervals = cell_intervals_to_intervals(region%intervals)
               ! allocate(aux(size(regions) + 1)%intervals(0))
               aux(size(regions) + 1)%tag  = tagName
               deallocate(regions)

               allocate(regions(size(aux)))
               do i = 1, size(aux)
                  regions(i) = aux(i)
               end do
            end if
         end if
      end subroutine

      function cell_intervals_to_intervals(cell_intervals) result(res)
         type(cell_interval_t), intent(in), dimension(:), allocatable :: cell_intervals
         type(interval_t), dimension(:), allocatable :: res
         integer :: i
         allocate(res(size(cell_intervals)))
         do i = 1, size(cell_intervals)
            res(i)%startNode%cell(:) = cell_intervals(i)%startNode%cell(:)
            res(i)%endNode%cell(:) = cell_intervals(i)%endNode%cell(:)
         end do
      end function

      subroutine validateRegion(element, region_type, tag_name, is_valid, validation_message)
         type(ConformalPECElements_t), intent(in) :: element
         integer, intent(in) :: region_type
         character(len=*), intent(in) :: tag_name
         logical, intent(out) :: is_valid
         character(len=*), intent(out) :: validation_message

         select case (region_type)
         case (REGION_TYPE_SURFACE)
            call validateConformalSurface(element, is_valid, validation_message)
            if (.not. is_valid .and. .not. isFatalError()) &
               call log_msg(LOG_ERROR, 'SMBJSON', 'Invalid conformal surface ' // trim(tag_name) // ': ' // trim(validation_message))
         case (REGION_TYPE_VOLUME)
            call validateConformalVolume(element, is_valid, validation_message)
            if (.not. is_valid .and. .not. isFatalError()) &
               call log_msg(LOG_ERROR, 'SMBJSON', 'Invalid conformal volume ' // trim(tag_name) // ': ' // trim(validation_message))
         end select
      end subroutine validateRegion

      function copyIntervals(intervals) result(res)
         type(cell_interval_t), dimension(:), allocatable, intent(in) :: intervals
         type(interval_t), dimension(:), allocatable :: res
         integer :: i
         allocate(res(size(intervals)))
         do i = 1, size(res)
            res(i)%startNode%cell(:) = intervals(i)%startNode%cell(:)
            res(i)%endNode%cell(:) = intervals(i)%endNode%cell(:)
         end do
      end function

   end function


   function readDielectricRegions(this) result (res)
      class(parser_t), intent(in) :: this
      type(DielectricRegions_t) :: res

      call fillDielectricsOfCellType(res%vols, CELL_TYPE_VOXEL)
      call fillDielectricsOfCellType(res%surfs, CELL_TYPE_SURFEL)
      call fillDielectricsOfCellType(res%lins, CELL_TYPE_LINEL)

      res%nVols = size(res%vols)
      res%nSurfs = size(res%Surfs)
      res%nLins = size(res%Lins)

      res%nVols_max = res%nVols
      res%nSurfs_max = res%nSurfs
      res%nLins_max = res%nLins
   contains
      subroutine fillDielectricsOfCellType(res, cellType)
         integer, intent(in) :: cellType
         type(dielectric_t), dimension(:), pointer :: res

         type(materialAssociation_t), dimension(:), allocatable :: mAs
         type(materialAssociation_t) :: mA
         type(cell_region_t) :: cR

         integer :: i, j, e
         integer :: nCs, nDielectrics

         mAs = this%getMaterialAssociations( &
            [J_MAT_TYPE_ISOTROPIC, J_MAT_TYPE_LUMPED])
         if (size(mAs) == 0) then
            allocate(res(0))
            return
         end if

         ! Precounts. Lumped associations contribute one component per element.
         nDielectrics = 0
         mAs = this%getMaterialAssociations([J_MAT_TYPE_ISOTROPIC])
         do i = 1, size(mAs)
            if (containsCellRegionsWithType(mAs(i), cellType)) then
               nDielectrics = nDielectrics + 1
            end if
         end do
         mAs = this%getMaterialAssociations([J_MAT_TYPE_LUMPED])
         do i = 1, size(mAs)
            do e = 1, size(mAs(i)%elementIds)
               if (any(mAs(i)%elementIds(1:e - 1) == mAs(i)%elementIds(e))) cycle
               cR = this%mesh%getCellRegion(mAs(i)%elementIds(e))
               if (size(cellRegionToCoords(cR, cellType)) /= 0) nDielectrics = nDielectrics + 1
            end do
         end do

         ! Fills
         allocate(res(nDielectrics))

         if (nDielectrics == 0) return

         j = 0
         mAs = this%getMaterialAssociations([J_MAT_TYPE_ISOTROPIC])
         do i = 1, size(mAs)
            if (.not. containsCellRegionsWithType(mAs(i), cellType)) cycle
            j = j + 1
            res(j) = readDielectric(mAs(i), cellType)
         end do

         ! One lumped element per element listed in the association.
         mAs = this%getMaterialAssociations([J_MAT_TYPE_LUMPED])
         do i = 1, size(mAs)
            do e = 1, size(mAs(i)%elementIds)
               if (any(mAs(i)%elementIds(1:e - 1) == mAs(i)%elementIds(e))) cycle
               mA = mAs(i)
               mA%elementIds = [mAs(i)%elementIds(e)]
               if (.not. containsCellRegionsWithType(mA, cellType)) cycle
               j = j + 1
               res(j) = readLumped(mA, cellType)
            end do
         end do
      end subroutine

      function readDielectric(mA, cellType) result(res)
         type(materialAssociation_t), intent(in) :: mA
         integer, intent(in) :: cellType
         type(Dielectric_t) :: res
         type(cell_region_t) :: cR
         type(coords_t), dimension(:), allocatable :: coords
         type(json_value_ptr_t) :: matPtr
         integer :: e, j

         allocate(res%c1P(0))
         res%n_c1p = 0
         call this%matAssToCoords(res%c2p, mA, cellType)
         res%n_c2p = size(res%c2p)

         matPtr = this%matTable%getId(mA%materialId)
         ! Fills rest of dielectric data.
         res%sigma  = this%getRealAt(matPtr%p, J_MAT_ELECTRIC_CONDUCTIVITY, default=0.0_RKIND)
         res%sigmam = this%getRealAt(matPtr%p, J_MAT_MAGNETIC_CONDUCTIVITY, default=0.0_RKIND)
         res%eps    = this%getRealAt(matPtr%p, J_MAT_REL_PERMITTIVITY, default=1.0_RKIND) * EPSILON_VACUUM
         res%mu     = this%getRealAt(matPtr%p, J_MAT_REL_PERMEABILITY, default=1.0_RKIND) * MU_VACUUM

      end function


      function readLumped(mA, cellType) result(res)
         type(materialAssociation_t), intent(in) :: mA
         integer, intent(in) :: cellType
         type(Dielectric_t) :: res
         type(cell_region_t) :: cR
         type(coords_t), dimension(:), allocatable :: coords
         type(json_value_ptr_t) :: matPtr
         integer :: e, j
         character(len=:), allocatable :: model
         logical :: found
         character(len=*), parameter :: ERRORMSGINIT = "ERROR reading lumped material: "
         character(len=BUFSIZE) :: errorMsg

         allocate(res%c1P(0))
         res%n_c1p = 0
         call this%matAssToCoords(res%c2p, mA, cellType)
         res%n_c2p = size(res%c2p)

         matPtr = this%matTable%getId(mA%materialId)

         ! Get the model type
         model = this%getStrAt(matPtr%p, J_MAT_LUMPED_MODEL, found)
         if (.not. found) then
            write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " model not found."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if

         ! Not really needed for resistor, inductor, or capacitor.
         ! But avoids error in lumped initialization.
         res%orient = 1
         res%diodeOrientation = 1

         res%eps = EPSILON_VACUUM
         res%mu = MU_VACUUM

         ! Handle resistor model
         select case (model)
          case (J_MAT_LUMPED_MODEL_RESISTOR)
            res%resistor = .true.
            res%R = this%getRealAt(matPtr%p, J_MAT_LUMPED_RESISTANCE, found)
            if (.not. found) then
               write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " resistance not found."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
            res%Rtime_on = this%getRealAt(matPtr%p, J_MAT_LUMPED_STARTING_TIME, default=0.0_RKIND)
            res%Rtime_off = this%getRealAt(matPtr%p, J_MAT_LUMPED_END_TIME, default=1.0_RKIND)
            if (res%Rtime_on < 0 .or. res%Rtime_off <0) then 
               write(errorMsg,'(A)') ERRORMSGINIT, mA%materialId, " starting or end time is negative"
               call log_msg(LOG_ERROR, 'SMBJSON', '')
            end if
          case (J_MAT_LUMPED_MODEL_INDUCTOR)
            res%inductor = .true.
            res%L = this%getRealAt(matPtr%p, J_MAT_LUMPED_INDUCTANCE, found)
            if (.not. found) then
               write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " inductance not found."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
            res%R = this%getRealAt(matPtr%p, J_MAT_LUMPED_RESISTANCE, default=0.0_RKIND)
          case (J_MAT_LUMPED_MODEL_CAPACITOR)
            res%capacitor = .true.
            res%C = this%getRealAt(matPtr%p, J_MAT_LUMPED_CAPACITANCE, found)
            if (.not. found) then
               write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " capacitance not found."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
            res%R = this%getRealAt(matPtr%p, J_MAT_LUMPED_RESISTANCE, found)
            if (.not. found) then
               write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " resistance not found."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
          case default
            write(errorMsg, '(A)') ERRORMSGINIT, mA%materialId, " invalid model."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
          end select

      end function

      logical function containsCellRegionsWithType(mA, cellType)
         integer, intent(in) :: cellType
         type(materialAssociation_t), intent(in) :: mA
         integer :: e
         type(cell_region_t) :: cR

         do e = 1, size(mA%elementIds)
            cR = this%mesh%getCellRegion(mA%elementIds(e))
            if (size(cellRegionToCoords(cR, cellType)) /= 0) then
               containsCellRegionsWithType = .true.
               return
            end if
         end do

         containsCellRegionsWithType = .false.
      end function
   end function

   function readDispersiveMaterials(this) result (res)
      class(parser_t), intent(in) :: this
      type(FreqDepenMaterials_t) :: res

      type(materialAssociation_t), dimension(:), allocatable :: mAs
      type(coords_t), dimension(:), pointer :: cs
      integer :: nVols, nSurfs, nLins

      mAs = this%getMaterialAssociations([character(len=16) :: &
         J_MAT_TYPE_LORENTZ, J_MAT_TYPE_DRUDE, J_MAT_TYPE_DEBYE, J_MAT_TYPE_DISPERSIVE])

      ! One dispersive entry per material association and cell type, so a
      ! material can cover volumes, surfaces and lines at the same time.
      nVols = countAssociations(mAs, CELL_TYPE_VOXEL)
      nSurfs = countAssociations(mAs, CELL_TYPE_SURFEL)
      nLins = countAssociations(mAs, CELL_TYPE_LINEL)

      allocate(res%Vols(nVols))
      allocate(res%Surfs(nSurfs))
      allocate(res%Lins(nLins))
      res%nVols = nVols
      res%nSurfs = nSurfs
      res%nLins = nLins
      res%nVols_max = nVols
      res%nSurfs_max = nSurfs
      res%nLins_max = nLins
      res%n_c_max = 0

      call fillEntries(res%Vols, CELL_TYPE_VOXEL)
      call fillEntries(res%Surfs, CELL_TYPE_SURFEL)
      call fillEntries(res%Lins, CELL_TYPE_LINEL)

   contains
      integer function countAssociations(associations, cellType) result(n)
         type(materialAssociation_t), dimension(:), intent(in) :: associations
         integer, intent(in) :: cellType
         integer :: k

         n = 0
         nullify(cs)
         do k = 1, size(associations)
            call this%matAssToCoords(cs, associations(k), cellType)
            if (size(cs) > 0) n = n + 1
            deallocate(cs)
            nullify(cs)
         end do
      end function

      subroutine fillEntries(entries, cellType)
         type(FreqDepenMaterial_t), dimension(:), intent(inout) :: entries
         integer, intent(in) :: cellType
         integer :: k, e

         e = 0
         nullify(cs)
         do k = 1, size(mAs)
            call this%matAssToCoords(cs, mAs(k), cellType)
            if (size(cs) > 0) then
               e = e + 1
               entries(e) = readEntry(mAs(k), cellType)
               res%n_c_max = max(res%n_c_max, entries(e)%n_c)
            end if
            deallocate(cs)
            nullify(cs)
         end do
      end subroutine

      function readEntry(mA, cellType) result(res)
         type(materialAssociation_t), intent(in) :: mA
         integer, intent(in) :: cellType
         type(FreqDepenMaterial_t) :: res
         type(json_value_ptr_t) :: matPtr

         matPtr = this%matTable%getId(mA%materialId)

         call this%matAssToCoords(res%c, mA, cellType)
         res%n_c = size(res%c)

         ! Constitutive background in absolute units; each model sets eps11.
         res%mu11 = MU_VACUUM
         res%sigma11 = 0.0_RKIND
         res%sigmam11 = 0.0_RKIND

         select case (trim(mA%matAssType))
         case (J_MAT_TYPE_LORENTZ)
            call readLorentz(res, matPtr%p, mA%materialId)
         case (J_MAT_TYPE_DRUDE)
            call readDrude(res, matPtr%p, mA%materialId)
         case (J_MAT_TYPE_DEBYE)
            call readDebye(res, matPtr%p, mA%materialId)
         case (J_MAT_TYPE_DISPERSIVE)
            call readPoleResidue(res, matPtr%p, mA%materialId)
         end select
      end function

      subroutine reportInvalid(materialName, materialId, message)
         character(len=*), intent(in) :: materialName, message
         integer, intent(in) :: materialId
         character(len=BUFSIZE) :: errorMsg

         write(errorMsg, '(a,a,i0,a,a)') materialName, ' material ', materialId, ': ', message
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
      end subroutine

      real(kind=RKIND) function readRequiredReal(material, path, materialName, materialId) result(value)
         type(json_value), pointer :: material
         character(len=*), intent(in) :: path, materialName
         integer, intent(in) :: materialId
         logical :: found

         value = this%getRealAt(material, path, found)
         if (.not. found) then
            call reportInvalid(materialName, materialId, path//' not found.')
            value = 0.0_RKIND
         end if
      end function

      subroutine readLorentz(res, material, materialId)
         type(FreqDepenMaterial_t), intent(inout) :: res
         type(json_value), pointer :: material
         integer, intent(in) :: materialId
         real(kind=RKIND) :: epsInf, omegaP, omega1, gamma

         epsInf = this%getRealAt(material, J_MAT_LORENTZ_EPS_INF, default=1.0_RKIND)
         omegaP = readRequiredReal(material, J_MAT_LORENTZ_OMEGA_P, 'Lorentz', materialId)
         omega1 = this%getRealAt(material, J_MAT_LORENTZ_OMEGA_1, default=0.0_RKIND)
         gamma = readRequiredReal(material, J_MAT_LORENTZ_GAMMA, 'Lorentz', materialId)
         if (omega1 < 0.0_RKIND) call reportInvalid('Lorentz', materialId, 'omega1 must be >= 0.')
         if (gamma < 0.0_RKIND) call reportInvalid('Lorentz', materialId, 'gamma must be >= 0.')
         call setLorentzPair(res, epsInf, omegaP, omega1, gamma, 'Lorentz', materialId)
      end subroutine

      subroutine readDrude(res, material, materialId)
         ! eps_r(w) = epsInf - omegaP^2 / (w^2 - j*gamma*w), the Lorentz
         ! model without restoring force (omega1 = 0).
         type(FreqDepenMaterial_t), intent(inout) :: res
         type(json_value), pointer :: material
         integer, intent(in) :: materialId
         real(kind=RKIND) :: epsInf, omegaP, gamma

         epsInf = this%getRealAt(material, J_MAT_LORENTZ_EPS_INF, default=1.0_RKIND)
         omegaP = readRequiredReal(material, J_MAT_LORENTZ_OMEGA_P, 'Drude', materialId)
         gamma = readRequiredReal(material, J_MAT_LORENTZ_GAMMA, 'Drude', materialId)
         if (gamma <= 0.0_RKIND) then
            ! gamma = 0 would give a double pole at w = 0.
            call reportInvalid('Drude', materialId, 'gamma must be > 0.')
            return
         end if
         call setLorentzPair(res, epsInf, omegaP, 0.0_RKIND, gamma, 'Drude', materialId)
      end subroutine

      subroutine setLorentzPair(res, epsInf, omegaP, omega1, gamma, materialName, materialId)
         type(FreqDepenMaterial_t), intent(inout) :: res
         real(kind=RKIND), intent(in) :: epsInf, omegaP, omega1, gamma
         character(len=*), intent(in) :: materialName
         integer, intent(in) :: materialId
         real(kind=RKIND) :: omegaD2
         complex(kind=CKIND) :: d, pole1, pole2

         if (epsInf < 1.0_RKIND) call reportInvalid(materialName, materialId, 'epsInf must be >= 1.')
         if (omegaP <= 0.0_RKIND) call reportInvalid(materialName, materialId, 'omegaP must be > 0.')
         res%eps11 = epsInf * EPSILON_VACUUM

         ! Single-pole Lorentz pair. In relative units the pole is
         !   eps_r(w) = epsInf + omegaP^2 / (omega1^2 - w^2 + j*gamma*w)
         !            = C1/(j*w + b1) + C2/(j*w + b2),
         ! with d = sqrt(omega1^2 - gamma^2/4), b1 = gamma/2 + j*d,
         ! b2 = gamma/2 - j*d, C1 = omegaP^2/(b2 - b1) and C2 = -C1.
         ! For underdamped poles (d real) b2 and C2 are the conjugates of
         ! b1 and C1; for overdamped/cold-plasma poles (d imaginary) both
         ! poles and residues are real and distinct, so the explicit
         ! partial-fraction form is used instead of complex conjugation.
         omegaD2 = omega1**2 - gamma**2 / 4.0_RKIND
         if (omegaD2 >= 0.0_RKIND) then
            d = cmplx(sqrt(omegaD2), 0.0_RKIND, CKIND)
         else
            d = cmplx(0.0_RKIND, sqrt(-omegaD2), CKIND)
         end if
         pole1 = cmplx(gamma / 2.0_RKIND, 0.0_RKIND, CKIND) + cmplx(0.0_RKIND, 1.0_RKIND, CKIND) * d
         pole2 = cmplx(gamma / 2.0_RKIND, 0.0_RKIND, CKIND) - cmplx(0.0_RKIND, 1.0_RKIND, CKIND) * d
         if (abs(pole2 - pole1) <= tiny(1.0_RKIND)) then
            call reportInvalid(materialName, materialId, &
               'double pole (omega1 = 0 and gamma = 0) is unsupported.')
            return
         end if

         res%K11 = 2
         allocate(res%a11(2), res%b11(2))
         res%a11(1) = EPSILON_VACUUM * omegaP**2 / (pole2 - pole1)
         res%b11(1) = pole1
         res%a11(2) = EPSILON_VACUUM * omegaP**2 / (pole1 - pole2)
         res%b11(2) = pole2
      end subroutine

      subroutine readDebye(res, material, materialId)
         ! eps_r(w) = epsInf + deltaEps / (1 + j*w*tau)
         !          = epsInf + (deltaEps/tau) / (j*w + 1/tau).
         type(FreqDepenMaterial_t), intent(inout) :: res
         type(json_value), pointer :: material
         integer, intent(in) :: materialId
         real(kind=RKIND) :: epsInf, deltaEps, tau

         epsInf = this%getRealAt(material, J_MAT_LORENTZ_EPS_INF, default=1.0_RKIND)
         deltaEps = readRequiredReal(material, J_MAT_DEBYE_DELTA_EPS, 'Debye', materialId)
         tau = readRequiredReal(material, J_MAT_DEBYE_TAU, 'Debye', materialId)
         if (epsInf < 1.0_RKIND) call reportInvalid('Debye', materialId, 'epsInf must be >= 1.')
         if (deltaEps <= 0.0_RKIND) call reportInvalid('Debye', materialId, 'deltaEps must be > 0.')
         if (tau <= 0.0_RKIND) then
            call reportInvalid('Debye', materialId, 'tau must be > 0.')
            return
         end if
         res%eps11 = epsInf * EPSILON_VACUUM

         res%K11 = 1
         allocate(res%a11(1), res%b11(1))
         res%a11(1) = cmplx(EPSILON_VACUUM * deltaEps / tau, 0.0_RKIND, CKIND)
         res%b11(1) = cmplx(1.0_RKIND / tau, 0.0_RKIND, CKIND)
      end subroutine

      subroutine readPoleResidue(res, material, materialId)
         ! Each of eps_r(w) and mu_r(w) is constant + sum_k residue_k / (j*w - pole_k),
         ! with the poles in the s-plane. The solver stores b_k = -pole_k and
         ! a_k = residue_k scaled by the vacuum permittivity or permeability.
         type(FreqDepenMaterial_t), intent(inout) :: res
         type(json_value), pointer :: material
         integer, intent(in) :: materialId
         complex(kind=CKIND), dimension(:), allocatable :: poles, residues
         real(kind=RKIND) :: constant
         logical :: hasPermittivity, hasPermeability
         integer :: k

         res%eps11 = EPSILON_VACUUM
         hasPermittivity = this%existsAt(material, J_MAT_DISPERSIVE_PERMITTIVITY)
         hasPermeability = this%existsAt(material, J_MAT_DISPERSIVE_PERMEABILITY)
         if (.not. (hasPermittivity .or. hasPermeability)) then
            call reportInvalid('Dispersive', materialId, J_MAT_DISPERSIVE_PERMITTIVITY//' or '// &
               J_MAT_DISPERSIVE_PERMEABILITY//' is required.')
            return
         end if

         if (hasPermittivity) then
            if (.not. readPoleResidueTerm(material, J_MAT_DISPERSIVE_PERMITTIVITY, materialId, &
                                          constant, poles, residues)) return
            res%eps11 = constant * EPSILON_VACUUM
            res%K11 = size(poles)
            allocate(res%a11(res%K11), res%b11(res%K11))
            do k = 1, res%K11
               res%a11(k) = EPSILON_VACUUM * residues(k)
               res%b11(k) = -poles(k)
            end do
         end if

         if (hasPermeability) then
            if (.not. readPoleResidueTerm(material, J_MAT_DISPERSIVE_PERMEABILITY, materialId, &
                                          constant, poles, residues)) return
            res%mu11 = constant * MU_VACUUM
            res%KM11 = size(poles)
            allocate(res%am11(res%KM11), res%bm11(res%KM11))
            do k = 1, res%KM11
               res%am11(k) = MU_VACUUM * residues(k)
               res%bm11(k) = -poles(k)
            end do
         end if

         if (res%K11 + res%KM11 == 0) then
            call reportInvalid('Dispersive', materialId, 'at least one pole is required.')
         end if
      end subroutine

      logical function readPoleResidueTerm(material, term, materialId, constant, poles, residues) result(valid)
         ! Reads one relative constitutive parameter. The poles and residues
         ! may be omitted together for a constant value.
         type(json_value), pointer :: material
         character(len=*), intent(in) :: term
         integer, intent(in) :: materialId
         real(kind=RKIND), intent(out) :: constant
         complex(kind=CKIND), dimension(:), allocatable, intent(out) :: poles, residues
         type(json_value), pointer :: termObject
         logical :: hasPoles, hasResidues

         valid = .false.
         call this%core%get(material, term, termObject)
         constant = this%getRealAt(termObject, J_MAT_DISPERSIVE_CONSTANT, default=1.0_RKIND)
         if (constant < 1.0_RKIND) then
            call reportInvalid('Dispersive', materialId, term//': constant must be >= 1.')
            return
         end if

         hasPoles = this%existsAt(termObject, J_MAT_DISPERSIVE_POLES)
         hasResidues = this%existsAt(termObject, J_MAT_DISPERSIVE_RESIDUES)
         if (.not. (hasPoles .or. hasResidues)) then
            allocate(poles(0), residues(0))
            valid = .true.
            return
         end if
         if (.not. readComplexList(termObject, term, J_MAT_DISPERSIVE_POLES, materialId, poles)) return
         if (.not. readComplexList(termObject, term, J_MAT_DISPERSIVE_RESIDUES, materialId, residues)) return
         if (size(poles) /= size(residues)) then
            call reportInvalid('Dispersive', materialId, term//': poles and residues must have the same length.')
            return
         end if
         valid = poleResidueIsValid(poles, residues, term, materialId)
      end function

      logical function readComplexList(place, term, path, materialId, values) result(valid)
         ! Reads a list of complex numbers written as [re, im] pairs.
         type(json_value), pointer :: place
         character(len=*), intent(in) :: term, path
         integer, intent(in) :: materialId
         complex(kind=CKIND), dimension(:), allocatable, intent(out) :: values
         type(json_value), pointer :: list, item
         real(kind=RKIND), dimension(:), allocatable :: pair
         logical :: found
         integer :: k

         valid = .false.
         allocate(values(0))
         call this%core%get(place, path, list, found)
         if (.not. found) then
            call reportInvalid('Dispersive', materialId, term//': '//path//' not found.')
            return
         end if
         deallocate(values)
         allocate(values(this%core%count(list)))
         do k = 1, size(values)
            call this%core%get_child(list, k, item)
            if (allocated(pair)) deallocate(pair)
            call this%core%get(item, pair)
            if (this%core%failed()) call this%core%clear_exceptions()
            if (.not. allocated(pair)) then
               call reportInvalid('Dispersive', materialId, term//': '//path//' entries must be [re, im] pairs.')
               return
            end if
            if (size(pair) /= 2) then
               call reportInvalid('Dispersive', materialId, term//': '//path//' entries must be [re, im] pairs.')
               return
            end if
            values(k) = cmplx(pair(1), pair(2), CKIND)
         end do
         valid = .true.
      end function

      logical function poleResidueIsValid(poles, residues, term, materialId) result(valid)
         ! Poles must be stable, and the impulse response real: complex
         ! poles appear in explicit conjugate pairs with conjugate residues,
         ! and real poles have real residues.
         complex(kind=CKIND), dimension(:), intent(in) :: poles, residues
         character(len=*), intent(in) :: term
         integer, intent(in) :: materialId
         real(kind=RKIND), parameter :: TOLERANCE = 1.0e-6_RKIND
         integer :: k, m
         logical :: paired

         valid = .true.
         do k = 1, size(poles)
            if (real(poles(k)) > 0.0_RKIND) then
               call reportInvalid('Dispersive', materialId, term//': poles must have a non-positive real part.')
               valid = .false.
               return
            end if
            if (abs(aimag(poles(k))) <= TOLERANCE * abs(poles(k))) then
               if (abs(aimag(residues(k))) > TOLERANCE * abs(residues(k))) then
                  call reportInvalid('Dispersive', materialId, term//': real poles must have real residues.')
                  valid = .false.
                  return
               end if
               cycle
            end if
            paired = .false.
            do m = 1, size(poles)
               if (m == k) cycle
               if (abs(poles(m) - conjg(poles(k))) <= TOLERANCE * abs(poles(k)) .and. &
                   abs(residues(m) - conjg(residues(k))) <= TOLERANCE * abs(residues(k))) then
                  paired = .true.
                  exit
               end if
            end do
            if (.not. paired) then
               call reportInvalid('Dispersive', materialId, &
                  term//': complex poles must be listed with their conjugate pole and residue.')
               valid = .false.
               return
            end if
         end do
      end function
   end function

   subroutine matAssToCoords(this, res, mA, cellType)
      class(parser_t) :: this
      type(materialAssociation_t), intent(in) :: mA
      type(coords_t), dimension(:), pointer :: res
      integer, intent(in) :: cellType
      character(len=:), allocatable :: tagName
      type(coords_t), dimension(:), allocatable :: newCoords
      type(cell_region_t) :: cR
      type(conformal_region_t) :: conformalRegion
      integer :: nCs
      integer :: e, jIni, jEnd
      logical :: found

      ! Precount
      nCs = 0
      do e = 1, size(mA%elementIds)
         cR = this%mesh%getCellRegion(mA%elementIds(e), found)
         if (.not. found) then
            conformalRegion = this%mesh%getConformalRegion(mA%elementIds(e), found)
            if (found) cR%intervals = conformalRegion%intervals
         end if
         if (.not. found) cycle
         newCoords = cellRegionToCoords(cR, cellType)
         nCs = nCs + size(newCoords)
      end do

      ! Fills coords
      jIni = 1
      allocate(res(nCs))
      do e = 1, size(mA%elementIds)
         cR = this%mesh%getCellRegion(mA%elementIds(e), found)
         if (.not. found) then
            conformalRegion = this%mesh%getConformalRegion(mA%elementIds(e), found)
            if (found) cR%intervals = conformalRegion%intervals
         end if
         if (.not. found) cycle
         tagName = this%buildTagName(mA%materialId, mA%elementIds(e))
         newCoords = cellRegionToCoords(cR, cellType, tag=tagName)
         if (size(newCoords) == 0) cycle
         jEnd = jIni + size(newCoords) - 1
         res(jIni:jEnd) = newCoords(:)
         jIni = jEnd + 1
      end do
   end subroutine

   function readLossyThinSurfaces(this) result (res)
      class(parser_t), intent(in) :: this
      type(LossyThinSurfaces_t) :: res
      type(materialAssociation_t), dimension(:), allocatable :: mAs
      type(json_value_ptr_t) :: mat
      integer :: nLossySurfaces
      logical :: found
      integer :: i, j, k
      type(coords_t), dimension(:), pointer :: cs

      mAs = this%getMaterialAssociations([J_MAT_TYPE_MULTILAYERED_SURFACE])

      ! Precounts
      nLossySurfaces = 0
      do i = 1, size(mAs)
         call this%matAssToCoords(cs, mAs(i), CELL_TYPE_SURFEL)
         if (size(cs) > 0) nLossySurfaces = nLossySurfaces + 1
      end do

      ! Fills
      if (nLossySurfaces == 0) then
         res = emptyLossyThinSurfaces()
         return
      end if

      allocate(res%cs(nLossySurfaces))
      res%length = nLossySurfaces
      res%length_max = nLossySurfaces
      k = 1
      do i = 1, size(mAs)
         call this%matAssToCoords(cs, mAs(i), CELL_TYPE_SURFEL)
         if (size(cs) == 0) cycle
         res%cs(k) = readLossyThinSurface(mAs(i))
         k = k + 1
      end do

      do i = 1, nLossySurfaces
         if (res%nC_max < size(res%cs(i)%c)) then
            res%nC_max = size(res%cs(i)%c)
         end if
      end do

   contains
      function readLossyThinSurface(mA) result(res)
         type(materialAssociation_t), intent(in) :: mA
         type(LossyThinSurface_t) :: res
         logical :: found, hasAbsPermittivity, hasAbsPermeability
         character(len=*), parameter :: ERRORMSGINIT = "ERROR reading lossy thin surface: "
         integer :: i
         type(json_value_ptr_t) :: mat
         type(json_value), pointer :: layer
         type(json_value), pointer :: layers

         call this%matAssToCoords(res%c, mA, CELL_TYPE_SURFEL)
         res%nc = size(res%c)

         mat = this%matTable%getId(mA%materialId)
         res%files = trim(adjustl(this%getStrAt(mat%p, J_NAME, default=' ')))
         call this%core%get(mat%p, J_MAT_MULTILAYERED_SURF_LAYERS, layers)

         res%numLayers = this%core%count(layers)
         allocate(res%sigma(res%numLayers))
         allocate(res%eps(res%numLayers))
         allocate(res%mu(res%numLayers))
         allocate(res%sigmam(res%numLayers))
         allocate(res%thk(res%numLayers))
         allocate(res%sigma_devia(res%numLayers))
         allocate(res%eps_devia(res%numLayers))
         allocate(res%mu_devia(res%numLayers))
         allocate(res%sigmam_devia(res%numLayers))
         allocate(res%thk_devia(res%numLayers))
         do i = 1, res%numLayers
            call this%core%get_child(layers, i, layer)
            res%sigma(i)  = this%getRealAt(layer, J_MAT_ELECTRIC_CONDUCTIVITY, default=0.0_RKIND)
            res%sigmam(i) = this%getRealAt(layer, J_MAT_MAGNETIC_CONDUCTIVITY, default=0.0_RKIND)
            res%eps(i)    = this%getRealAt(layer, J_MAT_ABS_PERMITTIVITY, hasAbsPermittivity)
            if (.not. hasAbsPermittivity) then
               res%eps(i) = this%getRealAt(layer, J_MAT_REL_PERMITTIVITY, default=1.0_RKIND) * EPSILON_VACUUM
            end if
            res%mu(i)     = this%getRealAt(layer, J_MAT_ABS_PERMEABILITY, hasAbsPermeability)
            if (.not. hasAbsPermeability) then
               res%mu(i) = this%getRealAt(layer, J_MAT_REL_PERMEABILITY, default=1.0_RKIND) * MU_VACUUM
            end if
            res%thk(i)    = this%getRealAt(layer, J_MAT_MULTILAYERED_SURF_THICKNESS, found)
            if (.not. found) then
               call log_msg(LOG_ERROR, 'SMBJSON', ERRORMSGINIT // J_MAT_MULTILAYERED_SURF_THICKNESS // " in layer not found.")
            end if
            res%sigma_devia(i) = 0.0_RKIND
            res%eps_devia(i) = 0.0_RKIND
            res%mu_devia(i) = 0.0_RKIND
            res%sigmam_devia(i) = 0.0_RKIND
            res%thk_devia(i) = 0.0_RKIND
         end do
      end function

      function emptyLossyThinSurfaces() result (res)
         type(LossyThinSurfaces_t) :: res
         allocate(res%cs(0))
         res%length = 0
         res%length_max = 0
         res%nC_max = 0
      end function
   end function

   function readPlanewaves(this) result (res)
      class(parser_t) :: this
      type(PlaneWaves_t) :: res
      type(json_value), pointer :: sources
      type(json_value_ptr_t), allocatable :: pws(:)
      integer :: i
      logical :: found

      call this%core%get(this%root, J_SOURCES, sources, found)

      if (.not. found) then
         allocate(res%collection(0))
         res%nc = size(res%collection)
         res%nc_max = size(res%collection)
         return
      end if

      pws = this%jsonValueFilterByKeyValue(sources, J_TYPE, J_SRC_TYPE_PW)

      allocate(res%collection(size(pws)))
      do i=1, size(pws)
         res%collection(i) = readPlanewave(pws(i)%p)
      end do
      res%nc = size(res%collection)
      res%nc_max = size(res%collection)

   contains
      function readPlanewave(pw) result (res)
         type(PlaneWave_t) :: res
         type(json_value), pointer :: pw

         character(len=:), allocatable :: label
         logical :: found

         res%sourceFileName = trim(adjustl(this%getStrAt(pw,J_SRC_MAGNITUDE_FILE)))

         res%atributo = "LOCKED"

         res%theta = this%getRealAt(pw, J_SRC_PW_DIRECTION//'.'//J_SRC_PW_THETA)
         res%phi = this%getRealAt(pw, J_SRC_PW_DIRECTION//'.'//J_SRC_PW_PHI)
         res%alpha = this%getRealAt(pw, J_SRC_PW_POLARIZATION//'.'//J_SRC_PW_THETA)
         res%beta = this%getRealAt(pw, J_SRC_PW_POLARIZATION//'.'//J_SRC_PW_PHI)
         block
            type(cell_interval_t), dimension(:), allocatable :: cellIntervals
            type(coords_t), dimension(:), allocatable :: nfdeCoords
            cellIntervals = this%getSingleVolumeInElementsIds(pw)
            if (size(cellIntervals) == 0) return
            nfdeCoords = cellIntervalsToCoords(cellIntervals)
            res%coor1 = [nfdeCoords(1)%Xi, nfdeCoords(1)%Yi, nfdeCoords(1)%Zi]
            res%coor2 = [nfdeCoords(1)%Xe, nfdeCoords(1)%Ye, nfdeCoords(1)%Ze]
         end block

         res%isRC = .false.
         res%nummodes = 1
         res%incertmax = 0.0_RKIND
      end function
   end function

   function readNodalSources(this) result (res)
      type(NodSource_t) :: res
      class(parser_t) :: this
      type(json_value), pointer :: sources
      type(json_value_ptr_t), dimension(:), allocatable :: nodSrcs
      logical :: found
      integer :: i

      call this%core%get(this%root, J_SOURCES, sources, found)
      if (.not. found) then
         allocate(res%NodalSource(0))
         return
      end if

      nodSrcs = this%jsonValueFilterByKeyValues(sources, J_TYPE, [J_SRC_TYPE_NS])
      if (size(nodSrcs) == 0) then
         allocate(res%NodalSource(0))
         return
      end if

      allocate(res%NodalSource(size(nodSrcs)))
      res%n_nodSrc = size(nodSrcs)
      res%n_nodSrc_max = size(nodSrcs)
      do i = 1, size(nodSrcs)
         res%NodalSource(i) = readField(nodSrcs(i)%p)
      end do
      do i = 1, size(nodSrcs)
         res%n_C1P_max = max(res%n_C1P_max, res%NodalSource(i)%n_C1P)
         res%n_C2P_max = max(res%n_C2P_max, res%NodalSource(i)%n_C2P)
      end do
      if (res%n_nodSrc > 0) then
         if (res%n_C1P_max == 0) res%n_C1P_max = 1
         if (res%n_C2P_max == 0) res%n_C2P_max = 1
      end if

   contains
      function readField(jns) result(res)
         type(Curr_Field_Src_t) :: res
         type(json_value), pointer :: jns, entry
         integer, dimension(:), allocatable :: elementIds
         character(len=BUFSIZE) :: nodalSourceName
         type(coords_scaled_t), dimension(:), pointer :: allCoords
         integer :: j, cnt_c1p, cnt_c2p

         select case (this%getStrAt(jns, J_FIELD, default=J_FIELD_CURRENT))
          case (J_FIELD_CURRENT)
            res%isElec = .true.
          case default
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading current field source. Field label not recognized.')
         end select

         select case (this%getStrAt(jns, J_SRC_NS_HARDNESS, default=J_SRC_NS_HARDNESS_SOFT))
          case (J_SRC_NS_HARDNESS_SOFT)
            res%isHard = .false.
          case (J_SRC_NS_HARDNESS_HARD)
            res%isHard = .true.
          case default
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading current field source. Hardness label not recognized.')
          end select

         res%isInitialValue = .false.

         res%nombre = trim(adjustl(this%getStrAt(jns, J_SRC_MAGNITUDE_FILE)))

         nodalSourceName = this%getStrAt(jns, J_NAME, default=' ')

         elementIds = this%getIntsAt(jns, J_ELEMENTIDS)
         block
            type(cell_region_t), dimension(:), allocatable :: cRs
            integer :: k
            cRs = this%mesh%getCellRegions(elementIds)
            do j = 1, size(cRs)
               do k = 1, size(cRs(j)%intervals)
                  if (cRs(j)%intervals(k)%getSize() == 0) then
                     call log_msg(LOG_ERROR, 'SMBJSON', 'Nodal source "'//trim(adjustl(nodalSourceName))// &
                        '" is defined over an interval with zero length. Nodal sources must be '// &
                        'defined over oriented lines.')
                  else if (cRs(j)%intervals(k)%getType() /= CELL_TYPE_LINEL) then
                     call log_msg(LOG_ERROR, 'SMBJSON', 'Nodal source "'//trim(adjustl(nodalSourceName))// &
                        '" must be defined over intervals describing oriented lines only.')
                  end if
               end do
            end do
            call cellRegionsToScaledCoords(allCoords, cRs)
         end block

         cnt_c1p = 0
         cnt_c2p = 0
         do j = 1, size(allCoords)
            if (allCoords(j)%Xi == allCoords(j)%Xe .and. &
                allCoords(j)%Yi == allCoords(j)%Ye .and. &
                allCoords(j)%Zi == allCoords(j)%Ze) then
               cnt_c1p = cnt_c1p + 1
            else
               cnt_c2p = cnt_c2p + 1
            end if
         end do

         if (cnt_c1p > 0) allocate(res%c1P(cnt_c1p))
         if (cnt_c2p > 0) allocate(res%c2P(cnt_c2p))
         cnt_c1p = 0
         cnt_c2p = 0
         do j = 1, size(allCoords)
            if (allCoords(j)%Xi == allCoords(j)%Xe .and. &
                allCoords(j)%Yi == allCoords(j)%Ye .and. &
                allCoords(j)%Zi == allCoords(j)%Ze) then
               cnt_c1p = cnt_c1p + 1
               res%c1P(cnt_c1p) = allCoords(j)
            else
               cnt_c2p = cnt_c2p + 1
               res%c2P(cnt_c2p) = allCoords(j)
            end if
         end do
         res%n_C1P = cnt_c1p
         res%n_C2P = cnt_c2p

         deallocate(allCoords)

      end function
   end function

   function readProbes(this) result (res)
      class(parser_t) :: this
      type(Sondas_t) :: res
      type(json_value), pointer :: allProbes
      type(json_value_ptr_t), dimension(:), allocatable :: ps
      ! The only oldProbe present in the format is the far field.
      character(len=*), dimension(1), parameter :: VALIDTYPES = [J_PR_TYPE_FARFIELD]
      integer :: i
      logical :: found

      call this%core%get(this%root, J_PROBES, allProbes, found)
      if (.not. found) then
         allocate(res%probes(0))
         res%n_probes = size(res%probes)
         res%n_probes_max = size(res%probes)
         return
      end if

      ps = this%jsonValueFilterByKeyValues(allProbes, J_TYPE, VALIDTYPES)

      res%n_probes = size(ps)
      res%n_probes_max = size(ps)
      allocate(res%probes(size(ps)))
      do i=1, size(ps)
         res%probes(i) = readFarFieldProbe(ps(i)%p)
      end do

   contains
      function readFarFieldProbe(p) result (res)
         type(abstractSonda_t) :: res
         type(json_value), pointer :: p
         type(Sonda_t), pointer :: ff
         character(len=:), allocatable :: outputName
         logical :: transferFunctionFound
         type(domain_t) :: domain

         res%n_FarField = 1
         res%n_FarField_max = 1
         allocate(res%FarField(1))
         ff => res%FarField(1)%probe

         ff%grname = " "
         outputName = this%getStrAt(p, J_NAME)
         ff%outputrequest = trim(adjustl(outputName))

         ! Far fields only accept frequency domains.
         domain = this%getDomain(p, J_PR_DOMAIN)
         if (domain%type2 /= NP_T2_FREQ) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Only frequency domain is accepted for far field probes.")
         end if
         ff%tstart = 0.0_RKIND
         ff%tstop = 0.0_RKIND
         ff%tstep = 0.0_RKIND
         ff%fstart = domain%fstart
         ff%fstop = domain%fstop
         ff%fstep = domain%fstep

         block
            logical :: sourcesFound
            type(json_value), pointer :: sources, src
            character(len=:), allocatable :: fn

            fn = this%getStrAt(p, J_PR_DOMAIN//J_PR_DOMAIN_MAGNITUDE_FILE, found=transferFunctionFound)
            if (.not. transferFunctionFound) then
               call this%core%get(this%root, J_SOURCES, sources, sourcesFound)
               if (sourcesFound) then
                  if (this%core%count(sources) == 1) then
                     call this%core%get_child(sources, 1, src)
                     fn = this%getStrAt(src, J_SRC_MAGNITUDE_FILE, found=transferFunctionFound)
                  end if
               end if
            end if

            if (transferFunctionFound) then
               ff%FileNormalize = trim(adjustl(fn))
            else
               ff%FileNormalize = " "
            end if

         end block

         if (domain%isLogarithmicFrequencySpacing) then
            call appendLogSufix(ff%outputrequest)
         end if

         block
            type(coords_t), dimension(:), allocatable :: nfdeCoords
            nfdeCoords = &
               cellIntervalsToCoords(this%getSingleVolumeInElementsIds(p))
            ff%n_cord = 2
            ff%n_cord_max = 2
            allocate(ff%i(2))
            allocate(ff%j(2))
            allocate(ff%k(2))
            allocate(ff%node(0))
            ff%i(1) = nfdeCoords(1)%Xi
            ff%i(2) = nfdeCoords(1)%Xe
            ff%j(1) = nfdeCoords(1)%Yi
            ff%j(2) = nfdeCoords(1)%Ye
            ff%k(1) = nfdeCoords(1)%Zi
            ff%k(2) = nfdeCoords(1)%Ze
         end block

         block
            call readDirection(&
               p, J_PR_FAR_FIELD_PHI, ff%phistart, ff%phistop, ff%phistep)
            call readDirection(&
               p, J_PR_FAR_FIELD_THETA, ff%thetastart, ff%thetastop, ff%thetastep)
         end block
      end function

      subroutine readDirection(p, label, initialValue, finalValue, step)
         type(json_value), pointer :: p
         type(json_value), pointer :: dir
         character(len=*), intent(in) :: label
         logical :: found
         real(kind=rkind), intent(inout) :: initialValue, finalValue, step

         call this%core%get(p, label, dir, found=found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading far field probe. Direction label not found.")
         end if
         initialValue = this%getRealAt(dir, J_PR_FAR_FIELD_DIR_INITIAL)
         finalValue   = this%getRealAt(dir, J_PR_FAR_FIELD_DIR_FINAL)
         step    = this%getRealAt(dir, J_PR_FAR_FIELD_DIR_STEP)
      end subroutine
   end function

   function readMoreProbes(this) result (res)
      class(parser_t) :: this
      type(MasSondas_t) :: res
      type(json_value), pointer :: allProbes
      type(json_value_ptr_t), dimension(:), allocatable :: ps

      integer :: i
      character(len=*), dimension(2), parameter :: VALIDTYPES = &
         [J_PR_TYPE_POINT, J_PR_TYPE_LINE]
      logical :: found
      character(len=:), allocatable :: probeLbl
      integer :: filtered_size, n

      call this%core%get(this%root, J_PROBES, allProbes, found)
      if (.not. found) then
         allocate(res%collection(0))
         res%length = size(res%collection)
         res%length_max = size(res%collection)
         res%len_cor_max = 0
         return
      end if

      ps = this%jsonValueFilterByKeyValues(allProbes, J_TYPE, VALIDTYPES)
      
      filtered_size = 0
      do i=1, size(ps)
         if (isMoreProbe(ps(i)%p)) then
            filtered_size = filtered_size + 1
         end if
      end do

      n = 1
      allocate(res%collection(filtered_size))
      do i=1, size(ps)
         if (isMoreProbe(ps(i)%p)) then
            probeLbl = this%getStrAt(ps(i)%p, J_TYPE, default=J_FIELD_ELECTRIC)
            if (probeLbl == J_PR_TYPE_POINT) then
               res%collection(n) = readPointProbe(ps(i)%p)
               n = n + 1
            else if (probeLbl == J_PR_TYPE_LINE) then
               res%collection(n) = readLineProbe(ps(i)%p)
               n = n + 1
            end if
         end if
      end do

      res%length = size(res%collection)
      res%length_max = size(res%collection)
      do i=1, size(res%collection)
          if (size(res%collection(i)%cordinates) > res%len_cor_max) then
              res%len_cor_max = size(res%collection(i)%cordinates)
         end if
      end do
   contains
      logical function isMoreProbe(p)
         type(json_value), pointer :: p
         isMoreProbe = isPointProbe(p) &
            .or. isLineProbe(p)
      end function

      logical function isLineProbe(p)
         type(json_value), pointer :: p
         isLineProbe = this%getStrAt(p, J_TYPE) == J_PR_TYPE_LINE
      end function

      logical function isPointProbe(p)
         type(json_value), pointer :: p
         character(len=:), allocatable :: typeLabel, fieldLabel
         logical :: found

         typeLabel = this%getStrAt(p, J_TYPE, found=found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Point probe type label not found.")
         end if
         if (typeLabel /= J_PR_TYPE_POINT) then
            isPointProbe = .false.
            return
         end if

         fieldLabel = this%getStrAt(p, J_FIELD, default=J_FIELD_ELECTRIC)
         if (fieldLabel == J_FIELD_ELECTRIC .or. &
               fieldLabel == J_FIELD_MAGNETIC) then
            isPointProbe = .true.
         else
            isPointProbe = .false.
         end if
      end function

      function readLineProbe(p) result (res)
         type(MasSonda_t) :: res
         type(json_value), pointer :: p
         integer :: i
         character(len=:), allocatable :: outputName
         type(linel_t), dimension(:), allocatable :: linels
         type(polyline_t) :: polyline

         integer, dimension(:), allocatable :: elemIds
         logical :: elementIdsFound, nameFound

         outputName = this%getStrAt(p, J_NAME, found=nameFound)
         if (.not. nameFound) then 
            call log_msg(LOG_ERROR, 'SMBJSON', "name entry not found for probe.")
         end if
         res%outputrequest = trim(adjustl(outputName))

         call setDomain(res, this%getDomain(p, J_PR_DOMAIN))

         elemIds = this%getIntsAt(p, J_ELEMENTIDS, found=elementIdsFound)
         if (.not. elementIdsFound) then
            call log_msg(LOG_ERROR, 'SMBJSON', "element ids entry not found for probe.")
         end if
         if (size(elemIds) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "point probe must contain a single element id.")
         end if

         polyline = this%mesh%getPolyline(elemIds(1))
         linels = this%mesh%polylineToLinels(polyline)
         allocate(res%cordinates(size(linels)))
         do i = 1, size(linels)
            res%cordinates(i)%Xi = linels(i)%cell(1)
            res%cordinates(i)%Yi = linels(i)%cell(2)
            res%cordinates(i)%Zi = linels(i)%cell(3)
            select case(abs(linels(i)%orientation))
            case(1)
               res%cordinates(i)%Xe = linels(i)%cell(1)+1
            case(2)
               res%cordinates(i)%Ye = linels(i)%cell(2)+1
            case(3)
               res%cordinates(i)%Ze = linels(i)%cell(3)+1
            end select
            res%cordinates(i)%or = sign(NP_COR_LINE, linels(i)%orientation)
            res%cordinates(i)%tag = trim(adjustl(outputName))
         end do

         res%len_cor = 1

      end function

      function readPointProbe(p) result (res)
         type(MasSonda_t) :: res
         type(json_value), pointer :: p, dirLabelPtr
         character(len=1), dimension(:), allocatable :: dirLabels
         integer :: i, j, k
         character(len=:), allocatable :: typeLabel, fieldLabel, outputName, dirLabel
         type(pixel_t) :: pixel

         integer, dimension(:), allocatable :: elemIds
         logical :: elementIdsFound, typeLabelFound, dirLabelsFound, fieldLabelFound, nameFound

         outputName = this%getStrAt(p, J_NAME, found=nameFound)
         if (.not. nameFound) then 
            call log_msg(LOG_ERROR, 'SMBJSON', "Point probes must define a name.")
         end if
         res%outputrequest = trim(adjustl(outputName))

         call setDomain(res, this%getDomain(p, J_PR_DOMAIN))

         elemIds = this%getIntsAt(p, J_ELEMENTIDS, found=elementIdsFound)
         if (.not. elementIdsFound) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Element ids entry not found for probe.")
         end if
         if (size(elemIds) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Point probe must contain a single element id.")
         end if

         pixel = getPixelFromElementId(this%mesh, elemIds(1))

         typeLabel = this%getStrAt(p, J_TYPE, found=typeLabelFound)
         if (.not. typeLabelFound) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Point probe type label not found.")
         end if
         select case (typeLabel)
          case (J_PR_TYPE_POINT)
            call this%core%get(p, J_PR_POINT_DIRECTIONS, dirLabelPtr, found=dirLabelsFound)
            if(dirLabelsFound) then
               dirLabels = buildDirLabels(dirLabelPtr)
            else
               dirLabels = [J_DIR_X, J_DIR_Y, J_DIR_Z]
            end if
            fieldLabel = this%getStrAt(p, J_FIELD, default=J_FIELD_ELECTRIC, found=fieldLabelFound)
            allocate(res%cordinates(size(dirLabels)))
            do j = 1, size(dirLabels)
               res%cordinates(j)%tag = outputName
               res%cordinates(j)%Xi = int(pixel%cell(1))
               res%cordinates(j)%Yi = int(pixel%cell(2))
               res%cordinates(j)%Zi = int(pixel%cell(3))
               res%cordinates(j)%Or = strToFieldType(fieldLabel, dirLabels(j))
            end do
         end select

         res%len_cor = size(res%cordinates)
      end function

      function buildDirLabels(dirLabelsPtr) result (res)
         type(json_value), pointer, intent(in) :: dirLabelsPtr
         character(len=1), dimension(:), allocatable :: res
         type(json_value), pointer :: child
         character(len=:), allocatable :: str
         integer :: i
         allocate(res(this%core%count(dirLabelsPtr)))
         do i = 1, this%core%count(dirLabelsPtr)
            call this%core%get_child(dirLabelsPtr, i, child)
            call this%core%get(child, str)
            res(i) = str
         end do
      end function

      subroutine setDomain(res, domain)
         type(MasSonda_t), intent(inout) :: res
         type(domain_t), intent(in) :: domain

         res%tstart = domain%tstart
         res%tstep  = domain%tstep
         res%tstop  = domain%tstop
         res%fstart = domain%fstart
         res%fstep  = domain%fstep
         res%fstop  = domain%fstop
         if (allocated(domain%filename)) then
            res%filename = domain%filename
         else
            res%filename = " "
         end if
         res%type1  = domain%type1
         res%type2  = domain%type2

         if (domain%isLogarithmicFrequencySpacing) then
            call appendLogSufix(res%outputrequest)
         end if
      end subroutine

      function strToFieldType(fieldLabel, dirLabel) result(res)
         integer(kind=4) :: res
         character(len=:), allocatable, intent(in) :: fieldLabel
         character(len=1), intent(in), optional :: dirLabel
         select case (fieldLabel)
          case (J_FIELD_ELECTRIC)
            if (.not. present(dirLabel)) then
               call log_msg(LOG_ERROR, 'SMBJSON', "Dir label must be present for electric field probes.")
            end if
            select case (dirLabel)
             case (J_DIR_X)
               res = NP_COR_EX
             case (J_DIR_Y)
               res = NP_COR_EY
             case (J_DIR_Z)
               res = NP_COR_EZ
             case default
               call log_msg(LOG_ERROR, 'SMBJSON', "Invalid dir label for electric field probe.")
            end select
          case (J_FIELD_MAGNETIC)
            if (.not. present(dirLabel)) then
               call log_msg(LOG_ERROR, 'SMBJSON', "Dir label must be present for magnetic field probes.")
            end if
            select case (dirLabel)
             case (J_DIR_X)
               res = NP_COR_HX
             case (J_DIR_Y)
               res = NP_COR_HY
             case (J_DIR_Z)
               res = NP_COR_HZ
             case default
               call log_msg(LOG_ERROR, 'SMBJSON', "Invalid dir label for magnetic field probe.")
            end select
          case (J_FIELD_CURRENT)
            res = NP_COR_WIRECURRENT
          case (J_FIELD_VOLTAGE)
            res = NP_COR_DDP
          case (J_FIELD_CHARGE)
            res = NP_COR_CHARGE
          case default
            call log_msg(LOG_ERROR, 'SMBJSON', "Invalid field label for point/wire probe.")
         end select
      end function
   end function

   function readBlockProbes(this) result (res)
      class(parser_t) :: this
      type(BloqueProbes_t) :: res
      type(json_value_ptr_t), dimension(:), allocatable :: bps
      type(json_value), pointer :: probes
      logical :: found
      integer :: i

      call this%core%get(this%root, J_PROBES, probes, found)
      if (.not. found) then
         allocate(res%bp(0))
         return
      end if

      bps = this%jsonValueFilterByKeyValues(probes, J_TYPE, [J_PR_TYPE_BULK_CURRENT])
      if (size(bps) == 0) then
         allocate(res%bp(0))
         return
      end if

      res%n_bp = size(bps)
      res%n_bp_max = size(bps)
      allocate(res%bp(size(bps)))
      do i = 1, size(bps)
         res%bp(i) = readBlockProbe(bps(i)%p)
      end do
   contains
      function readBlockProbe(bp) result(res)
         type(BloqueProbe_t) :: res
         type(json_value), pointer :: bp
         type(coords_t), dimension(:), allocatable :: cs
         type(cell_region_t), dimension(:), allocatable :: cRs

         character(len=1) :: direction

         cRs = this%mesh%getCellRegions(this%getIntsAt(bp, J_ELEMENTIDS))
         if (size(cRs) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Bulk current probe must be defined by a single cell region.")
         end if

         if (size(cRs(1)%intervals) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Bulk current probe must be defined by a single cell interval.")
         end if 
         cs = cellIntervalsToCoords(cRs(1)%intervals)

         res%i1  = cs(1)%xi
         res%i2  = cs(1)%xe
         res%j1  = cs(1)%yi
         res%j2  = cs(1)%ye
         res%k1  = cs(1)%zi
         res%k2  = cs(1)%ze
         res%nml = abs(cs(1)%Or)
         if (res%nml == 0) then !DIR_NULL
            direction = this%getStrAt(bp, J_DIR)
            select case(trim(adjustl(direction)))
            case(J_DIR_X); res%nml = 1 !DIR_X
            case(J_DIR_Y); res%nml = 2 !DIR_Y
            case(J_DIR_Z); res%nml = 3 !DIR_Z
            case default; call log_msg(LOG_WARN, 'SMBJSON', 'Null direction detected for bulk probe. Check definition')
            end select
         end if

         res%outputrequest = trim(adjustl(this%getStrAt(bp, J_NAME)))
         call setDomain(res, this%getDomain(bp, J_PR_DOMAIN))

         res%skip = 1
         res%tag = trim(adjustl(this%getStrAt(bp, J_NAME, default=" ")))
         res%t = BCELECT

      end function

      subroutine setDomain(res, domain)
         type(BloqueProbe_t), intent(inout) :: res
         type(domain_t), intent(in) :: domain

         res%tstart = domain%tstart
         res%tstep = domain%tstep
         res%tstop = domain%tstop
         res%fstart = domain%fstart
         res%fstep = domain%fstep
         res%fstop = domain%fstop
         if (allocated(domain%filename)) then
            res%FileNormalize = domain%filename
         else
            res%fileNormalize = " "
         end if
         res%type2  = domain%type2

         if (domain%isLogarithmicFrequencySpacing) then
            call appendLogSufix(res%outputrequest)
         end if
      end subroutine
   end function

   function readVolumicProbes(this) result (res)
      class(parser_t) :: this
      type(VolProbes_t) :: res
      type(json_value_ptr_t), dimension(:), allocatable :: ps
      type(json_value), pointer :: probes
      logical :: found
      integer :: i

      call this%core%get(this%root, J_PROBES, probes, found)
      if (.not. found) then
         res = buildNoVolProbes()
         return
      end if

      ps = this%jsonValueFilterByKeyValues(probes, J_TYPE, [J_PR_TYPE_MOVIE])
      if (size(ps) == 0) then
         res = buildNoVolProbes()
         return
      end if

      res%length = size(ps)
      res%length_max = size(ps)
      res%len_cor_max = 2*size(ps)
      allocate(res%collection(size(ps)))
      do i = 1, size(ps)
         res%collection(i) = readVolProbe(ps(i)%p)
      end do

   contains
      function buildNoVolProbes() result(res)
         type(VolProbes_t) :: res
         allocate(res%collection(0))
         res%length = 0
         res%length_max = 0
         res%len_cor_max = 0
      end function

      function readVolProbe(p) result(res)
         type(VolProbe_t) :: res
         type(json_value), pointer :: p, compsPtr, compPtr
         type(coords_t), dimension(:), allocatable :: cs
         type(cell_region_t), dimension(:), allocatable :: cRs
         character(len=:), allocatable :: fieldType, component
         integer :: i
         integer :: numberOfComponents
         logical :: componentsFound

         cRs = this%mesh%getCellRegions(this%getIntsAt(p, J_ELEMENTIDS))
         if (size(cRs) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Movie probe must be defined over a single cell region.")
         end if

         if (size(cRs(1)%intervals) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Movie probe must be defined by a single cell interval.")
         end if
         cs = cellIntervalsToCoords(cRs(1)%intervals)

         fieldType = this%getStrAt(p, J_FIELD, default=J_FIELD_ELECTRIC)
         call this%core%get(p, J_PR_MOVIE_COMPONENT, compsPtr, found=componentsFound)
         allocate(res%cordinates(1))
         res%cordinates(1) = cs(1)
         if (componentsFound) then
            call this%core%get(compsPtr, component)
         else
            component = J_DIR_M
         end if
         res%cordinates(1)%Or  = buildVolProbeType(fieldType, component)
         res%len_cor = size(res%cordinates)

         res%outputrequest = trim(adjustl(this%getStrAt(p, J_NAME, default=" ")))
         call setDomain(res, this%getDomain(p, J_PR_DOMAIN))
      end function

      integer function buildVolProbeType(fieldType, component) result(res)
         character(len=:), allocatable, intent(in) :: fieldType, component
         select case (fieldType)
         case (J_FIELD_ELECTRIC)
            select case (component)
            case (J_DIR_X)
               res = IEXC
            case (J_DIR_Y)
               res = IEYC
            case (J_DIR_Z)
               res = IEZC
            case (J_DIR_M)
               res = IMEC
            end select
         case (J_FIELD_MAGNETIC)
            select case (component)
            case (J_DIR_X)
               res = IHXC
            case (J_DIR_Y)
               res = IHYC
            case (J_DIR_Z)
               res = IHZC
            case (J_DIR_M)
               res = IMHC
            end select
         case (J_FIELD_CURRENT_DENSITY)
            select case (component)
            case (J_DIR_X)
               res = ICURX
            case (J_DIR_Y)
               res = ICURY
            case (J_DIR_Z)
               res = ICURZ
            case (J_DIR_M)
               res = ICUR
            end select
         case default
            call log_msg(LOG_ERROR, 'SMBJSON', "Invalid field type for movie probe.")
         end select
      end function

      subroutine setDomain(res, domain)
         type(VolProbe_t), intent(inout) :: res
         type(domain_t), intent(in) :: domain

         res%tstart = domain%tstart
         res%tstep = domain%tstep
         res%tstop = domain%tstop
         res%fstart = domain%fstart
         res%fstep = domain%fstep
         res%fstop = domain%fstop
         if (allocated(domain%filename)) then
            res%filename = domain%filename
         else
            res%filename = " "
         end if
         res%type2 = domain%type2

         if (domain%isLogarithmicFrequencySpacing) then
            call appendLogSufix(res%outputrequest)
         end if
      end subroutine
   end function

   subroutine appendLogSufix(fn)
      character(len=BUFSIZE), intent(inout) :: fn
      character(len=*), parameter :: SMBJSON_LOG_SUFFIX = "_log_"
      fn = trim(fn) // SMBJSON_LOG_SUFFIX
   end subroutine

   function readThinSlots(this) result (res)
      class(parser_t) :: this
      type(ThinSlots_t) :: res

      type(materialAssociation_t), dimension(:), allocatable :: mAs
      integer :: i

      mAs = this%getMaterialAssociations([J_MAT_TYPE_SLOT])
      if (size(mAs) == 0) then
         allocate(res%tg(0))
         return
      end if

      res%n_tg = size(mAs)
      allocate(res%tg(res%n_tg))
      do i = 1, size(mAs)
         res%tg(i) = readThinSlot(mAs(i))
      end do
   contains
      function readThinSlot(mA) result(res)
         type(materialAssociation_t), intent(in) :: mA
         type(ThinSlot_t) :: res
         type(coords_t), dimension(:), pointer :: cs
         type(json_value_ptr_t) :: mat
         logical :: found

         mat = this%matTable%getId(mA%materialId)
         res%width = this%getRealAt(mat%p, J_MAT_THINSLOT_WIDTH, found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Unable to read thin slot: " // J_MAT_THINSLOT_WIDTH // " not found.")
         end if

         call this%matAssToCoords(cs, mA, CELL_TYPE_LINEL)
         if (size(cs) > 0) then
            call coordsToThinSlotComp(res%tgc, cs)
            res%n_tgc = size(res%tgc)
         else
            if (associated(cs)) deallocate(cs)
            call this%matAssToCoords(cs, mA, CELL_TYPE_SURFEL)
            if (size(cs) > 0) then
               ! Surface topology is preprocessing, not parsing. Keep the raw
               ! intervals and expand them after MPI partition rotation.
               allocate(res%surfaceCoords(size(cs)))
               res%surfaceCoords = cs
            else
               ! Meshers may collapse a slot to zero length. Such a slot is
               ! valid input and simply contributes no components.
               allocate(res%tgc(0))
               res%n_tgc = 0
            end if
         end if
         if (associated(cs)) deallocate(cs)

      end function

      subroutine coordsToThinSlotComp(tc, cs)
         type(coords_t), dimension(:), pointer, intent(in) :: cs
         type(ThinSlotComp_t), dimension(:), pointer :: tc
         integer :: i, j, k
         integer :: nTgc, nXYZ
         ! Precount
         nTgc = 0
         do i = 1, size(cs)
            nXYZ =  (cs(i)%xe - cs(i)%xi + 1) * &
                    (cs(i)%ye - cs(i)%yi + 1) * &
                    (cs(i)%ze - cs(i)%zi + 1)
            nTgc = nTgc + nXYZ
         end do

         ! Fill along the linel orientation axis
         j = 1
         allocate(tc(nTgc))
         do i = 1, size(cs)
            select case (abs(cs(i)%Or))
            case (IEX)
               do k = 1, (cs(i)%xe - cs(i)%xi + 1)
                  tc(j) = buildBaseThinSlotComponent(cs(i))
                  tc(j)%i = cs(i)%xi + k - 1
                  j = j + 1
               end do
            case (IEY)
               do k = 1, (cs(i)%ye - cs(i)%yi + 1)
                  tc(j) = buildBaseThinSlotComponent(cs(i))
                  tc(j)%j = cs(i)%yi + k - 1
                  j = j + 1
               end do
            case (IEZ)
               do k = 1, (cs(i)%ze - cs(i)%zi + 1)
                  tc(j) = buildBaseThinSlotComponent(cs(i))
                  tc(j)%k = cs(i)%zi + k - 1
                  j = j + 1
               end do
            end select
         end do
      end subroutine

      function buildBaseThinSlotComponent(cs) result(res)
         type(coords_t), intent(in) :: cs
         type(ThinSlotComp_t) :: res
         res%i = cs%xi
         res%j = cs%yi
         res%k = cs%zi
         res%dir = abs(cs%Or)
         res%Or = cs%Or
         res%tag = cs%tag
      end function
   end function

   subroutine readThinWires(this, res, sonda)
      class(parser_t) :: this
      type(ThinWires_t), intent(out) :: res
      type(MasSondas_t), intent(inout) :: sonda
      type(materialAssociation_t), dimension(:), allocatable :: mAs
      integer :: i, j, nGlobal, nNodes
      integer, dimension(:), allocatable :: nodeCoordIds, nodeNodeIdx
      logical :: found

      mAs = this%getMaterialAssociations([J_MAT_TYPE_WIRE])

      ! Pre-allocates thin wires.
      block
         integer :: nTw
         nTw = 0
         if (size(mAs) /=0) then
            do i = 1, size(mAs)
               if (isThinWire(mAs(i))) nTw = nTw+1
            end do
         end if

         allocate(res%tw(nTw))
         res%n_tw = size(res%tw)
         res%n_tw_max = size(res%tw)
      end block

      nGlobal = 0
      nNodes = 0
      allocate(nodeCoordIds(2 * res%n_tw))
      allocate(nodeNodeIdx(2 * res%n_tw))
      j = 1
      if (size(mAs) /=0) then
         do i = 1, size(mAs)
            if (isThinWire(mAs(i))) then
               res%tw(j) = readThinWire(mAs(i))
               j = j+1
            end if
         end do
      end if

#ifndef CompileWithMTLN
      ! Classic wire probes refer to the solver node numbering generated above.
      block
         type(json_value), pointer :: allProbes
         type(json_value_ptr_t), dimension(:), allocatable :: wireProbePs
         type(MasSonda_t), dimension(:), pointer :: newCollection
         integer :: nWireProbes, nExisting, k

         call this%core%get(this%root, J_PROBES, allProbes, found)
         if (found) then
            wireProbePs = [this%jsonValueFilterByKeyValue(allProbes, J_TYPE, J_PR_TYPE_WIRE)]
            nWireProbes = size(wireProbePs)
            if (nWireProbes > 0) then
               nExisting = sonda%length
               allocate(newCollection(nExisting + nWireProbes))
               if (nExisting > 0) newCollection(1:nExisting) = sonda%collection(1:nExisting)
               do k = 1, nWireProbes
                  newCollection(nExisting + k) = readWireProbe(wireProbePs(k)%p)
               end do
               deallocate(sonda%collection)
               sonda%collection => newCollection
               sonda%length = nExisting + nWireProbes
               sonda%length_max = sonda%length
            end if
         end if
      end block

      do i = 1, size(sonda%collection)
         sonda%len_cor_max = max(sonda%len_cor_max, size(sonda%collection(i)%cordinates))
      end do
#endif

   contains
      function readThinWire(cable) result(res)
         type(ThinWire_t) :: res
         type(materialAssociation_t), intent(in) :: cable

         character(len=:), allocatable :: entry
         type(json_value), pointer :: je, je2
         integer :: i
         logical :: found
         real(kind=RKIND) :: radius, resistance, inductance
         block
            type(json_value_ptr_t) :: m
            m = this%matTable%getId(cable%materialId)
            radius = this%getRealAt(m%p, J_MAT_WIRE_RADIUS)
            resistance = this%getRealAt(m%p, J_MAT_WIRE_RESISTANCE, default=0.0_RKIND)
            inductance = this%getRealAt(m%p, J_MAT_WIRE_INDUCTANCE, default=0.0_RKIND)
            res%rad = radius
            res%res = resistance
            res%ind = inductance
            res%dispfile = trim(adjustl(" "))
            res%dispfile_LeftEnd = trim(adjustl(" "))
            res%dispfile_RightEnd = trim(adjustl(" "))
         end block

         block
            type(json_value_ptr_t) :: terminal
            type(thinwiretermination_t) :: term
            character(len=:), allocatable :: label
            terminal = this%matTable%getId(cable%initialTerminalId)
            term = readThinWireTermination(terminal%p)
            res%tl = term%terminationType
            res%R_LeftEnd = term%r
            res%L_LeftEnd = term%l
            res%C_LeftEnd = term%c
            res%dispfile_LeftEnd = trim(adjustl(" "))
         end block

         block
            type(json_value_ptr_t) :: terminal
            type(thinwiretermination_t) :: term
            terminal = this%matTable%getId(cable%endTerminalId)
            term = readThinWireTermination(terminal%p)
            res%tr = term%terminationType
            res%R_RightEnd = term%r
            res%L_RightEnd = term%l
            res%C_RightEnd = term%c
            res%dispfile_RightEnd = trim(adjustl(" "))
         end block

         block
            type(linel_t), dimension(:), allocatable :: linels
            type(polyline_t) :: polyline
            character (len=MAX_LINE) :: tagLabel
            type(generator_description_t), dimension(:), allocatable :: genDesc

            polyline = this%mesh%getPolyline(cable%elementIds(1))
            linels = this%mesh%polylineToLinels(polyline)

            if (cable%hasTotalResistance) then
               block
                  type(Desplazamiento_t) :: despl
                  real(kind=RKIND) :: totalLength, stepSize
                  integer :: k
                  despl = this%readGrid()
                  totalLength = 0.0_RKIND
                  do k = 1, size(linels)
                     select case(abs(linels(k)%orientation))
                     case(DIR_X)
                        if (size(despl%desX) == 1) then
                           stepSize = despl%desX(1)
                        else
                           stepSize = despl%desX(linels(k)%cell(1))
                        end if
                     case(DIR_Y)
                        if (size(despl%desY) == 1) then
                           stepSize = despl%desY(1)
                        else
                           stepSize = despl%desY(linels(k)%cell(2))
                        end if
                     case(DIR_Z)
                        if (size(despl%desZ) == 1) then
                           stepSize = despl%desZ(1)
                        else
                           stepSize = despl%desZ(linels(k)%cell(3))
                        end if
                     end select
                     totalLength = totalLength + stepSize
                  end do
                  res%res = cable%totalResistance(1) / totalLength
               end block
            end if

            tagLabel = this%buildTagName(cable%materialId, cable%elementIds(1))

            genDesc = readGeneratorOnThinWire(linels, cable%elementIds)

            res%n_twc = size(linels)
            res%n_twc_max = size(linels)
            allocate(res%twc(size(linels)))
            res%LeftEnd = getOrAssignNodeIndex(polyline%coordIds(1))
            res%RightEnd = getOrAssignNodeIndex(polyline%coordIds(size(polyline%coordIds)))
            do i = 1, size(linels)
               res%twc(i)%srcfile = genDesc(i)%srcfile
               res%twc(i)%srctype = genDesc(i)%srctype
               res%twc(i)%m = genDesc(i)%multiplier
               res%twc(i)%i = linels(i)%cell(1)
               res%twc(i)%j = linels(i)%cell(2)
               res%twc(i)%k = linels(i)%cell(3)
               res%twc(i)%d = abs(linels(i)%orientation)
               res%twc(i)%nd = nGlobal + i
               res%twc(i)%tag = trim(adjustl(tagLabel))
            end do
            nGlobal = nGlobal + size(linels)
         end block

      end function

      function getOrAssignNodeIndex(coordId) result(nodeIdx)
         integer, intent(in) :: coordId
         integer :: nodeIdx, k
         do k = 1, nNodes
            if (nodeCoordIds(k) == coordId) then
               nodeIdx = nodeNodeIdx(k)
               return
            end if
         end do
         nGlobal = nGlobal + 1
         nNodes = nNodes + 1
         nodeCoordIds(nNodes) = coordId
         nodeNodeIdx(nNodes) = nGlobal
         nodeIdx = nGlobal
      end function

      function readGeneratorOnThinWire(linels, plineElemIds) result(res)
         type(linel_t), dimension(:), intent(in) :: linels
         integer, dimension(:), intent(in) :: plineElemIds
         type(json_value), pointer :: sources
         type(json_value_ptr_t), dimension(:), allocatable :: genSrcs
         logical :: found
         type(generator_description_t), dimension(:), allocatable :: res
         integer :: i

         allocate(res(size(linels)))
         do i = 1, size(linels)
            res(i)%srcfile = 'None'
            res(i)%srctype = 'None'
            res(i)%multiplier = 0.0_RKIND
         end do

         call this%core%get(this%root, J_SOURCES, sources, found)
         if (.not. found) then
            return
         end if

         genSrcs = this%jsonValueFilterByKeyValues(sources, J_TYPE, [J_SRC_TYPE_GEN])
         if (size(genSrcs) == 0) then
            return
         end if

         block
            integer, dimension(:), allocatable :: sourceElemIds
            integer :: position
            type(node_t) :: srcCoord
            type(polyline_t) :: polylineCoords
            do i = 1, size(genSrcs)
               sourceElemIds = this%getIntsAt(genSrcs(i)%p, J_ELEMENTIDS)
               srcCoord = this%mesh%getNode(sourceElemIds(1))
               polylineCoords = this%mesh%getPolyline(plineElemIds(1))
               if (.not. any(polylineCoords%coordIds == srcCoord%coordIds(1))) then
                  cycle ! generator is not in this polyline
               end if

               position = findSourcePositionInLinels(sourceElemIds, linels)

               if (.not. this%existsAt(genSrcs(i)%p, J_SRC_MAGNITUDE_FILE)) then
                  call log_msg(LOG_ERROR, 'SMBJSON', 'magnitudeFile of source missing')
               end if

               select case(this%getStrAt(genSrcs(i)%p, J_FIELD))
                case (J_FIELD_VOLTAGE)
                  res(position)%srctype = F_SOURCE_VOLTAGE
                case (J_FIELD_CURRENT)
                  res(position)%srctype = F_SOURCE_CURRENT
               case default
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Field block of source of type generator must be current or voltage')
               end select
               res(position)%srcfile = this%getStrAt(genSrcs(i)%p, J_SRC_MAGNITUDE_FILE)
               res(position)%multiplier = 1.0_RKIND*orientFieldFromGenerator(linels, position)

            end do
         end block

      end function

      function orientFieldFromGenerator(linels, position) result(res)
         type(linel_t), dimension(:), intent(in) :: linels
         integer, intent(in) :: position
         integer :: res
         if (position == 1) then
            res = sign(1,linels(position)%orientation)
         else if  (position == size(linels)) then
            res = -sign(1,linels(position)%orientation)
         else
            res = sign(1,linels(position)%orientation)
         end if
      end function

      function findSourcePositionInLinels(srcElemIds, linels) result(res)
         integer, dimension(:), intent(in) :: srcElemIds
         type(linel_t), dimension(:), intent(in) :: linels
         type(pixel_t) :: pixel
         integer :: res
         integer :: i

         pixel = this%mesh%nodeToPixel(this%mesh%getNode(srcElemIds(1)))
         do i = 1, size(linels)
            if (linels(i)%tag == pixel%tag) then
               res = i
               return
            end if
         end do

         call log_msg(LOG_ERROR, 'SMBJSON', "Source could not be found in linels.")

      end function

      function readThinWireTermination(terminal) result(res)
         type(thinwiretermination_t) :: res
         type(json_value), pointer :: terminal, tms, tm
         character(len=:), allocatable :: label
         logical :: found

         call this%core%get(terminal, J_MAT_TERM_TERMINATIONS, tms, found)

         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading wire terminal. terminations not found.")
         end if
         if (this%core%count(tms) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Only terminals with a single termination are allowed for a wire.")
         end if

         call this%core%get_child(tms, 1, tm)

         label = this%getStrAt(tm, J_TYPE, found)
         res%terminationType = strToTerminationType(label)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading wire terminal. termination must specify a type.")
         end if

         select case(label)
          case(J_MAT_TERM_TYPE_OPEN)
            res%r = 0.0_RKIND
            res%l = 0.0_RKIND
            res%c = 0.0_RKIND
          case(J_MAT_TERM_TYPE_SHORT)
            res%r = 0.0_RKIND
            res%l = 0.0_RKIND
            res%c = 0.0_RKIND
          case(J_MAT_TERM_TYPE_SERIES)
            res%r = this%getRealAt(tm, J_MAT_TERM_RESISTANCE, default=0.0_RKIND)
            res%l = this%getRealAt(tm, J_MAT_TERM_INDUCTANCE, default=0.0_RKIND)
            res%c = this%getRealAt(tm, J_MAT_TERM_CAPACITANCE, default=1e22_RKIND)
          case default
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading wire terminal. Holland wires only support open, short, and series terminations")
         end select

      end function

      function strToTerminationType(label) result(res)
         character(len=:), allocatable, intent(in) :: label
         integer :: res
         select case (label)
          case (J_MAT_TERM_TYPE_OPEN)
            res = MATERIAL_CONS
          case (J_MAT_TERM_TYPE_SERIES)
            res = SERIES_CONS
          case (J_MAT_TERM_TYPE_SHORT)
            res = MATERIAL_CONS
         end select
      end function

      logical function isThinWire(mA)
         type(materialAssociation_t) :: mA
         type(json_value_ptr_t) :: mat
         type(polyline_t) :: pl
         logical :: found
         isThinWire = .false.

         if (size(mA%elementIds) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Thin wires must be defined by a single element id.")
         end if

         pl = this%mesh%getPolyline(mA%elementIds(1))
         if (.not. this%mesh%arePolylineSegmentsStructured(pl)) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Thin wires must be defined by a structured polyline.")
         end if

         isThinWire = .true.
      end function

#ifndef CompileWithMTLN
      function readWireProbe(p) result(res)
         type(MasSonda_t) :: res
         type(json_value), pointer :: p
         character(len=:), allocatable :: outputName, fieldLabel
         type(node_t) :: node
         type(coordinate_t) :: probe_coord
         integer, dimension(:), allocatable :: elemIds
         logical :: nameFound, elementIdsFound

         outputName = this%getStrAt(p, J_NAME, found=nameFound)
         if (.not. nameFound) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Wire probes must define a name.")
         end if
         res%outputrequest = trim(adjustl(outputName))

         call setDomainOfWireProbe(res, this%getDomain(p, J_PR_DOMAIN))

         elemIds = this%getIntsAt(p, J_ELEMENTIDS, found=elementIdsFound)
         if (.not. elementIdsFound) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Element ids entry not found for wire probe.")
         end if
         if (size(elemIds) /= 1) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Wire probe must contain a single element id.")
         end if

         node = this%mesh%getNode(elemIds(1))
         probe_coord = this%mesh%getCoordinate(node%coordIds(1))
         fieldLabel = this%getStrAt(p, J_FIELD, default=J_FIELD_CURRENT)

         allocate(res%cordinates(1))
         res%cordinates(1)%tag = outputName
         res%cordinates(1)%Xi = getSegmentNdWhichMatchesCoord(node%coordIds(1), probe_coord)
         res%cordinates(1)%Yi = 0
         res%cordinates(1)%Zi = 0
         select case (fieldLabel)
          case (J_FIELD_CURRENT)
            res%cordinates(1)%Or = NP_COR_WIRECURRENT
          case (J_FIELD_VOLTAGE)
            res%cordinates(1)%Or = NP_COR_DDP
          case default
            call log_msg(LOG_ERROR, 'SMBJSON', "Invalid field label for wire probe.")
         end select

         res%len_cor = 1
      end function

      subroutine setDomainOfWireProbe(res, domain)
         type(MasSonda_t), intent(inout) :: res
         type(domain_t), intent(in) :: domain

         res%tstart = domain%tstart
         res%tstep  = domain%tstep
         res%tstop  = domain%tstop
         res%fstart = domain%fstart
         res%fstep  = domain%fstep
         res%fstop  = domain%fstop
         if (allocated(domain%filename)) then
            res%filename = domain%filename
         else
            res%filename = " "
         end if
         res%type1  = domain%type1
         res%type2 = domain%type2

         if (domain%isLogarithmicFrequencySpacing) then
            call appendLogSufix(res%outputrequest)
         end if
      end subroutine

      function getSegmentNdWhichMatchesCoord(coordId, probe_coord) result(nd_index)
         integer :: nd_index
         integer, intent(in) :: coordId
         type(coordinate_t), intent(in) :: probe_coord
         type(linel_t), dimension(:), allocatable :: linels
         type(polyline_t) :: polyline
         type(coordinate_t), dimension(:), allocatable :: linelCoords
         real, dimension(:), allocatable :: distance_to_linel_cell
         integer :: k, j, i, m(1), orientation, n_linels, local_idx

         nd_index = 0
         do k = 1, size(mAs)
            polyline = this%mesh%getPolyline(mAs(k)%elementIds(1))
            do j = 1, size(polyline%coordIds)
               if (polyline%coordIds(j) == coordId) then
                  linels = this%mesh%polylineToLinels(polyline)
                  n_linels = size(linels)
                  allocate(linelCoords(n_linels+1))
                  do i = 1, n_linels
                     linelCoords(i)%position = linels(i)%cell
                     if (linels(i)%orientation < 0) then
                        orientation = abs(linels(i)%orientation)
                        linelCoords(i)%position(orientation) = linelCoords(i)%position(orientation) + 1
                     end if
                  end do
                  orientation = linels(n_linels)%orientation
                  linelCoords(n_linels+1)%position = linelCoords(n_linels)%position
                  linelCoords(n_linels+1)%position(abs(orientation)) = &
                     linelCoords(n_linels+1)%position(abs(orientation)) + merge(1, -1, orientation > 0)
                  allocate(distance_to_linel_cell(n_linels+1))
                  do i = 1, n_linels+1
                     distance_to_linel_cell(i) = norm2(linelCoords(i)%position - probe_coord%position)
                  end do
                  m = minloc(distance_to_linel_cell)
                  local_idx = min(m(1), n_linels)
                  nd_index = res%tw(k)%twc(local_idx)%nd
                  return
               end if
            end do
         end do
      end function
#endif
   end subroutine

   function getDomain(this, place, path) result(res)
      class(parser_t) :: this
      type(domain_t) :: res
      type(json_value), pointer :: place
      character(len=*), intent(in) :: path

      integer :: numberOfFrequencies
      type(json_value), pointer :: domain
      character(len=:), allocatable :: fn, domainType, freqSpacing
      logical :: found, transferFunctionFound
      real :: val

      call this%core%get(place, path, domain, found)
      if (.not. found) then
         res%filename = " "
         return
      end if

      fn = this%getStrAt(domain, J_PR_DOMAIN_MAGNITUDE_FILE, transferFunctionFound, default=" ")
      if (transferFunctionFound) then
         res%filename = trim(adjustl(fn))
      end if

      res%type1 = NP_T1_PLAIN

      domainType = this%getStrAt(domain, J_TYPE, default=J_PR_DOMAIN_TYPE_TIME)
      res%type2 = getNPDomainType(domainType, transferFunctionFound)

      res%tstart = this%getRealAt(domain, J_PR_DOMAIN_TIME_START, default=0.0_RKIND)
      res%tstep = this%getRealAt(domain, J_PR_DOMAIN_TIME_STEP, default=0.0_RKIND)
      ! A missing finalTime means the end of the simulation; preprocess_domain clamps it.
      ! A zero tstop would make the solver ignore samplingPeriod and save every step.
      if (res%tstep > 0.0_RKIND) then
         res%tstop = this%getRealAt(domain, J_PR_DOMAIN_TIME_STOP, default=huge(1.0_RKIND))
      else
         res%tstop = this%getRealAt(domain, J_PR_DOMAIN_TIME_STOP, default=0.0_RKIND)
      end if
      if (res%tstart < 0 .or. res%tstop <0 .or. res%tstep < 0) then
         block
            character(len=BUFSIZE) :: errorMsg
            character(len=:), allocatable :: p_name
            logical :: nameFound
            p_name = this%getStrAt(place, J_NAME, found=nameFound)
            write(errorMsg, *) "Probe named ", p_name, " has negative times in its domain definition"
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end block
      end if
      res%fstart = this%getRealAt(domain, J_PR_DOMAIN_FREQ_START, default=0.0_RKIND)
      res%fstop = this%getRealAt(domain, J_PR_DOMAIN_FREQ_STOP, default=0.0_RKIND)

      numberOfFrequencies = this%getIntAt(domain, J_PR_DOMAIN_FREQ_NUMBER, default=0)
      if (numberOfFrequencies <= 1) then
         res%fstep = 0.0_RKIND
      else
         res%fstep = (res%fstop - res%fstart) / (numberOfFrequencies - 1)
      end if

      freqSpacing = &
         this%getStrAt(domain, J_PR_DOMAIN_FREQ_SPACING, default=J_PR_DOMAIN_FREQ_SPACING_LINEAR)
      select case (freqSpacing)
       case (J_PR_DOMAIN_FREQ_SPACING_LINEAR)
         res%isLogarithmicFrequencySpacing = .false.
       case (J_PR_DOMAIN_FREQ_SPACING_LOGARITHMIC)
         res%isLogarithmicFrequencySpacing = .true.
      end select

   contains
      function getNPDomainType(typeLabel, hasTransferFunction) result(res)
         integer(kind=4) :: res
         character(len=:), intent(in), allocatable :: typeLabel
         logical, intent(in) :: hasTransferFunction
         logical :: isTime, isFrequency
         character(BUFSIZE) :: errorMsg

         select case(typeLabel)
          case (J_PR_DOMAIN_TYPE_TIME)
            isTime = .true.
            isFrequency = .false.
          case (J_PR_DOMAIN_TYPE_FREQ)
            isTime = .false.
            isFrequency = .true.
          case (J_PR_DOMAIN_TYPE_TIMEFREQ)
            isTime = .true.
            isFrequency = .true.
         end select

         if (isTime .and. .not. isFrequency .and. .not. hasTransferFunction) then
            res = NP_T2_TIME
            return
         else if (.not. isTime .and.       isFrequency .and. .not. hasTransferFunction) then
            res = NP_T2_FREQ
            return
         else if (.not. isTime .and. .not. isFrequency .and.       hasTransferFunction) then
            res = NP_T2_TRANSFER
            return
         else if (isTime .and.       isFrequency .and. .not. hasTransferFunction) then
            res = NP_T2_TIMEFREQ
            return
         else if (isTime .and. .not. isFrequency .and.       hasTransferFunction) then
            res = NP_T2_TIMETRANSF
            return
         else if (.not. isTime .and.       isFrequency .and.       hasTransferFunction) then
            res = NP_T2_FREQTRANSF
            return
         else if (isTime .and.       isFrequency .and.       hasTransferFunction) then
            res = NP_T2_TIMEFRECTRANSF
            return
         end if

         write(errorMsg, '(A)') "Invalid domain type: ", trim(typeLabel)
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)

      end function
   end function

   function parseMaterialAssociation(this, matAss) result(res)
      class(parser_t) :: this
      type(json_value), pointer, intent(in) :: matAss
      type(json_value_ptr_t) :: mat
      type(materialAssociation_t) :: res
      character(len=*), parameter :: ERRORMSGINIT = "ERROR reading material association: "
      logical :: found
      logical :: isMultiwire, isWireOrMultiwire
      character(len=BUFSIZE) :: errorMsg

      ! Fills material association.
      res%materialId = this%getIntAt(matAss, J_MATERIAL_ID, found)
      if (.not. found) call showLabelNotFoundError(J_MATERIAL_ID)

      res%elementIds = this%getIntsAt(matAss, J_ELEMENTIDS, found)
      if (.not. found) call showLabelNotFoundError(J_ELEMENTIDS)

      res%name = this%getStrAt(matAss, J_NAME, found)
      if (.not. found) then
         res%name = ""
      end if

      res%initialTerminalId  = this%getIntAt(matAss, J_MAT_ASS_CAB_INI_TERM_ID, default=-1)
      res%endTerminalId      = this%getIntAt(matAss, J_MAT_ASS_CAB_END_TERM_ID, default=-1)
      res%initialConnectorId = this%getIntAt(matAss, J_MAT_ASS_CAB_INI_CONN_ID, default=-1)
      res%endConnectorId     = this%getIntAt(matAss, J_MAT_ASS_CAB_END_CONN_ID, default=-1)
      res%containedWithinElementId = &
                  this%getIntAt(matAss, J_MAT_ASS_CAB_CONTAINED_WITHIN_ID, default=-1)

      res%hasTotalResistance = this%existsAt(matAss, J_MAT_ASS_TOTAL_RESISTANCE)
      if (res%hasTotalResistance) then
         if (this%dimensionAt(matAss, J_MAT_ASS_TOTAL_RESISTANCE) == 0) then
            allocate(res%totalResistance(1))
            res%totalResistance(1) = this%getRealAt(matAss, J_MAT_ASS_TOTAL_RESISTANCE)
         else
            res%totalResistance = this%getRealsAt(matAss, J_MAT_ASS_TOTAL_RESISTANCE)
         end if
      end if

      ! Checks validity of associations.
      if (this%matTable%checkId(res%materialId) /= 0) then
         write(errorMsg, *) ERRORMSGINIT, "material with id ", res%materialId, " not found."
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
      end if

      if (size(res%elementIds) == 0) then
         write(errorMsg, *) ERRORMSGINIT, J_ELEMENTIDS, "must not be empty."
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
      end if
      block
         integer :: i
         do i = 1, size(res%elementIds)
            if (this%mesh%checkElementId(res%elementIds(i)) /= 0) then
               write(errorMsg, *) ERRORMSGINIT, "element with id ", res%elementIds(i), " not found."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
         end do
      end block

      mat = this%matTable%getId(res%materialId)
      isMultiwire = &
         this%getStrAt(mat%p, J_TYPE) == J_MAT_TYPE_SHIELDED_MULTIWIRE .or. &
         this%getStrAt(mat%p, J_TYPE) == J_MAT_TYPE_UNSHIELDED_MULTIWIRE
      isWireOrMultiwire = &
         this%getStrAt(mat%p, J_TYPE) == J_MAT_TYPE_WIRE .or. isMultiwire

      if (isWireOrMultiwire) then
         if (res%initialTerminalId == -1 .or. res%endTerminalId == -1) then
            write(errorMsg, *), ERRORMSGINIT, "wire associations must include terminals."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
         if (.not. isMaterialIdOfType(res%initialTerminalId, J_MAT_TYPE_TERMINAL)) then
            write(errorMsg, *) ERRORMSGINIT, "material with id ", res%materialId, " must be a terminal."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
         if (.not. isMaterialIdOfType(res%endTerminalId, J_MAT_TYPE_TERMINAL)) then
            write(errorMsg, *) ERRORMSGINIT, "material with id ", res%materialId, " must be a terminal."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
         if (res%initialConnectorId /= -1) then
            if (.not. isMaterialIdOfType(res%initialConnectorId, J_MAT_TYPE_CONNECTOR)) then
               write(errorMsg, *) ERRORMSGINIT, "material with id ", res%materialId, " must be a connector."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
         end if
         if (res%endConnectorId /= -1) then
            if (.not. isMaterialIdOfType(res%endConnectorId, J_MAT_TYPE_CONNECTOR)) then
               write(errorMsg, *) ERRORMSGINIT, "material with id ", res%materialId, " must be a connector."
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if
         end if
      end if
      if (isMultiwire) then
         ! Not defininign a containedWithinElementId is an error if the simulation is a 3D-FDTD one.
         ! For pure MTLN mode it is not an error.
         ! if (res%containedWithinElementId == -1) then
         !    write(error_unit, *) errorMsgInit, "multiwire associations must include: ", J_MAT_ASS_CAB_CONTAINED_WITHIN_ID
         ! end if
         ! if (.not. (this%getLogicalAt(this%root, J_GENERAL//'.'//J_GEN_MTLN_PROBLEM, default = .false.)) .and. &
         !    (this%mesh%checkElementId(res%containedWithinElementId) /= 0)) then
         !    write(error_unit, *) errorMsgInit, "element with id ", res%containedWithinElementId, " not found."
         ! end if
      end if

   contains
      logical function isMaterialIdOfType(matId, matType)
         integer, intent(in) :: matId
         character(len=*), intent(in) :: matType
         type(json_value_ptr_t) :: mat
         logical :: materialFound
         if (this%matTable%checkId(matId) /= 0) then
            write(errorMsg, *) "Material with id ", matId, " not found."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
         mat = this%matTable%getId(matId)
         isMaterialIdOfType = this%getStrAt(mat%p, J_TYPE) == matType
      end function

      subroutine showLabelNotFoundError(label)
         character(len=*), intent(in) :: label

      end subroutine
   end function

   function getMaterialAssociations(this, materialTypes, elementLabels) result(res)
      class(parser_t) :: this
      character(len=*), intent(in) :: materialTypes(:)
      type(materialAssociation_t), dimension(:), allocatable :: res
      type(json_value), pointer :: allMatAss
      character(len=*), intent(in), optional :: elementLabels(:)

      type(json_value), pointer :: mAPtr
      integer :: i, j, k, e
      integer :: nMaterials
      logical :: found
      call this%core%get(this%root, J_MATERIAL_ASSOCIATIONS, allMatAss, found)
      if (.not. found) then
         allocate(res(0))
         return
      end if

      nMaterials = 0
      do i = 1, this%core%count(allMatAss)
         call this%core%get_child(allMatAss, i, mAPtr)
         do j = 1, size(materialTypes)
            if (isAssociatedWithMaterial(mAPtr, trim(materialTypes(j)))) then
               if (present(elementLabels)) then
                  if (isAssociatedWithElementLabel(mAPtr, elementLabels)) nMaterials = nMaterials + 1
               else
                  nMaterials = nMaterials + 1
               end if
            end if
         end do
      end do

      allocate(res(nMaterials))
      j = 1
      do i = 1, this%core%count(allMatAss)
         call this%core%get_child(allMatAss, i, mAPtr)
         do k = 1, size(materialTypes)
            if (isAssociatedWithMaterial(mAPtr, trim(materialTypes(k)))) then
               if (present(elementLabels)) then
                  if (isAssociatedWithElementLabel(mAPtr, elementLabels)) then
                     res(j) = this%parseMaterialAssociation(mAPtr)
                     res(j)%matAssType = trim(materialTypes(k))
                     j = j+1
                  end if
               else
                  res(j) = this%parseMaterialAssociation(mAPtr)
                  res(j)%matAssType = trim(materialTypes(k))
                  j = j+1
               end if
            end if
         end do
      end do

   contains
      logical function isAssociatedWithMaterial(mAPtr, materialType)
         type(json_value), pointer, intent(in) :: mAPtr
         character(len=*), intent(in) :: materialType

         type(materialAssociation_t) :: matAss
         type(json_value_ptr_t) :: mat

         matAss = this%parseMaterialAssociation(mAPtr)
         mat = this%matTable%getId(matAss%materialId)
         isAssociatedWithMaterial = this%getStrAt(mat%p, J_TYPE) == materialType
      end function

      logical function isAssociatedWithElementLabel(mAPtr, elementLabels)
         type(json_value), pointer, intent(in) :: mAPtr
         character(len=*), intent(in) :: elementLabels(:)
         character(len=:), allocatable :: trimmedLabel
         character(len=20) :: elementLabel
         type(materialAssociation_t) :: matAss
         type(json_value_ptr_t) :: elm
         integer, dimension(:), allocatable :: elementIds
         integer :: i, j

         logical :: negative
         matAss = this%parseMaterialAssociation(mAPtr)
         elementIds = matAss%elementIds
         isAssociatedWithElementLabel = .false.

         do i = 1, size(elementIds)
            elm = this%elementTable%getId(elementIds(i))
            do j = 1, size(elementLabels)
               if (elementLabels(j)(1:1) == "-") then
                  elementLabel = elementLabels(j)(2:)
                  negative = .true.
               else
                  elementLabel = elementLabels(j)(:)
                  negative = .false.
               end if
               trimmedLabel = trim(elementLabel)
               if (negative) then
                  isAssociatedWithElementLabel = isAssociatedWithElementLabel .and. (.not.(this%getStrAt(elm%p, J_TYPE, default="") == trimmedLabel) .and. &
                                                                              .not.(this%getStrAt(elm%p, J_SUBTYPE, default="") == trimmedLabel))
               else
                  isAssociatedWithElementLabel = isAssociatedWithElementLabel .or. (this%getStrAt(elm%p, J_TYPE, default="") == trimmedLabel .or. &
                                                                                    this%getStrAt(elm%p, J_SUBTYPE, default="") == trimmedLabel )
               end if
            end do
         end do
      end function
   end function

   function buildTagName(this, matId, elementId) result(res)
      class(parser_t) :: this
      integer, intent(in) :: matId, elementId
      character(len=BUFSIZE) :: res
      character(len=:), allocatable :: matName, layerName
      logical :: found
      character(len=BUFSIZE) :: errorMsg

      block
         type(json_value_ptr_t) :: mat
         mat = this%matTable%getId(matId)
         matName = this%getStrAt(mat%p, J_NAME, found)
         if (.not. found) then
            deallocate(matName)
            allocate(character(len(TAG_MATERIAL) + 12) :: matName)
            write(matName, '(a,i0)') TAG_MATERIAL, matId
         end if
         matName = adaptName(matName)
      end block

      block
         type(json_value_ptr_t) :: elem
         elem = this%elementTable%getId(elementId)
         layerName = this%getStrAt(elem%p, J_NAME, found)
         if (.not. found) then
            deallocate(layerName)
            allocate(character(len(TAG_LAYER) + 12) :: layerName)
            write(layerName, '(a,i0)') TAG_LAYER, elementId
         end if
         layerName = adaptName(layerName)
      end block

      call checkIsValidName(matName)
      call checkIsValidName(layerName)
      res = trim(matName // '@' // layerName)
   contains
      subroutine checkIsValidName(str)
         character(len=:), allocatable, intent(in) :: str
         character(len=*), parameter :: NOTALLOWEDCHARS = '@'
         integer :: i
         do i = 1, len((NOTALLOWEDCHARS))
            if (index(str, NOTALLOWEDCHARS(i:i)) /= 0) then
               write(errorMsg, *) "ERROR in name: ", str, &
                  " contains invalid character ", NOTALLOWEDCHARS(i:i)
               call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            end if 
         end do
      end subroutine

      function adaptName(str) result(res)
         character(len=:), allocatable, intent(in) :: str
         character(len=:), allocatable :: res
         integer :: i
         res = trim(adjustl(str))
         do i = 1, len(res)
            if (res(i:i) == ' ') then
               res(i:i) = '_'
            end if
         end do
      end function
   end function


#ifdef CompileWithMTLN
   function readMTLN(this) result (mtln_res)
      class(parser_t) :: this
      type(mtln_t) :: mtln_res
      type(fhash_tbl_t) :: elemIdToPosition, elemIdToCable, connIdToConnector
      type(materialAssociation_t), dimension(:), allocatable :: cables
      class(cable_t), pointer :: ptr, read_cable
      integer :: i
      cables = this%getMaterialAssociations([ &
                J_MAT_TYPE_SHIELDED_MULTIWIRE//'  ',&
                J_MAT_TYPE_UNSHIELDED_MULTIWIRE    ,&
                J_MAT_TYPE_WIRE//'               ' ])
      ! spaces are needed to make strings have same length.
      ! Why? Because of FORTRAN! It only accepts fixed length strings for arrays.

      mtln_res%connectors => readConnectors()
      call addConnIdToConnectorMap(connIdToConnector, mtln_res%connectors)
      if (size(cables) == 0) then
         mtln_res%time_step = 0
         mtln_res%number_of_steps = 0
         allocate(mtln_res%cables(0))
         allocate(mtln_res%probes(0))
         allocate(mtln_res%networks(0))
         return
      end if

      block
         type(materialAssociation_t), dimension(:), allocatable :: unshielded, shielded
         unshielded = this%getMaterialAssociations([J_MAT_TYPE_UNSHIELDED_MULTIWIRE, J_MAT_TYPE_WIRE//'             '])
         mtln_res%n_unsh = size(unshielded)
         shielded = this%getMaterialAssociations([J_MAT_TYPE_SHIELDED_MULTIWIRE])
         mtln_res%n_sh = size(shielded)
      end block


      mtln_res%time_step = this%getRealAt(this%root, J_GENERAL//'.'//J_GEN_TIME_STEP, default=0.0_RKIND)
      mtln_res%number_of_steps = this%getRealAt(this%root, J_GENERAL//'.'//J_GEN_NUMBER_OF_STEPS)

      allocate (mtln_res%cables(size(cables)))
      do i = 1, size(cables)
         read_cable => readMTLNCable(cables(i))
         call stopOnRepeteadName(read_cable, mtln_res%cables, i - 1)
         mtln_res%cables(i)%ptr => read_cable
         call addElemIdToCableMap(elemIdToCable, cables(i)%elementIds, i)
         call addElemIdToPositionMap(elemIdToPosition, cables(i)%elementIds)
      end do
      do i = 1, size(cables)
         ptr => mtln_res%cables(i)%ptr
         select type(ptr)
         type is(shielded_multiwire_t)
            ptr%parent_cable => assignParentCable(cables(i), mtln_res%cables)
            ptr%conductor_in_parent = assignConductorInParent(cables(i))
         end select
      end do

      mtln_res%wireGenerators = readWireGenerators()
      call readMultiwireProbes(mtln_res%probes)
      mtln_res%networks = buildNetworks()

   contains

      function assignParentCable(cable, cables) result(res)
         type(materialAssociation_t) :: cable
         type(cable_abstract_t), dimension(:), allocatable :: cables
         type(json_value_ptr_t) :: mat
         integer :: parentId, elementIndex
         class(cable_t), pointer :: res

         mat = this%matTable%getId(cable%materialId)

         select case (this%getStrAt(mat%p, J_TYPE))
         case (J_MAT_TYPE_SHIELDED_MULTIWIRE)
            parentId = cable%containedWithinElementId
            if (parentId == -1) then
               res => null()
            else
               res => getPointerToParentCable(cables, parentId)
            end if
         case (J_MAT_TYPE_UNSHIELDED_MULTIWIRE)
            res => null()
         case (J_MAT_TYPE_WIRE)
            res => null()
         case default
            call log_msg(LOG_ERROR, 'SMBJSON', 'Material type not recognized')
         end select
      end function

      function assignConductorInParent(cable) result(res)
         type(materialAssociation_t) :: cable
         type(json_value_ptr_t) :: mat
         integer :: parentId
         integer :: res

         mat = this%matTable%getId(cable%materialId)

         select case (this%getStrAt(mat%p, J_TYPE))
         case (J_MAT_TYPE_SHIELDED_MULTIWIRE)
            parentId = cable%containedWithinElementId
            if (parentId == -1) then
               res = 0
            else
               res = getParentPositionInMultiwire(parentId)
            end if
         case (J_MAT_TYPE_UNSHIELDED_MULTIWIRE)
            res = 0
         case (J_MAT_TYPE_WIRE)
            res = 0
         case default
            call log_msg(LOG_ERROR, 'SMBJSON', 'Material type not recognized')
         end select
      end function

      subroutine stopOnRepeteadName(cable, cables, n)
         class(cable_t) :: cable
         type(cable_abstract_t), dimension(:), allocatable :: cables
         integer :: n, i
         logical :: unique
         character(len=BUFSIZE) :: errorMsg
         unique = .true.
         do i = 1, n
            if (cable%name == cables(i)%ptr%name) then
               unique = .false.
            end if
         end do
         if (.not. unique) then
            write (errorMsg, *) "Cable name ", cable%name, " has already been used"
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
      end subroutine

      function readConnectors() result(res)
         type(connector_t), dimension(:), pointer :: res
         type(json_value), pointer :: mat, z, zs
         logical :: materialsFound
         type(json_value_ptr_t), dimension(:), allocatable :: connectors
         integer :: i, j, id, n

         call this%core%get(this%root, J_MATERIALS, mat, materialsFound)
         if (.not. materialsFound) then
             allocate(res(0))
             return
         end if

         connectors = this%jsonValueFilterByKeyValue(mat, J_TYPE, J_MAT_TYPE_CONNECTOR)
         allocate(res(size(connectors)))
         if (size(connectors) /= 0) then
            do i = 1, size(connectors)
               res(i)%id = this%getIntAt(connectors(i)%p, J_ID)
               if (this%existsAt(connectors(i)%p, J_MAT_CONN_RESISTANCES)) then
                  res(i)%resistances = this%getRealsAt(connectors(i)%p, J_MAT_CONN_RESISTANCES)
               else
                  allocate(res(i)%resistances(0))
               end if

               if (this%existsAt(connectors(i)%p, J_MAT_CONN_TRANSFER_IMPEDANCES)) then
                  call this%core%get(connectors(i)%p, J_MAT_CONN_TRANSFER_IMPEDANCES,  zs)
                  n = this%core%count(zs)
                  allocate(res(i)%transfer_impedances_per_meter(n))
                  do j = 1, n
                     call this%core%get_child(zs, j, z)
                     res(i)%transfer_impedances_per_meter(j) = readTransferImpedance(z)
                  end do
               else
                  allocate(res(i)%transfer_impedances_per_meter(0))
                  ! res(i)%transfer_impedance_per_meter = noTransferImpedance()
               end if

            end do
         end if

      end function

      function findMaxElemId(cables) result(res)
         type(json_value_ptr_t), dimension(:), intent(in) :: cables
         integer :: i, m
         integer, dimension(:), allocatable :: elemIds
         integer :: res
         res = 0

         if (size(cables) /= 0) then
            do i = 1, size(cables)
               elemIds = getCableElemIds(cables(i)%p)
               if (size(elemIds) == 0) return
               m = maxval(elemIds,dim = 1)
               if (m > res) then
                  res = m
               end if
            end do
         end if

      end function

      function buildNetworks() result(res)
         type(terminal_network_t), dimension(:), allocatable :: res
         type(aux_node_t), dimension(:), allocatable :: aux_nodes
         integer :: i,j
         integer, dimension(:), allocatable :: elemIds
         type(json_value), pointer :: terminations_ini, terminations_end
         type(coordinate_t), dimension(:), allocatable :: networks_coordinates
         type(materialAssociation_t), dimension(:), allocatable :: cables
         type(json_value_ptr_t) :: cableMat
         character(len=:), allocatable :: cableType
         logical :: isShieldedCable

         allocate(aux_nodes(0))
         allocate(networks_coordinates(0))
         cables  = [this%getMaterialAssociations([J_MAT_TYPE_UNSHIELDED_MULTIWIRE]), &
                    this%getMaterialAssociations([J_MAT_TYPE_SHIELDED_MULTIWIRE]) ,&
                    this%getMaterialAssociations([J_MAT_TYPE_WIRE]) ]
         do i = 1, size(cables)
            elemIds = cables(i)%elementIds
            cableMat = this%matTable%getId(cables(i)%materialId)
            cableType = this%getStrAt(cableMat%p, J_TYPE)
            isShieldedCable = (cableType == J_MAT_TYPE_SHIELDED_MULTIWIRE)
            terminations_ini => getTerminationsOnSide(cables(i)%initialTerminalId)
            terminations_end => getTerminationsOnSide(cables(i)%endTerminalId)
            do j = 1, size(elemIds)
               aux_nodes = [aux_nodes, buildNode(terminations_ini, TERMINAL_NODE_SIDE_INI, j, elemIds(j), isShieldedCable)]
               aux_nodes = [aux_nodes, buildNode(terminations_end, TERMINAL_NODE_SIDE_END, j, elemIds(j), isShieldedCable)]
               call updateListOfNetworksCoordinates(networks_coordinates, elemIds(j))
            end do

         end do
         allocate(res(size(networks_coordinates)))


         do i = 1, size(networks_coordinates)
            res(i) = buildNetwork(networks_coordinates(i), aux_nodes, i)
         end do

      end function

      function buildListOfCoordinates(elemIds) result(res)
         integer, dimension(:), intent(in) :: elemIds
         integer :: i
         type(coordinate_t), dimension(:), allocatable :: res
         allocate(res(0))
         do i = 1, size(elemIds)
            call updateListOfNetworksCoordinates(res, elemIds(i))
         end do
      end function

      function buildNetwork(network_coordinate, aux_nodes, network_index) result(res)
         type(coordinate_t) :: network_coordinate
         type(aux_node_t), dimension(:), intent(in) :: aux_nodes
         integer, intent(in) :: network_index
         type(network_circuit_t), dimension(:), allocatable :: network_circuits

         type(aux_node_t), dimension(:), allocatable :: network_nodes
         integer, dimension(:), allocatable :: node_ids
         integer :: i, j
         type(terminal_network_t) :: res
         type(node_t) :: node

         network_nodes = filterNetworkNodesByCoordinate(aux_nodes, network_coordinate)
         node_ids = buildListOfNodeIds(network_nodes)

         network_circuits = buildNetworkCircuits(network_nodes, node_ids, network_index)

         do i = 1, size(node_ids)
            call res%add_connection(buildConnection(node_ids(i), network_nodes, network_circuits))
         end do


      end function

      function buildNetworkCircuits(nodes, node_ids, network_index) result(res)
         type(aux_node_t), dimension(:), intent(in) :: nodes
         integer, dimension(:), intent(in) :: node_ids
         integer, intent(in) :: network_index
         type(aux_node_t), dimension(:), allocatable :: subckt_filtered_nodes, id_filtered_nodes
         type(network_circuit_t), dimension(:), allocatable :: res
         character(20) :: elementIndex
         character(BUFSIZE) :: circuit_name
         integer :: i, j, n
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
               if (res(n)%number_of_nodes == 0) call log_msg(LOG_ERROR, 'SMBJSON', 'Problem in network model. No ports detected')
               n = n + 1
            end if
         end do
      end function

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

      function buildListOfNodeIds(network_nodes) result(res)
         type(aux_node_t), dimension(:), intent(in) :: network_nodes
         integer, dimension(:), allocatable :: res
         integer :: i
         allocate(res(0))
         do i = 1, size(network_nodes)
            if (findloc(res, network_nodes(i)%cId, 1) == 0) res = [res, network_nodes(i)%cId]
         end do
      end function

      function filterNetworkNodesByCoordinate(aux_nodes, network_coordinate) result(res)
         type(aux_node_t), dimension(:), intent(in) :: aux_nodes
         type(coordinate_t), intent(in) :: network_coordinate
         type(aux_node_t), dimension(:), allocatable :: res
         integer :: i, n
         n = 0
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%relPos == network_coordinate) then
               n = n + 1
            end if
         end do
         allocate(res(n))
         n = 1
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%relPos == network_coordinate) then
               res(n) = aux_nodes(i)
               n = n + 1
            end if
         end do
      end function

      function filterNetworkNodesById(aux_nodes, cId) result(res)
         type(aux_node_t), dimension(:), intent(in) :: aux_nodes
         integer, intent(in) :: cId
         type(aux_node_t), dimension(:), allocatable :: res
         integer :: i, n
         n = 0
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%cId == cId) then
               n = n + 1
            end if
         end do
         allocate(res(n))
         n = 1
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%cId == cId) then
               res = aux_nodes(i)
               n = n + 1
            end if
         end do
      end function

      function filterNetworkNodesByNetworkCircuit(aux_nodes) result(res)
         type(aux_node_t), dimension(:), intent(in) :: aux_nodes
         type(aux_node_t), dimension(:), allocatable :: res
         integer :: i, n
         n = 0
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%node%termination%termination_type == TERMINATION_NETWORK) then
               n = n + 1
            end if
         end do
         allocate(res(n))
         n = 1
         do i = 1, size(aux_nodes)
            if (aux_nodes(i)%node%termination%termination_type == TERMINATION_NETWORK) then
               res = aux_nodes(i)
               n = n + 1
            end if
         end do
      end function



      function buildConnection(node_id, network_nodes, network_circuits) result (res)
         integer, intent(in) :: node_id
         type(aux_node_t), dimension(:), intent(in) :: network_nodes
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

      subroutine updateListOfConnectionIds(ids, id)
         integer, dimension(:), intent(inout) :: ids
         integer, intent(in) :: id
         if (findloc(ids, id, 1) == 0) ids = [ids, id]
      end subroutine

      subroutine updateListOfNetworksCoordinates(coordinates, conductor_index)
         type(coordinate_t), dimension(:), allocatable,  intent(inout) :: coordinates
         integer, intent(in) :: conductor_index
         type(polyline_t) ::polyline
         integer :: i
         logical :: found_ini, found_end
         type(coordinate_t) :: coord_ini, coord_end
         integer :: ub

         found_ini = .false.
         found_end = .false.
         polyline = this%mesh%getPolyline(conductor_index)
         coord_ini = this%mesh%getCoordinate(polyline%coordIds(1))

         ub = ubound(polyline%coordIds,1)
         coord_end = this%mesh%getCoordinate(polyline%coordIds(ub))

         if (size(coordinates) /= 0) then
            do i = 1, size(coordinates)
               if (coordinates(i) == coord_ini) then
                  found_ini = .true.
               end if
               if (coordinates(i) == coord_end) then
                  found_end = .true.
               end if
            end do
         end if

         if (.not. found_ini) then
            coordinates = [coordinates, coord_ini]
         end if

         if (.not. found_end) then
            coordinates = [coordinates, coord_end]
         end if


      end subroutine

      function getTerminationsOnSide(terminationId) result(res)
         integer, intent(in) :: terminationId
         type(json_value_ptr_t) :: terminal
         type(json_value), pointer :: res

         if (terminationId == -1) then
            call log_msg(LOG_ERROR, 'SMBJSON', 'missing terminal on cable side')
            res => null()
            return
         end if
         terminal = this%matTable%getId(terminationId)
         if (.not. this%existsAt(terminal%p, J_MAT_TERM_TERMINATIONS)) then
            call log_msg(LOG_ERROR, 'SMBJSON', 'missing terminations on terminal')
            res => null()
            return
         end if
         call this%core%get(terminal%p, J_MAT_TERM_TERMINATIONS, res)

      end function



      function buildNode(termination_list, label, elementIndex, id, isShieldedCable) result(res)
         type(json_value), pointer :: termination_list, termination
         integer, intent(in) :: label
         integer, intent(in) :: elementIndex, id
         logical, intent(in) :: isShieldedCable
         type(polyline_t) :: polyline
         type(aux_node_t) :: res
         integer :: cable_index
         integer :: stat
         character(len=BUFSIZE) :: warningMsg
         call this%core%get_child(termination_list, elementIndex, termination)
         
         res%node%termination%termination_type = readTerminationType(termination)
         res%node%termination%capacitance = readTerminationRLC(termination,J_MAT_TERM_CAPACITANCE, default = 1e22_RKIND)
         res%node%termination%resistance = readTerminationRLC(termination, J_MAT_TERM_RESISTANCE, default = 0.0_RKIND)
         res%node%termination%inductance = readTerminationRLC(termination, J_MAT_TERM_INDUCTANCE, default=0.0_RKIND)
         res%node%termination%source = readGeneratorOnTermination(id,label)
         res%node%termination%model = readTerminationModel(termination)
         res%node%termination%networkCircuitNode = readTerminationnetworkCircuitNode(termination, default = -1)

         res%node%side = label
         res%node%conductor_in_cable = elementIndex

         call elemIdToCable%get(key(id), value=cable_index, stat=stat)
         if (stat == 0) then
         res%node%belongs_to_cable => mtln_res%cables(cable_index)%ptr

         polyline = this%mesh%getPolyline(id)
            if (label == TERMINAL_NODE_SIDE_INI) then
               res%cId = polyline%coordIds(1)
               res%relPos = this%mesh%getCoordinate(polyline%coordIds(1))
            else if (label == TERMINAL_NODE_SIDE_END) then
               res%cId = polyline%coordIds(ubound(polyline%coordIds,1))
               res%relPos = this%mesh%getCoordinate(polyline%coordIds(ubound(polyline%coordIds,1)))
            end if

            if (res%node%termination%termination_type == TERMINATION_SHORT .and. .not. isShieldedCable) then
               if (.not. terminalTouchesAnyEntity(res%cId, res%relPos, id)) then
                  res%node%termination%termination_type = TERMINATION_OPEN
                  write(warningMsg, '(A)') 'MTLN terminal on cable '//trim(res%node%belongs_to_cable%name)// &
                        ' (conductor '//trim(intToStr(elementIndex))//', side '//trim(sideToStr(label))//') is short but not touching any wire or non-vacuum material. Treating as open.'
                  call log_msg(LOG_WARN, 'SMBJSON', trim(warningMsg))
               end if
            end if
         end if
      end function

      logical function terminalTouchesAnyEntity(cId, relPos, ownElemId)
         integer, intent(in) :: cId, ownElemId
         type(coordinate_t), intent(in) :: relPos
         terminalTouchesAnyEntity = touchesOtherWire(cId, ownElemId) .or. touchesNonVacuumMaterial(cId, relPos)
      end function

      logical function touchesOtherWire(cId, ownElemId)
         integer, intent(in) :: cId, ownElemId
         type(materialAssociation_t), dimension(:), allocatable :: wireMAs
         type(polyline_t) :: pl
         logical :: found
         integer :: i, j

         wireMAs = [this%getMaterialAssociations([J_MAT_TYPE_UNSHIELDED_MULTIWIRE]), &
                    this%getMaterialAssociations([J_MAT_TYPE_SHIELDED_MULTIWIRE]), &
                    this%getMaterialAssociations([J_MAT_TYPE_WIRE])]

         do i = 1, size(wireMAs)
            do j = 1, size(wireMAs(i)%elementIds)
               if (wireMAs(i)%elementIds(j) == ownElemId) cycle
               pl = this%mesh%getPolyline(wireMAs(i)%elementIds(j), found)
               if (found) then
                  if (any(pl%coordIds == cId)) then
                     touchesOtherWire = .true.
                     return
                  end if
               end if
            end do
         end do
         touchesOtherWire = .false.
      end function

      logical function touchesNonVacuumMaterial(cId, relPos)
         integer, intent(in) :: cId
         type(coordinate_t), intent(in) :: relPos
         type(json_value), pointer :: allMatAss, mAPtr
         type(json_value_ptr_t) :: mat
         type(materialAssociation_t) :: mA
         character(len=:), allocatable :: matType
         logical :: found
         integer :: i, j, ix, iy, iz

         ix = nint(relPos%position(1))
         iy = nint(relPos%position(2))
         iz = nint(relPos%position(3))

         call this%core%get(this%root, J_MATERIAL_ASSOCIATIONS, allMatAss, found)
         if (.not. found) then
            touchesNonVacuumMaterial = .false.
            return
         end if

         do i = 1, this%core%count(allMatAss)
            call this%core%get_child(allMatAss, i, mAPtr)
            mA = this%parseMaterialAssociation(mAPtr)
            mat = this%matTable%getId(mA%materialId)
            matType = this%getStrAt(mat%p, J_TYPE)

            if (matType == J_MAT_TYPE_WIRE .or. &
                matType == J_MAT_TYPE_UNSHIELDED_MULTIWIRE .or. &
                matType == J_MAT_TYPE_SHIELDED_MULTIWIRE .or. &
                matType == J_MAT_TYPE_TERMINAL .or. &
                matType == J_MAT_TYPE_CONNECTOR) cycle

            if (matType == J_MAT_TYPE_ISOTROPIC) then
               if (isVacuumIsotropic(mat%p)) cycle
            end if

            do j = 1, size(mA%elementIds)
               if (elementTouchesCoordinate(mA%elementIds(j), cId, ix, iy, iz)) then
                  touchesNonVacuumMaterial = .true.
                  return
               end if
            end do
         end do

         touchesNonVacuumMaterial = .false.
      end function

      logical function elementTouchesCoordinate(elemId, cId, ix, iy, iz)
         integer, intent(in) :: elemId, cId, ix, iy, iz
         type(node_t) :: node
         type(polyline_t) :: pl
         type(cell_region_t) :: cr
         logical :: found
         integer :: k

         node = this%mesh%getNode(elemId, found)
         if (found) then
            elementTouchesCoordinate = any(node%coordIds == cId)
            return
         end if

         pl = this%mesh%getPolyline(elemId, found)
         if (found) then
            elementTouchesCoordinate = any(pl%coordIds == cId)
            return
         end if

         cr = this%mesh%getCellRegion(elemId, found)
         if (found) then
            do k = 1, size(cr%intervals)
               if (intervalContainsNode(cr%intervals(k), ix, iy, iz)) then
                  elementTouchesCoordinate = .true.
                  return
               end if
            end do
         end if

         elementTouchesCoordinate = .false.
      end function

      logical function intervalContainsNode(interval, ix, iy, iz)
         type(cell_interval_t), intent(in) :: interval
         integer, intent(in) :: ix, iy, iz
         integer :: ax, bx, ay, by, az, bz

         ax = min(interval%startNode%cell(1), interval%endNode%cell(1))
         bx = max(interval%startNode%cell(1), interval%endNode%cell(1))
         ay = min(interval%startNode%cell(2), interval%endNode%cell(2))
         by = max(interval%startNode%cell(2), interval%endNode%cell(2))
         az = min(interval%startNode%cell(3), interval%endNode%cell(3))
         bz = max(interval%startNode%cell(3), interval%endNode%cell(3))

         intervalContainsNode = (ix >= ax .and. ix <= bx .and. &
                                 iy >= ay .and. iy <= by .and. &
                                 iz >= az .and. iz <= bz)
      end function

      logical function isVacuumIsotropic(matPtr)
         type(json_value), pointer, intent(in) :: matPtr
         real(kind=RKIND) :: relEps, relMu, sigmaE, sigmaM
         real(kind=RKIND) :: absEps, absMu
         real(kind=RKIND), parameter :: TOL = 1.0e-12_RKIND

         relEps = this%getRealAt(matPtr, J_MAT_REL_PERMITTIVITY, default = 1.0_RKIND)
         relMu = this%getRealAt(matPtr, J_MAT_REL_PERMEABILITY, default = 1.0_RKIND)
         sigmaE = this%getRealAt(matPtr, J_MAT_ELECTRIC_CONDUCTIVITY, default = 0.0_RKIND)
         sigmaM = this%getRealAt(matPtr, J_MAT_MAGNETIC_CONDUCTIVITY, default = 0.0_RKIND)

         absEps = this%getRealAt(matPtr, J_MAT_ABS_PERMITTIVITY, default = relEps*EPSILON_VACUUM)
         absMu = this%getRealAt(matPtr, J_MAT_ABS_PERMEABILITY, default = relMu*MU_VACUUM)

         isVacuumIsotropic = abs(relEps - 1.0_RKIND) <= tol .and. &
                             abs(relMu - 1.0_RKIND) <= tol .and. &
                             abs(absEps - EPSILON_VACUUM) <= max(tol, tol*EPSILON_VACUUM) .and. &
                             abs(absMu - MU_VACUUM) <= max(tol, tol*MU_VACUUM) .and. &
                             abs(sigmaE) <= tol .and. abs(sigmaM) <= tol
      end function

      function sideToStr(side) result(res)
         integer, intent(in) :: side
         character(len=:), allocatable :: res
         if (side == TERMINAL_NODE_SIDE_INI) then
            res = 'initial'
         else if (side == TERMINAL_NODE_SIDE_END) then
            res = 'end'
         else
            res = 'undefined'
         end if
      end function

      function intToStr(v) result(res)
         integer, intent(in) :: v
         character(len=:), allocatable :: res
         character(len=20) :: tmp
         write(tmp, '(I0)') v
         res = trim(tmp)
      end function

      function readGeneratorOnTermination(id, label) result(res)
         integer, intent(in) :: id, label
         type(json_value), pointer :: sources
         type(json_value_ptr_t), dimension(:), allocatable :: genSrcs
         logical :: found
         type(node_source_t) :: res
         integer :: polylineId

         character(len=*), dimension(1), parameter :: VALIDTYPES = &
         [J_SRC_TYPE_GEN]

         call this%core%get(this%root, J_SOURCES, sources, found)
         if (.not. found) then
            res%path_to_excitation = trim("")
            res%source_type = SOURCE_TYPE_UNDEFINED
            return
         end if
         
         genSrcs = this%jsonValueFilterByKeyValues(sources, J_TYPE, VALIDTYPES)
         if (size(genSrcs) == 0) then
            res%path_to_excitation = trim("")
            res%source_type = SOURCE_TYPE_UNDEFINED
            return
         end if


         block
            type(node_t) :: srcCoord
            integer, dimension(:), allocatable :: sourceElemIds
            type(polyline_t) :: poly
            integer :: i

            poly = this%mesh%getPolyline(id)
            do i = 1, size(genSrcs)
               if (.not. this%existsAt(genSrcs(i)%p, J_SRC_MAGNITUDE_FILE)) then
                  call log_msg(LOG_ERROR, 'SMBJSON', 'magnitudeFile of source missing')
                  res%path_to_excitation = trim("")
                  res%source_type = SOURCE_TYPE_UNDEFINED
                  return
               end if
               if (.not. this%existsAt(genSrcs(i)%p, J_FIELD)) then
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Type of generator is ambigous')
                  res%path_to_excitation = trim("")
                  res%source_type = SOURCE_TYPE_UNDEFINED
                  return
               end if
               if (this%getStrAt(genSrcs(i)%p, J_FIELD) /= J_FIELD_VOLTAGE .and. &
                   this%getStrAt(genSrcs(i)%p, J_FIELD) /= J_FIELD_CURRENT) then 
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Only voltage and current generators are supported')
                  res%path_to_excitation = trim("")
                  res%source_type = SOURCE_TYPE_UNDEFINED
                  return
               end if

               if (isSourceAttachedToLine(genSrcs(i)%p, poly, id, label)) then
                  if (this%getStrAt(genSrcs(i)%p, J_FIELD) == J_FIELD_VOLTAGE) then
                     res%source_type = SOURCE_TYPE_VOLTAGE
                     res%resistance = this%getRealAt(genSrcs(i)%p, J_SRC_RESISTANCE_GEN, default = 0.0_rkind)
                  else if (this%getStrAt(genSrcs(i)%p, J_FIELD) == J_FIELD_CURRENT) then
                     res%source_type = SOURCE_TYPE_CURRENT
                     res%resistance = this%getRealAt(genSrcs(i)%p, J_SRC_RESISTANCE_GEN, default = 1.0e22_rkind)
                  end if
                  res%path_to_excitation = trim(this%getStrAt(genSrcs(i)%p, J_SRC_MAGNITUDE_FILE))
                  res%sim_final_time = mtln_res%time_step*mtln_res%number_of_steps
                  return
               end if

            end do
            res%path_to_excitation = trim("")
            res%source_type = SOURCE_TYPE_UNDEFINED
         end block
      end function

      function isSourceAttachedToLine(src, polyline, id, label) result(res)
         type(json_value), pointer, intent(in) :: src
         type(polyline_t), intent(in) :: polyline
         integer, intent(in) :: id, label
         integer :: elementIndex
         integer, dimension(:), allocatable :: sourceElemIds
         type(node_t) :: srcCoord
         logical :: res

         sourceElemIds = this%getIntsAt(src, J_ELEMENTIDS)
         srcCoord = this%mesh%getNode(sourceElemIds(1))

         if (label == TERMINAL_NODE_SIDE_INI) then
            elementIndex = 1
         else if (label == TERMINAL_NODE_SIDE_END) then 
            elementIndex = ubound(polyline%coordIds,1)
         end if
         
         if (this%existsAt(src, J_SRC_ATTACHED_ID)) then 
            res = (srcCoord%coordIds(1) == polyline%coordIds(elementIndex)) .and. (this%getIntAt(src, J_SRC_ATTACHED_ID) == id)
         else
            res = (srcCoord%coordIds(1) == polyline%coordIds(elementIndex))
         end if

      end function

      function readTerminationType(termination) result(res)
         type(json_value), pointer :: termination
         integer :: res
         character(:), allocatable :: typeName
         typeName = this%getStrAt(termination, J_TYPE)
         if (typeName == J_MAT_TERM_TYPE_OPEN) then
            res = TERMINATION_OPEN
         else if (typeName == J_MAT_TERM_TYPE_SHORT) then
            res = TERMINATION_SHORT
         else if (typeName == J_MAT_TERM_TYPE_SERIES) then
            res = TERMINATION_SERIES
         else if (typeName == J_MAT_TERM_TYPE_PARALLEL) then
            res = TERMINATION_PARALLEL
         else if (typeName == J_MAT_TERM_TYPE_RSLCP) then
            res = TERMINATION_RSLCP
         else if (typeName == J_MAT_TERM_TYPE_LSRCP) then
            res = TERMINATION_LSRCP
         else if (typeName == J_MAT_TERM_TYPE_CSLRP) then
            res = TERMINATION_CSLRP
         else if (typeName == J_MAT_TERM_TYPE_RCSLP) then
            res = TERMINATION_RCSLP
         else if (typeName == J_MAT_TERM_TYPE_LCSRP) then
            res = TERMINATION_LCSRP
         else if (typeName == J_MAT_TERM_TYPE_RLSCP) then
            res = TERMINATION_RLSCP
         else if (typeName == J_MAT_TERM_TYPE_CIRCUIT) then 
            res = TERMINATION_CIRCUIT
         else if (typeName == J_MAT_TERM_TYPE_NETWORK) then 
            res = TERMINATION_NETWORK
         else
            res = TERMINATION_UNDEFINED
         end if
      end function

      function readTerminationModel(termination) result(res)
         type(json_value), pointer :: termination
         type(terminal_circuit_t) :: res
         if (this%existsAt(termination, J_MAT_TERM_MODEL_FILE)) then
            res%file = this%getStrAt(termination, J_MAT_TERM_MODEL_FILE)
         else
            res%file = ""
         end if

         if (this%existsAt(termination, J_MAT_TERM_MODEL_NAME)) then
            res%name = this%getStrAt(termination, J_MAT_TERM_MODEL_NAME)
         else
            res%name = ""
         end if

      end function

      function readTerminationnetworkCircuitNode(termination, default) result(res)
         type(json_value), pointer :: termination
         integer, intent(in) :: default
         integer :: res
         if (this%existsAt(termination, J_MAT_TERM_MODEL_NODE)) then
            res = this%getIntAt(termination, J_MAT_TERM_MODEL_NODE)
         else
            res = default
         end if

      end function

      function readTerminationRLC(termination, label, default) result(res)
         type(json_value), pointer :: termination
         character(*), intent(in) :: label
         real(kind=RKIND), intent(in) :: default
         real(kind=RKIND) :: res
         if (this%existsAt(termination, label)) then
            res = this%getRealAt(termination, label)
         else
            res = default
         end if

      end function

      function readWireGenerators() result(res)
         type(parsed_generator_t), dimension(:), allocatable :: res
         type(json_value), pointer :: sources
         type(json_value_ptr_t), dimension(:), allocatable :: gens
         logical :: found
         integer :: i, n
         type(linel_t), dimension(:), allocatable :: linels
         type(polyline_t) :: pl
         type(coordinate_t) :: coord
         integer :: idAndPos(2), elementIndex

         call this%core%get(this%root, J_sources, sources, found)
         if (.not. found) then
            allocate(res(0))
            return
         end if
         gens = [this%jsonValueFilterByKeyValue(sources, J_TYPE, J_SRC_TYPE_GEN)]

         n = 0
         do i =1, size(gens)
            if (IsGeneratorOnWire(gens(i)%p)) n = n + 1
         end do
         allocate(res(n))
         if (n == 0) return
         n = 1

         do i = 1, size(gens)
            if (IsGeneratorOnWire(gens(i)%p)) then
               if (.not. this%existsAt(gens(i)%p, J_SRC_MAGNITUDE_FILE)) then
                  call log_msg(LOG_ERROR, 'SMBJSON', 'magnitudeFile of source missing')
               end if

               select case(this%getStrAt(gens(i)%p, J_FIELD))
               case (J_FIELD_VOLTAGE)
                  res(n)%generator_type = SOURCE_TYPE_VOLTAGE
                  res(n)%resistance = this%getRealAt(gens(i)%p, J_SRC_RESISTANCE_GEN, default = 0.0_rkind)
               case (J_FIELD_CURRENT)
                  res(n)%generator_type = SOURCE_TYPE_CURRENT
                  res(n)%resistance = this%getRealAt(gens(i)%p, J_SRC_RESISTANCE_GEN, default = 1.0e22_rkind)
               case default
                  call log_msg(LOG_ERROR, 'SMBJSON', 'Field block of source of type generator must be current or voltage')
               end select
               res(n)%path_to_excitation = this%getStrAt(gens(i)%p, J_SRC_MAGNITUDE_FILE)
               res(n)%sim_final_time = mtln_res%time_step*mtln_res%number_of_steps
               idAndPos = getPolylineElemIdAndConductorOfGenerator(gens(i)%p)
               call elemIdToCable%get(key(idAndPos(1)), value=elementIndex)
               coord = GetCoordinateFromElemIdNode(gens(i)%p)
               pl = this%mesh%getPolyline(idAndPos(1))
               linels = this%mesh%polylineToLinels(pl)

               res(n)%conductor = idAndPos(2)
               res(n)%elementIndex = findIndexInLinels(coord, linels)
               res(n)%attached_to_cable => mtln_res%cables(elementIndex)%ptr

               n = n + 1
            end if
         end do
      end function

      logical function IsGeneratorOnWire(p)
         type(json_value), pointer :: p
         character(len=:), allocatable :: fieldLabel
         logical :: found
         type(materialAssociation_t), dimension(:), allocatable :: mAs
         integer :: i, j, k, l
         integer :: cId
         type(polyline_t) :: polyline
         IsGeneratorOnWire = .false.
         fieldLabel = this%getStrAt(p, J_FIELD, found=found)
         if (.not. found .or. (fieldLabel /= J_FIELD_CURRENT .and. fieldLabel /= J_FIELD_VOLTAGE)) then
            IsGeneratorOnWire = .false.
            call log_msg(LOG_ERROR, 'SMBJSON', 'field type not recognized')
            return 
         end if

         block
            type(pixel_t) :: pixel
            integer, dimension(:), allocatable :: eIds
            eIds = this%getIntsAt(p, J_ELEMENTIDS)
            pixel = getPixelFromElementId(this%mesh, eIds(1))
            cId = pixel%tag
         end block

         mAs = this%getMaterialAssociations([ &
               J_MAT_TYPE_SHIELDED_MULTIWIRE//'  ',&
               J_MAT_TYPE_UNSHIELDED_MULTIWIRE    ,&
               J_MAT_TYPE_WIRE//'               ' ])

         do i = 1, size(mAs)
            do l = 1, size(mAs(i)%elementIds)
               polyline = this%mesh%getPolyline(mAs(i)%elementIds(l))
               do j = 2, size(polyline%coordIds)-1
                  if (polyline%coordIds(j) == cId) then
                     if (fieldLabel == J_FIELD_VOLTAGE .and. (mAs(i)%matAssType == J_MAT_TYPE_WIRE .or. mAs(i)%matAssType == J_MAT_TYPE_UNSHIELDED_MULTIWIRE)) then 
                        call log_msg(LOG_ERROR, 'SMBJSON', 'Voltage generators cannot be defined on wire/unshieldedMultiwire interior points')
                        return
                     else if (fieldLabel == J_FIELD_CURRENT .and. mAs(i)%matAssType == J_MAT_TYPE_SHIELDED_MULTIWIRE) then 
                        call log_msg(LOG_ERROR, 'SMBJSON', 'Current generators cannot be defined on shieldedMultiwire interior points')
                        return
                     end if
                     IsGeneratorOnWire = .true.
                     return
                  end if
               end do
            end do
         end do

      end function

      subroutine readMultiwireProbes(res)
         type(probe_t), dimension(:), allocatable, intent(out) :: res
         type(json_value_ptr_t), dimension(:), allocatable :: wire_probes
         type(json_value), pointer :: probes
         integer :: i, j, elementIndex, n
         integer, dimension(:), allocatable :: ids
         type(coordinate_t) :: probe_node_coord
         type(linel_t), dimension(:), allocatable :: linels
         type(polyline_t) :: pl
         class(cable_t), pointer :: cable_ptr, aux_ptr
         logical :: parent_cable_found = .false., found

         call this%core%get(this%root, J_PROBES, probes, found)
         if (.not. found) then
            allocate(res(0))
            return
         end if
         wire_probes = [this%jsonValueFilterByKeyValue(probes, J_TYPE, J_PR_TYPE_WIRE)]

         n = countNumberOfMultiwireProbes(wire_probes)
         allocate(res(n))

         n = 0
         do i = 1, size(wire_probes)
            if (isProbeDefinedOnMultiwire(wire_probes(i)%p)) then
               ids = getPolylineElemIdOfMultiwireProbe(wire_probes(i)%p)
               probe_node_coord = GetCoordinateFromElemIdNode(wire_probes(i)%p)

               do j = 1, size(ids)
                  n = n + 1
                  res(n)%probe_name = readProbeName(wire_probes(i)%p)
                  res(n)%probe_type = readProbeType(wire_probes(i)%p)
                  res(n)%probe_position = probe_node_coord%position
                  
                  call elemIdToCable%get(key(ids(j)), value=elementIndex)
                  pl = this%mesh%getPolyline(ids(j))
                  linels = this%mesh%polylineToLinels(pl)
                  res(n)%elementIndex = findIndexInLinels(probe_node_coord, linels)

                  cable_ptr => mtln_res%cables(elementIndex)%ptr
                  ! Inside select type, cable_ptr is shielded_multiwire_t but parent_cable is cable_t
                  ! Outside, cable_t does not have the parent_cable member
                  ! aux_ptr is used insted of cable_ptr => cable_ptr%parent_cable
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
                  res(n)%attached_to_cable => cable_ptr
               end do
            else
               call log_msg(LOG_ERROR, 'SMBJSON', 'Wire probe "'//readProbeName(wire_probes(i)%p)// &
                  '" must reference a node whose coordinateId belongs to a wire polyline')
            end if
         end do
      end subroutine

      function GetCoordinateFromElemIdNode(object) result (res)
         type(json_value), pointer, intent(in) :: object
         type(coordinate_t) :: res

         integer, dimension(:), allocatable :: elemIds
         type(node_t) :: node

         elemIds = this%getIntsAt(object, J_ELEMENTIDS)
         node = this%mesh%getNode(elemIds(1))
         res = this%mesh%getCoordinate(node%coordIds(1))
      end function

      function findIndexPositionInLinels(elemIds, linels) result(res)
         integer, dimension(:), intent(in) :: elemIds
         type(linel_t), dimension(:), intent(in) :: linels
         type(pixel_t) :: pixel
         integer :: res
         integer :: i

         pixel = this%mesh%nodeToPixel(this%mesh%getNode(elemIds(1)))
         do i = 1, size(linels)
            if (linels(i)%tag == pixel%tag) then
               res = i
               return
            end if
         end do

         call log_msg(LOG_ERROR, 'SMBJSON', "Source could not be found in linels.")

      end function


      function findIndexInLinels(coord, linels) result(res)
         type(coordinate_t) :: coord
         type(linel_t), dimension(:), allocatable :: linels
         type(coordinate_t), dimension(:), allocatable :: linelCoords

         integer :: i, m(1), res, or
         real, dimension(:), allocatable :: distance_to_linel_cell

         allocate(linelCoords(size(linels)+1))
         do i = 1, size(linels)
            linelCoords(i)%position(1) = linels(i)%cell(1)
            linelCoords(i)%position(2) = linels(i)%cell(2)
            linelCoords(i)%position(3) = linels(i)%cell(3)
            if (linels(i)%orientation < 0) then
               or = abs(linels(i)%orientation)
               linelCoords(i)%position(or) = linelCoords(i)%position(or) + 1
            end if
         end do
         or = linels(size(linels))%orientation
         linelCoords(size(linels)+1)%position = linelCoords(size(linels))%position
         linelCoords(size(linels)+1)%position(abs(or)) = linelCoords(i)%position(abs(or)) + merge(1,-1,or>0)

         allocate(distance_to_linel_cell(size(linelCoords)))
         do i = 1, size(linelCoords)
            distance_to_linel_cell(i) = norm2(linelCoords(i)%position-coord%position)
         end do
         m = minloc(distance_to_linel_cell)
         res = m(1)
      end function

      logical function isProbeDefinedOnMultiwire(p)
         type(json_value), pointer :: p
         character(len=:), allocatable :: fieldLabel
         type(materialAssociation_t), dimension(:), allocatable :: mAs
         integer :: i, j
         integer :: cId
         type(polyline_t) :: polyline
         
         fieldLabel = this%getStrAt(p, J_FIELD, default=J_FIELD_CURRENT)
         if (fieldLabel /= J_FIELD_CURRENT .and. fieldLabel /= J_FIELD_VOLTAGE) then
            isProbeDefinedOnMultiwire = .false.
            return
         end if

         block
            type(pixel_t) :: pixel
            integer, dimension(:), allocatable :: eIds
            eIds = this%getIntsAt(p, J_ELEMENTIDS)
            pixel = getPixelFromElementId(this%mesh, eIds(1))
            cId = pixel%tag
         end block

         mAs = this%getMaterialAssociations([ &
                J_MAT_TYPE_SHIELDED_MULTIWIRE//'  ',&
                J_MAT_TYPE_UNSHIELDED_MULTIWIRE    ,&
                J_MAT_TYPE_WIRE//'               ' ])

         do i = 1, size(mAs)
            polyline = this%mesh%getPolyline(mAs(i)%elementIds(1))
            do j = 1, size(polyline%coordIds)
               if (polyline%coordIds(j) == cId) then
                  isProbeDefinedOnMultiwire = .true.
                  return
               end if
            end do
         end do

         isProbeDefinedOnMultiwire = .false.
      end function

      function countNumberOfMultiwireProbes(probes) result(res)
         type(json_value_ptr_t), dimension(:), allocatable :: probes
         integer :: i
         integer, dimension(:), allocatable :: ids
         integer :: res
         res = 0
         do i = 1, size(probes)
            if (isProbeDefinedOnMultiwire(probes(i)%p)) then
               ids = getPolylineElemIdOfMultiwireProbe(probes(i)%p)
               res = res + size(ids)
            end if
         end do
      end function

      function getPolylineElemIdOfMultiwireProbe(p) result(res)
         type(json_value), pointer :: p
         type(polyline_t) :: polyline
         integer, dimension(:), allocatable :: res
         type(materialAssociation_t), dimension(:), allocatable :: mAs
         integer :: i, j
         integer :: cId

         block
            type(pixel_t) :: pixel
            integer, dimension(:), allocatable :: eIds
            eIds = this%getIntsAt(p, J_ELEMENTIDS)
            pixel = getPixelFromElementId(this%mesh, eIds(1))
            cId = pixel%tag
         end block

         mAs = this%getMaterialAssociations([ &
                J_MAT_TYPE_SHIELDED_MULTIWIRE//'  ',&
                J_MAT_TYPE_UNSHIELDED_MULTIWIRE    ,&
                J_MAT_TYPE_WIRE//'               ' ])
         allocate(res(0))
         do i = 1, size(mAs)
            polyline = this%mesh%getPolyline(mAs(i)%elementIds(1))
            do j = 1, size(polyline%coordIds)
               if (polyline%coordIds(j) == cId) then
                  res = [res, mAs(i)%elementIds(1)]
               end if
            end do
         end do
      end function

      function getPolylineElemIdAndConductorOfGenerator(p) result(res)
         type(json_value), pointer :: p
         type(polyline_t) :: polyline
         integer :: res(2)
         type(materialAssociation_t), dimension(:), allocatable :: mAs
         integer :: i, j, k
         integer :: cId

         block
            type(pixel_t) :: pixel
            integer, dimension(:), allocatable :: eIds
            eIds = this%getIntsAt(p, J_ELEMENTIDS)
            pixel = getPixelFromElementId(this%mesh, eIds(1))
            cId = pixel%tag
         end block

         mAs = this%getMaterialAssociations([ &
                J_MAT_TYPE_SHIELDED_MULTIWIRE//'  ',&
                J_MAT_TYPE_UNSHIELDED_MULTIWIRE    ,&
                J_MAT_TYPE_WIRE//'               ' ])
         res(:) = 0
         do i = 1, size(mAs)
            do k = 1, size(mAs(i)%elementIds)
               polyline = this%mesh%getPolyline(mAs(i)%elementIds(k))
               do j = 2, size(polyline%coordIds)-1
                  if (polyline%coordIds(j) == cId) then
                     res(1) = mAs(i)%elementIds(k)
                     res(2) = k
                  end if
               end do
            end do
         end do
         if (all(res(:) == 0)) call log_msg(LOG_ERROR, 'SMBJSON', 'Generator does not belong to any wire, unshielded multiwire or shielded multiwire')
      end function

      function readProbeType(probe) result(res)
         type(json_value), pointer :: probe
         character(:), allocatable :: probe_type
         integer :: res
         character(len=BUFSIZE) :: errorMsg

         probe_type = this%getStrAt(probe, J_FIELD, default=J_FIELD_CURRENT)
         if (probe_type == J_FIELD_VOLTAGE) then
            res = PROBE_TYPE_VOLTAGE
         else if (probe_type == J_FIELD_CURRENT) then
            res = PROBE_TYPE_CURRENT
         else
            write(errorMsg,*) 'probe type '//probe_type//' not supported'
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
            res = PROBE_TYPE_UNDEFINED
         end if
      end function

      function readProbeName(probe) result(res)
         type(json_value), pointer :: probe
         character(:), allocatable :: res
         if (this%existsAt(probe, J_NAME)) then
            res = this%getStrAt(probe, J_NAME)
         else
            res = ""
         end if
      end function

      function getPointerToParentCable(cables, id) result(res)
         ! type(cable_t), dimension(:), pointer :: cables
         type(cable_abstract_t), dimension(:), allocatable :: cables
         integer, intent(in) :: id
         integer :: mStat
         integer :: elementIndex
         class(cable_t), pointer :: res


         call elemIdToCable%check_key(key(id), mStat)
         if (mStat /= 0) then
            res => null()
         else
            call elemIdToCable%get(key(id), value=elementIndex)
            res => cables(elementIndex)%ptr
         end if
      end function

      function findConnectorWithId(conn_Id) result(res)
         integer, intent(in) :: conn_id
         integer :: conn_index
         type(connector_t), pointer :: res
         if (conn_id /= -1) then
            call connIdToConnector%get(key(conn_id), conn_index)
            res => mtln_res%connectors(conn_index)
         else
            res => null()
         end if
      end function

      function getParentPositionInMultiwire(id) result(res)
         integer, intent(in) :: id
         integer :: mStat
         integer :: res

         call elemIdToPosition%check_key(key(id), mStat)
         if (mStat /= 0) then
            return
         end if
         call elemIdToPosition%get(key(id), value=res)
      end function

      subroutine addConnIdToConnectorMap(map, conn)
         type(fhash_tbl_t), intent(inout) :: map
         type(connector_t), dimension(:), intent(in) :: conn
         integer :: i
         if (size(conn) == 0) return
         do i = 1, size(conn)
            call map%set(key(conn(i)%id), i)
         end do
      end subroutine


      subroutine addElemIdToCableMap(map, elemIds, elementIndex)
         type(fhash_tbl_t), intent(inout) :: map
         integer, dimension(:), intent(in) :: elemIds
         integer :: elementIndex
         integer :: i
         do i = 1, size(elemIds)
            call map%set(key(elemIds(i)), elementIndex)
         end do
      end subroutine

      subroutine addElemIdToPositionMap(map, elemIds)
         type(fhash_tbl_t), intent(inout) :: map
         integer, dimension(:), allocatable, intent(in) :: elemIds
         integer :: i
         do i = 1, size(elemIds)
            call map%set(key(elemIds(i)), i)
         end do
      end subroutine

      function getCableElemIds(cable) result(res)
         type(json_value), pointer :: cable
         integer, dimension(:), allocatable :: res
         if (this%existsAt(cable, J_ELEMENTIDS)) then
            res = this%getIntsAt(cable, J_ELEMENTIDS)
         else
            allocate(res(0))
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading materialAssociation region: elementIds label not found')
         end if
      end function


      function readMTLNCable(j_cable) result(res)
         type(materialAssociation_t), intent(in) :: j_cable
         type(Desplazamiento_t) :: mtln_despl
         class(cable_t), pointer :: res
         type(json_value_ptr_t) :: material
         integer :: nConductors
         logical :: found
         character(:), allocatable :: materialType
         character(len=MAX_LINE) :: tagLabel
         type(segment_t), dimension(:), allocatable :: cable_segments
         real(kind=rkind), allocatable, dimension(:) :: cable_step_size
         real(kind=rkind) :: totalLength
         material = this%matTable%getId(j_cable%materialId)
         materialType = this%getStrAt(material%p, J_TYPE)
         mtln_despl = buildMTLNDespl()
         cable_segments = buildSegments(j_cable, mtln_despl)
         cable_step_size = buildStepSize(cable_segments, mtln_despl)
         totalLength = sum(cable_step_size)
         select case (materialType)
         case (J_MAT_TYPE_SHIELDED_MULTIWIRE)
            allocate(shielded_multiwire_t :: res)
            select type(res)
            type is(shielded_multiwire_t)
               res%transfer_impedance = buildTransferImpedance(material)
               call assignPULProperties(res, material, size(j_cable%elementIds))
               if (j_cable%hasTotalResistance) then
                  res%resistance_per_meter = vectorToDiagonalMatrix( &
                     j_cable%totalResistance / totalLength)
               end if
            end select
         case (J_MAT_TYPE_UNSHIELDED_MULTIWIRE, J_MAT_TYPE_WIRE)
            allocate(unshielded_multiwire_t :: res)
            select type(res)
            type is(unshielded_multiwire_t)
               call assignInCellProperties(res, material, size(j_cable%elementIds))
               if (j_cable%hasTotalResistance) then
                  res%resistance_per_meter = vectorToDiagonalMatrix( &
                     j_cable%totalResistance / totalLength)
               end if
               write(tagLabel, '(i10)') j_cable%elementIds(1)
               res%tag = trim(adjustl(tagLabel))
            end select
         case default
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading cable: material type is not valid")
         end select
         res%initial_connector => findConnectorWithId(j_cable%initialConnectorId)
         res%end_connector => findConnectorWithId(j_cable%endConnectorId)
         res%name = j_cable%name
         res%segments = cable_segments
         res%n_segments = size(cable_segments)
         res%step_size = cable_step_size

      end function

      function buildMTLNDespl() result(res)
         type(Desplazamiento_t) :: despl, res
         despl = this%readGrid()
         res%nx = despl%nx
         res%ny = despl%ny
         res%nz = despl%nz
         call copyAndEnlargeDes(res%desX, despl%desX, despl%mX2)
         call copyAndEnlargeDes(res%desY, despl%desY, despl%mY2)
         call copyAndEnlargeDes(res%desZ, despl%desZ, despl%mZ2)
      end function

      subroutine copyAndEnlargeDes(copy, d, n)
         real(kind=RKIND), dimension(:), pointer :: copy, d
         integer :: n
         allocate(copy(0:n-1))
         if (size(d) == 1) then
            copy(:) = d(1)
         else
            copy = d
         end if
      end subroutine

      function buildTransferImpedance(mat) result(res)
         type(json_value_ptr_t):: mat
         type(transfer_impedance_per_meter_t) :: res
         type(json_value), pointer :: z
         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_TRANSFER_IMPEDANCE)) then
            call this%core%get(mat%p, J_MAT_MULTIWIRE_TRANSFER_IMPEDANCE,  z)
            res = readTransferImpedance(z)
         else
            res = noTransferImpedance()
         end if
      end function

      subroutine assignPULProperties(res, mat, n)
         type(shielded_multiwire_t), intent(inout) :: res
         type(json_value_ptr_t) :: mat
         integer, intent(in) :: n
         real(kind=rkind), dimension(:,:), allocatable :: null_matrix
         logical :: found

         allocate(null_matrix(n,n), source = 0.0_rkind)
         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_INDUCTANCE)) then
            res%inductance_per_meter = this%getMatrixAt(mat%p, J_MAT_MULTIWIRE_INDUCTANCE,found)
         else
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading material region: inductancePerMeter label not found.")
            res%inductance_per_meter = null_matrix
         end if

         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_CAPACITANCE)) then
            res%capacitance_per_meter = this%getMatrixAt(mat%p, J_MAT_MULTIWIRE_CAPACITANCE,found)
         else
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading material region: capacitancePerMeter label not found.")
            res%capacitance_per_meter = null_matrix
         end if

         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE)) then
            res%resistance_per_meter = vectorToDiagonalMatrix(this%getRealsAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE,found))
         else
            res%resistance_per_meter = null_matrix
         end if

         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE)) then
            res%conductance_per_meter = vectorToDiagonalMatrix(this%getRealsAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE,found))
         else
            res%conductance_per_meter = null_matrix
         end if
      end subroutine

      subroutine assignInCellProperties(res, mat, n)
         type(unshielded_multiwire_t), intent(inout) :: res
         type(json_value_ptr_t) :: mat
         type(json_value), pointer :: multipolarExpansionPtr
         integer, intent(in) :: n
         integer :: m
         real(kind=rkind), dimension(:,:), allocatable :: null_matrix
         logical :: found
         logical :: areFixedInCell
         logical :: areMultipolarInCell
         logical :: hasRadius
         real(kind=RKIND), dimension(:), allocatable :: r, c

         allocate(null_matrix(n,n), source = 0.0_rkind)

         areFixedInCell = &
            this%existsAt(mat%p, J_MAT_MULTIWIRE_INDUCTANCE) .and. &
            this%existsAt(mat%p, J_MAT_MULTIWIRE_CAPACITANCE)
         areMultipolarInCell = &
            this%existsAt(mat%p, J_MAT_MULTIWIRE_MULTIPOLAR_EXPANSION)
         hasRadius = &
            this%existsAt(mat%p, J_MAT_WIRE_RADIUS) .and. &
            this%getRealAt(mat%p, J_MAT_WIRE_RADIUS, default=0.0_RKIND) /= 0.0_RKIND

         if (.not. hasRadius) then
            if ((areFixedInCell .and. areMultipolarInCell) .or. &
               (.not. areFixedInCell .and. .not. areMultipolarInCell) ) then
               call log_msg(LOG_ERROR, 'SMBJSON', &
                  "Unshielded multiwires in cell properties must be defined by fixed OR multipolarExpansions, but not both.")
            end if
         end if

         if (areFixedInCell) then
            res%cell_inductance_per_meter = this%getMatrixAt(mat%p, J_MAT_MULTIWIRE_INDUCTANCE,found)
            res%cell_capacitance_per_meter = this%getMatrixAt(mat%p, J_MAT_MULTIWIRE_CAPACITANCE,found)
            allocate(res%multipolar_expansion(0))
         else if (areMultipolarInCell) then
            res%cell_inductance_per_meter = null_matrix
            res%cell_capacitance_per_meter = null_matrix

            call this%core%get(mat%p, J_MAT_MULTIWIRE_MULTIPOLAR_EXPANSION, multipolarExpansionPtr)
            allocate(res%multipolar_expansion(1))
            call readMultipolarExpansion(multipolarExpansionPtr, res%multipolar_expansion(1))
         else if (hasRadius) then
            res%cell_inductance_per_meter = null_matrix
            res%cell_capacitance_per_meter = null_matrix
            allocate(res%multipolar_expansion(0))
            res%radius = this%getRealAt(mat%p, J_MAT_WIRE_RADIUS, default=0.0_RKIND)
         end if

         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE)) then
            m = this%dimensionAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE)
            if (m == 0) then
               allocate(r(1))
               r(1) = this%getRealAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE,found)
            else
               r = this%getRealsAt(mat%p, J_MAT_MULTIWIRE_RESISTANCE,found)
            end if
            res%resistance_per_meter = vectorToDiagonalMatrix(r)
         else
            res%resistance_per_meter = null_matrix
         end if

         if (this%existsAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE)) then
            m = this%dimensionAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE)
            if (m == 0) then
               allocate(c(1))
               c(1) = this%getRealAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE,found)
            else
               c = this%getRealsAt(mat%p, J_MAT_MULTIWIRE_CONDUCTANCE,found)
            end if
            res%conductance_per_meter = vectorToDiagonalMatrix(c)
         else
            res%conductance_per_meter = null_matrix
         end if

      end subroutine

      subroutine readMultipolarExpansion(multipolarExpansionPtr, res)
         type(json_value), pointer, intent(in) :: multipolarExpansionPtr
         type(multipolar_expansion_t), intent(out) :: res
         type(json_value), pointer :: jvPtr
         logical :: found

         call this%core%get(multipolarExpansionPtr, J_MAT_MULTIWIRE_ME_INNER_REGION_BOX, jvPtr, found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading multipolar expansion: innerRegionBox label not found")
         end if   
         res%inner_region = readInnnerRegionBox(jvPtr)

         call this%core%get(multipolarExpansionPtr, J_MAT_MULTIWIRE_ME_ELECTRIC, jvPtr, found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading multipolar expansion electric reconstruction not found")
         end if
         call readFieldReconstruction(jvPtr, res%electric)

         call this%core%get(multipolarExpansionPtr, J_MAT_MULTIWIRE_ME_MAGNETIC, jvPtr, found)
         if (.not. found) then
            call log_msg(LOG_ERROR, 'SMBJSON', "Error reading multipolar expansion magnetic reconstruction not found")
         end if
         call readFieldReconstruction(jvPtr, res%magnetic)
      end subroutine

      function readInnnerRegionBox(ptr) result(inner_region)
         type(json_value), pointer, intent(in) :: ptr
         type(box_2d_t) :: inner_region
         inner_region%minBound = this%getRealsAt(ptr, J_MAT_MULTIWIRE_ME_INNER_REGION_BOX_MIN)
         inner_region%maxBound = this%getRealsAt(ptr, J_MAT_MULTIWIRE_ME_INNER_REGION_BOX_MAX)
      end function

      subroutine readFieldReconstruction(ptr, res)
         type(json_value), pointer, intent(in) :: ptr
         type(field_reconstruction_t), dimension(:), allocatable, intent(out) :: res
         real, dimension(:), allocatable :: auxAB
         type(json_value), pointer :: frPtr
         type(json_value), pointer :: absPtr
         type(json_value), pointer :: abPtr

         integer :: i, j
         logical :: found

         allocate(res(this%core%count(ptr)))
         do j = 1, size(res)
            call this%core%get_child(ptr, j, frPtr)

            res(j)%inner_region_average_potential = this%getRealAt(frPtr, J_MAT_MULTIWIRE_MEFR_INNER_REGION_AVERAGE_POTENTIAL)
            res(j)%expansion_center = this%getRealsAt(frPtr, J_MAT_MULTIWIRE_MEFR_EXPANSION_CENTER)
            res(j)%conductor_potentials = this%getRealsAt(frPtr, J_MAT_MULTIWIRE_MEFR_CONDUCTOR_POTENTIALS)

            call this%core%get(frPtr, J_MAT_MULTIWIRE_MEFR_AB, absPtr, found)
            if (.not. found) then
               call log_msg(LOG_ERROR, 'SMBJSON', "Error reading multipolar expansion: ab label not found")
            end if
            allocate(res(j)%ab(this%core%count(absPtr)))
            do i = 1, size(res(j)%ab)
               call this%core%get_child(absPtr, i, abPtr)
               call this%core%get(abPtr, '(1)', res(j)%ab(i)%a)
               call this%core%get(abPtr, '(2)', res(j)%ab(i)%b)
            end do
         end do

      end subroutine

      function buildSegments(j_cable, despl) result(res)
         type(materialAssociation_t), intent(in) :: j_cable
         type(Desplazamiento_t), intent(in) :: despl
         type(segment_t), dimension(:), allocatable :: res

         integer, dimension(:), allocatable :: elemIds
         type(linel_t), dimension(:), allocatable :: linels
         type(coordinate_t) :: coord
         integer :: i,j, prevOr
         type(polyline_t) :: temp
         elemIds = j_cable%elementIds
         temp = this%mesh%getPolyline(elemIds(1))
         linels = this%mesh%polylineToLinels(temp)
         prevOr = 0
         allocate(res(size(linels)))
         do i = 1, size(linels)
            res(i)%x = linels(i)%cell(1)
            res(i)%y = linels(i)%cell(2)
            res(i)%z = linels(i)%cell(3)
            res(i)%orientation = linels(i)%orientation
            if (prevOr == abs(res(i)%orientation)) then
               res(i)%dualBox = res(i-1)%dualBox
               res(i)%d1 = res(i-1)%d1
               res(i)%d2 = res(i-1)%d2
            else
               select case(abs(res(i)%orientation))
               case(DIR_X)
                  res(i)%dualBox = getdualBoxYZ(res(i), despl)
                  res(i)%d1 = despl%desY(res(i)%y-1)
                  res(i)%d2 = despl%desZ(res(i)%z-1)
               case(DIR_Y)
                  res(i)%dualBox = getdualBoxZX(res(i), despl)
                  res(i)%d1 = despl%desZ(res(i)%z-1)
                  res(i)%d2 = despl%desX(res(i)%x-1)
               case(DIR_Z)
                  res(i)%dualBox = getdualBoxXY(res(i), despl)
                  res(i)%d1 = despl%desX(res(i)%x-1)
                  res(i)%d2 = despl%desY(res(i)%y-1)

               end select
            end if
            prevOr = abs(res(i)%orientation)
         end do
      end function

      pure integer function clip(i, lo, hi)
         integer, intent(in) :: i, lo, hi
         clip = max(lo, min(i, hi))
      end function clip

      function getdualBoxYZ(segment, despl) result (res)
         type(Desplazamiento_t), intent(in) :: despl
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: y0, y1, z0, z1

         y0 = clip(segment%y-1, 0, size(despl%desY)-1)
         y1 = clip(segment%y,   0, size(despl%desY)-1)
         z0 = clip(segment%z-1, 0, size(despl%desZ)-1)
         z1 = clip(segment%z,   0, size(despl%desZ)-1)

         res%minBound = [-0.5 * despl%desY(y0), -0.5 * despl%desZ(z0)]
         res%maxBound = [ 0.5 * despl%desY(y1),  0.5 * despl%desZ(z1)]
      end function

      function getdualBoxXY(segment, despl) result (res)
         type(Desplazamiento_t), intent(in) :: despl
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: x0, x1, y0, y1

         x0 = clip(segment%x-1, 0, size(despl%desX)-1)
         x1 = clip(segment%x,   0, size(despl%desX)-1)
         y0 = clip(segment%y-1, 0, size(despl%desY)-1)
         y1 = clip(segment%y,   0, size(despl%desY)-1)

         res%minBound = [-0.5 * despl%desX(x0), -0.5 * despl%desY(y0)]
         res%maxBound = [ 0.5 * despl%desX(x1),  0.5 * despl%desY(y1)]
      end function

      function getdualBoxZX(segment, despl) result (res)
         type(Desplazamiento_t), intent(in) :: despl
         type(segment_t), intent(in) :: segment
         type(box_2d_t) :: res
         integer :: z0, z1, x0, x1

         z0 = clip(segment%z-1, 0, size(despl%desZ)-1)
         z1 = clip(segment%z,   0, size(despl%desZ)-1)
         x0 = clip(segment%x-1, 0, size(despl%desX)-1)
         x1 = clip(segment%x,   0, size(despl%desX)-1)

         res%minBound = [-0.5 * despl%desZ(z0), -0.5 * despl%desX(x0)]
         res%maxBound = [ 0.5 * despl%desZ(z1),  0.5 * despl%desX(x1)]
      end function

      function buildStepSize(segments, despl) result(res)
         type(segment_t), dimension(:), allocatable :: segments
         type(Desplazamiento_t), intent(in) :: despl
         real(kind=rkind), allocatable, dimension(:) :: res
         integer :: i, or
         allocate(res(size(segments)))
         do i = 1, size(segments)
            or = abs(segments(i)%orientation)
            select case(or)
            case(DIR_X)
               res(i) = despl%desX(segments(i)%x)
            case(DIR_Y)
               res(i) = despl%desY(segments(i)%y)
            case(DIR_Z)
               res(i) = despl%desZ(segments(i)%z)
            end select
         end do
      end function

      function readTransferImpedance(z) result(res)
         type(json_value), pointer :: z
         type(transfer_impedance_per_meter_t) :: res
         character(len=:), allocatable :: direction
         if (this%existsAt(z, J_MAT_TRANSFER_IMPEDANCE_RESISTANCE)) then
            res%resistive_term = this%getRealAt(z,J_MAT_TRANSFER_IMPEDANCE_RESISTANCE)
         end if

         if (this%existsAt(z, J_MAT_TRANSFER_IMPEDANCE_INDUCTANCE)) then
            res%inductive_term = this%getRealAt(z,J_MAT_TRANSFER_IMPEDANCE_INDUCTANCE)
         end if

         if (this%existsAt(z, J_MAT_TRANSFER_IMPEDANCE_DIRECTION)) then
            direction = trim(adjustl(this%getStrAt(z,J_MAT_TRANSFER_IMPEDANCE_DIRECTION)))
         else
            call log_msg(LOG_ERROR, 'SMBJSON', 'Error reading material: direction of transferImpedancePerMeter missing')
         end if

         if (direction == "inwards") then
            res%direction = TRANSFER_IMPEDANCE_DIRECTION_INWARDS
         else if (direction == "outwards") then
            res%direction = TRANSFER_IMPEDANCE_DIRECTION_OUTWARDS
         else if (direction == "both") then
            res%direction = TRANSFER_IMPEDANCE_DIRECTION_BOTH
         end if

         block
            type(json_value), pointer :: poles, residues, p, r
            integer :: i, n
            real :: read_value
            if (this%existsAt(z, J_MAT_TRANSFER_IMPEDANCE_POLES)) then
               n = this%getIntAt(z, J_MAT_TRANSFER_IMPEDANCE_NUMBER_POLES)
               allocate(res%poles(n),res%residues(n))
               call this%core%get(z, J_MAT_TRANSFER_IMPEDANCE_POLES, poles)
               call this%core%get(z, J_MAT_TRANSFER_IMPEDANCE_RESIDUES, residues)
               do i = 1, n
                  call this%core%get_child(poles, i, p)
                  call this%core%get(p, '(1)', read_value)
                  res%poles(i)%re = read_value
                  call this%core%get(p, '(2)', read_value)
                  res%poles(i)%im = read_value

                  call this%core%get_child(residues, i, r)
                  call this%core%get(r, '(1)', read_value)
                  res%residues(i)%re = read_value
                  call this%core%get(r, '(2)', read_value)
                  res%residues(i)%im = read_value
               end do
            else
               allocate(res%poles(0),res%residues(0))
            end if

         end block
      end function

      function noTransferImpedance() result(res)
         type(transfer_impedance_per_meter_t) :: res
         character(len=:), allocatable :: direction
         allocate(res%poles(0), res%residues(0))
      end function


      function assignDisplacement(desp, axis) result (res)
         type(Desplazamiento_t), intent(in) :: desp
         integer, intent(in) :: axis
         real, dimension(:), allocatable :: res

         if (axis == 1) then
            allocate(res(size(desp%desX)))
            res = desp%desX
         else if (axis == 2) then
            allocate(res(size(desp%desY)))
            res = desp%desY
         else if (axis == 3) then
            allocate(res(size(desp%desZ)))
            res = desp%desZ
         end if
      end function

      function findOrientation(coordDiference) result(res)
         type(coordinate_t), intent(in) :: coordDiference
         integer :: res
         integer :: i
         do i = 1, 3
            if (coordDiference%position(i) /= 0) then
               res = coordDiference%position(i)/abs(coordDiference%position(i))
            end if
         end do
      end function


      function findDirection(coordDiference) result(res)
         type(coordinate_t), intent(in) :: coordDiference
         integer :: res
         integer :: i
         do i = 1, 3
            if (coordDiference%position(i) /= 0) res = i
         end do
      end function


   end function
#endif

   subroutine handleFoundAndDefault(path, found, defaultPresent)
      character(len=*), intent(in) :: path
      logical, intent(in) :: found
      logical, intent(in) :: defaultPresent
      character(len=BUFSIZE) :: errorMsg
      if (.not. found .and. .not. defaultPresent) then
         write(errorMsg,*) 'ERROR expecting a value at: '//path 
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
      end if
   end subroutine

   function getLogicalAt(this, place, path, found, default) result(res)
      logical :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      logical, optional :: default
      logical :: localFound

      call this%core%get(place, path, res, localFound, default)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, present(default))
      end if
   end function


   function getIntAt(this, place, path, found, default) result(res)
      integer :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      integer, optional :: default
      logical :: localFound

      call this%core%get(place, path, res, localFound, default)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, present(default))
      end if
   end function

   function getIntsAt(this, place, path, found) result(res)
      integer, dimension(:), allocatable :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      logical :: localFound

      call this%core%get(place, path, res, localFound)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, .false.)
      end if
   end function

   function getRealAt(this, place, path, found, default) result(res)
      real(kind=RKIND) :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      real(kind=RKIND), optional :: default
      logical :: localFound

      call this%core%get(place, path, res, localFound, default)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, present(default))
      end if
   end function

   function getRealsAt(this, place, path, found) result(res)
      real(kind=RKIND), dimension(:), allocatable :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      logical :: localFound

      call this%core%get(place, path, res, localfound)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, .false.)
      end if
   end function

   function getMatrixAt(this, place, path, found) result(res)
      real(kind=RKIND), dimension(:,:), allocatable :: res
      class(parser_t) :: this
      type(json_value), pointer :: place, matrix, row
      character(len=*) :: path
      logical, intent(out), optional :: found
      integer :: i, vartype, nr
      real(kind=RKIND), dimension(:), allocatable :: res_row
      logical :: localFound

      call this%core%get(place, path,  matrix, localfound)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, .false.)
      end if
      call this%core%info(matrix, vartype, nr)
      allocate(res(nr,nr))

      do i = 1, nr
         call this%core%get_child(matrix, i, row)
         call this%core%get(row, res_row)
         res(i,:) = res_row
      end do
      ! need to check if not found
   end function


   function getStrAt(this, place, path, found, default) result(res)
      character(len=:), allocatable :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      logical, intent(out), optional :: found
      character(len=*), optional :: default
      logical :: localFound

      call this%core%get(place, path, res, localFound, default)
      if (present(found)) then
         found = localFound
      else
         call handleFoundAndDefault(path, localFound, present(default))
      end if
   end function

   function existsAt(this, place, path) result(res)
      logical :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      call this%core%info(place, path, found=res)
   end function

   function dimensionAt(this, place, path) result(res)
      integer :: res
      class(parser_t) :: this
      type(json_value), pointer :: place
      character(len=*) :: path
      call this%core%info(place, path, n_children=res)
   end function

   function jsonValueFilterByKeyValues(this, srcs, key, values) result (res)
      class(parser_t) :: this
      type(json_value_ptr_t), dimension(:), allocatable :: res
      type(json_value), pointer :: srcs

      character(kind=JSON_CK, len=*) :: key
      character(kind=JSON_CK, len=*), dimension(:) :: values

      type(json_value_ptr_t), dimension(:), allocatable :: foundEntries
      integer :: i, lastEntry, nEntries

      allocate(res(0))
      do i = 1, size(values)
         foundEntries = this%jsonValueFilterByKeyValue(srcs, key, values(i))
         if (size(foundEntries) /= 0) then
            res = [res, foundEntries]
         end if
      end do
   end function

   function jsonValueFilterByKeyValue(this, place, key, scalarValue) result (res)
      class(parser_t) :: this
      type(json_value_ptr_t), allocatable :: res(:)
      character(kind=JSON_CK, len=*) :: key, scalarValue
      type(json_value), pointer :: place, src
      character(kind=JSON_CK, len=:), allocatable :: typeStr
      integer :: i, j, n
      logical :: found
      character(len=BUFSIZE) :: errorMsg

      ! Precounting.
      n = 0
      do i = 1, this%core%count(place)
         call this%core%get_child(place, i, src)
         typeStr = this%getStrAt(src, key, found)
         call this%core%get(src, key, typeStr, found)
         if(.not. found) then
            write(errorMsg, *) "Key: ", key, " not found while doing value filter."
            call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         end if
         if(found .and. typeStr == trim(scalarValue)) then
            n = n + 1
         end if
      end do

      allocate(res(n))
      j = 1
      do i = 1, this%core%count(place)
         call this%core%get_child(place, i, src)
         typeStr = this%getStrAt(src, key, found)
         if(found .and. typeStr == scalarValue) then
            res(j)%p => src
            j = j + 1
         end if
      end do
   end function

   function getSingleVolumeInElementsIds(this, pw) result (res)
      class(parser_t) :: this
      type(json_value), pointer :: pw
      type(cell_region_t) :: cellRegion
      integer, dimension(:), allocatable :: elemIds
      type(cell_interval_t), dimension(:), allocatable :: res
      logical :: found
      character(len=BUFSIZE) :: errorMsg

      elemIds = this%getIntsAt(pw, J_ELEMENTIDS, found=found)
      if (.not. found) then
         call log_msg(LOG_ERROR, 'SMBJSON', "Error reading single volume elementIds label not found.")
         allocate(res(0))
         return
      end if
      if (size(elemIds) == 0) then
         call log_msg(LOG_ERROR, 'SMBJSON', "Entity elementIds must not be empty.")
         allocate(res(0))
         return
      end if
      if (size(elemIds) /= 1) then
         call log_msg(LOG_ERROR, 'SMBJSON', "Entity must contain a single elementId.")
         allocate(res(0))
         return
      end if
      cellRegion = this%mesh%getCellRegion(elemIds(1), found)
      if (.not. found) then
         write(errorMsg, *) "Entity elementId ", elemIds(1), " not found."
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         allocate(res(0))
         return
      end if
      res = cellRegion%getIntervalsOfType(CELL_TYPE_VOXEL)
      if (size(res) /= 1) then
         write(errorMsg, *) "Entity must contain a single cell region defining a volume."
         call log_msg(LOG_ERROR, 'SMBJSON', errorMsg)
         allocate(res(0))
         return
      end if
   end function

#endif
end module

