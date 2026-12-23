integer function test_parser_ctor() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'planewave.fdtd.json'
   type(parser_t) :: parser

   parser = parser_t(filename)
   if (parser%isInitialized) then
      err = 0
   else
      err = 1
   end if
end function

integer function test_parser_tools_interval_to_coords() result(err)
   use parser_tools_m
   use smbjson_testingTools_m

   implicit none

   type(cell_interval_t) :: interval
   type(coords_t), dimension(:), allocatable :: cs
   err = 0

   ! +Y oriented linel interval.
   interval = cell_interval_t( &
      startNode=cell_t([10, 0, 10]), endNode=cell_t([10, 5, 10]))
   cs = cellIntervalsToCoords([interval])

   call expect_eq_int(err,  1, size(cs))
   call expect_eq_int(err, 10, cs(1)%Xi)
   call expect_eq_int(err, 10, cs(1)%Xe)
   call expect_eq_int(err,  0, cs(1)%Yi)
   call expect_eq_int(err,  4, cs(1)%Ye)
   call expect_eq_int(err, 10, cs(1)%Zi)
   call expect_eq_int(err, 10, cs(1)%Ze)
   call expect_eq_int(err, +IEY, cs(1)%Or)

   ! -Z oriented linel interval.
   interval = cell_interval_t( &
      startNode=cell_t([10, 10, 5]), endNode=cell_t([10, 10, -1]))
   cs = cellIntervalsToCoords([interval])

   call expect_eq_int(err,  1, size(cs))
   call expect_eq_int(err, 10, cs(1)%Xi)
   call expect_eq_int(err, 10, cs(1)%Xe)
   call expect_eq_int(err, 10, cs(1)%Yi)
   call expect_eq_int(err, 10, cs(1)%Ye)
   call expect_eq_int(err,  0, cs(1)%Zi)
   call expect_eq_int(err,  4, cs(1)%Ze)
   call expect_eq_int(err, -IEZ, cs(1)%Or)

   ! +Y oriented surfel interval.
   interval = cell_interval_t( &
      startNode=cell_t([ 9,  2,  9]), endNode=cell_t([11,  2, 11]) )
   cs = cellIntervalsToCoords([interval])
   call expect_eq_int(err,  1, size(cs))
   call expect_eq_int(err,  9, cs(1)%Xi)
   call expect_eq_int(err, 10, cs(1)%Xe)
   call expect_eq_int(err,  2, cs(1)%Yi)
   call expect_eq_int(err,  2, cs(1)%Ye)
   call expect_eq_int(err,  9, cs(1)%Zi)
   call expect_eq_int(err, 10, cs(1)%Ze)
   call expect_eq_int(err, +IEY, cs(1)%Or)


end function

integer function test_parser_read_mesh() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'mtln.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh
   logical :: found
   type(coordinate_t) :: expected, obtained

   err = 0

   parser = parser_t(filename)
   mesh = parser%readMesh()

   ! call mesh%printCoordHashInfo() !! For debugging only
   expected%position = [10,0,1]

   obtained = mesh%getCoordinate(59, found)
   if (.not. found) err = err + 1
   if (any(obtained%position /= expected%position)) err = err + 1

   obtained = mesh%getCoordinate(64, found)
   if (.not. found) err = err + 1
   if (any(obtained%position /= expected%position)) err = err + 1

   obtained = mesh%getCoordinate(61, found)
   if (.not. found) err = err + 1
   if (any(obtained%position /= expected%position)) err = err + 1


end function

integer function test_parser_tools_get_children() bind(C) result(err)
   use parser_tools_m, only: json_value_ptr_t, getChildren
   use smbjson_testingTools_m
   use json_module

   implicit none

   type(json_core) :: core
   type(json_value), pointer :: root, emptyArray, numbers
   type(json_value_ptr_t), dimension(:), allocatable :: children
   integer :: i, number

   err = 0
   call core%deserialize(root, '{"empty": [], "numbers": [10, 20, 30, 40, 50]}')
   if (core%failed()) then
      call testFails(err, 'Could not deserialize the test JSON')
      return
   end if

   call core%get(root, 'empty', emptyArray)
   children = getChildren(core, emptyArray)
   call expect_eq_int(err, 0, size(children), 'Empty array must have no children')

   call core%get(root, 'numbers', numbers)
   children = getChildren(core, numbers)
   call expect_eq_int(err, 5, size(children), 'Wrong number of children')
   do i = 1, size(children)
      call core%get(children(i)%p, number)
      call expect_eq_int(err, 10*i, number, 'Children must keep their order')
   end do

   call core%destroy(root)
end function

integer function test_parser_read_mesh_many_intervals() bind(C) result(err)
   ! A single cell element with many intervals, as produced for large surfaces.
   ! Reading it used to cost O(n**2) because each interval was fetched by index
   ! from a json-fortran linked list.
   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*), parameter :: FILENAME = 'test_parser_read_mesh_many_intervals.fdtd.json'
   integer, parameter :: NUMBER_OF_INTERVALS = 100000
   type(parser_t) :: parser
   type(mesh_t) :: mesh
   type(cell_region_t) :: cellRegion
   logical :: found
   integer :: fileUnit, i
   character(len=64) :: line

   err = 0

   open(newunit=fileUnit, file=FILENAME, status='replace', action='write')
   write(fileUnit, '(a)') '{"mesh": {"elements": [{"id": 1, "type": "cell", "intervals": ['
   do i = 1, NUMBER_OF_INTERVALS
      write(line, '(a,i0,a,i0,a)') '[[', i, ', 0, 0], [', i + 1, ', 1, 0]]'
      if (i < NUMBER_OF_INTERVALS) line = trim(line)//','
      write(fileUnit, '(a)') trim(line)
   end do
   write(fileUnit, '(a)') ']}]}}'
   close(fileUnit)

   parser = parser_t(FILENAME)
   mesh = parser%readMesh()

   open(newunit=fileUnit, file=FILENAME, status='old')
   close(fileUnit, status='delete')

   cellRegion = mesh%getCellRegion(1, found)
   if (.not. found) then
      call testFails(err, 'Cell element 1 not found')
      return
   end if
   call expect_eq_int(err, NUMBER_OF_INTERVALS, size(cellRegion%intervals), 'Wrong number of intervals')
   do i = 1, NUMBER_OF_INTERVALS, NUMBER_OF_INTERVALS/10
      call expect_eq_int(err, i, cellRegion%intervals(i)%startNode%cell(1), 'Intervals must keep their order')
   end do
   call expect_eq_int(err, NUMBER_OF_INTERVALS + 1, &
      cellRegion%intervals(NUMBER_OF_INTERVALS)%endNode%cell(1), 'Wrong last interval')
end function

integer function test_parser_read_conformal_volume() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m
   
   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh
   type(Parseador_t) :: problem
   logical :: found
   type(conformal_region_t), dimension(:), allocatable :: conformal_regions
   type(cell_region_t), dimension(:), allocatable :: cell_regions
   real, dimension(3) :: expected

   err = 0

   parser = parser_t(filename)
   mesh = parser%readMesh()
   conformal_regions = mesh%getConformalRegions([5])
   if (size(conformal_regions) /= 1) err = err + 1
   if (size(conformal_regions(1)%triangles) /= 24) err = err + 1
   expected = [0.0, 0.0, 4.25]
   if (any(conformal_regions(1)%triangles(1)%vertices(1)%position /= expected)) err = err + 1
   cell_regions = mesh%getCellRegions([5])
   if (size(cell_regions(1)%intervals) /= 1) err = err + 1

   problem = parser%readProblemDescription()
   if (.not. associated(problem%conformalRegs%volumes)) err = err + 1
   if (size(problem%conformalRegs%volumes) /= 1) err = err + 1
end function

integer function test_parser_read_conformal_local_coordinates() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_local_coordinates.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh
   type(conformal_region_t), dimension(:), allocatable :: conformal_regions
   real, dimension(3) :: expected

   err = 0

   parser = parser_t(filename)
   mesh = parser%readMesh()
   conformal_regions = mesh%getConformalRegions([10, 11])
   if (size(conformal_regions) /= 2) err = err + 1
   if (size(conformal_regions(1)%triangles) /= 1) err = err + 1
   if (size(conformal_regions(2)%triangles) /= 1) err = err + 1

   expected = [1.0, 1.0, 1.0]
   if (any(conformal_regions(1)%triangles(1)%vertices(1)%position /= expected)) err = err + 1
   expected = [3.0, 3.0, 2.0]
   if (any(conformal_regions(2)%triangles(1)%vertices(1)%position /= expected)) err = err + 1
end function

integer function test_parser_reject_conformal_missing_coordinates() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m
   use Report_m, only: isFatalError, resetFatalError

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_missing_coordinates.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh

   err = 0
   call resetFatalError()
   parser = parser_t(filename)
   mesh = parser%readMesh()
   if (.not. isFatalError()) err = err + 1
   call resetFatalError()
end function

integer function test_parser_reject_conformal_unknown_coordinate() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m
   use Report_m, only: isFatalError, resetFatalError

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_unknown_coordinate.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh

   err = 0
   call resetFatalError()
   parser = parser_t(filename)
   mesh = parser%readMesh()
   if (.not. isFatalError()) err = err + 1
   call resetFatalError()
end function

integer function test_parser_reject_conformal_duplicate_coordinate() bind(C) result(err)

   use smbjson_m
   use smbjson_testingTools_m
   use Report_m, only: isFatalError, resetFatalError

   implicit none

   character(len=*),parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_duplicate_coordinates.fdtd.json'
   type(parser_t) :: parser
   type(mesh_t) :: mesh

   err = 0
   call resetFatalError()
   parser = parser_t(filename)
   mesh = parser%readMesh()
   if (.not. isFatalError()) err = err + 1
   call resetFatalError()
end function

integer function test_parser_reject_conformal_nonpec_material() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use Report_m, only: isFatalError, resetFatalError
   implicit none

   type(parser_t) :: parser
   type(Parseador_t) :: problem

   err = 0
   call resetFatalError()
   parser = parser_t(PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_nonpec_material.fdtd.json')
   problem = parser%readProblemDescription()
   if (.not. isFatalError()) err = err + 1
   call resetFatalError()
end function

integer function test_parser_read_conformal_pec_surfaces() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use Report_m, only: isFatalError, resetFatalError
   implicit none

   type(parser_t) :: parser
   type(Parseador_t) :: problem

   err = 0
   call resetFatalError()
   parser = parser_t(PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_two_pec_surfaces.fdtd.json')
   problem = parser%readProblemDescription()
   if (isFatalError()) err = err+1
   if (.not. associated(problem%conformalRegs%surfaces)) then
      err = err+1
      return
   end if
   ! Every surface is validated and kept, not only the first one.
   if (size(problem%conformalRegs%surfaces) /= 2) err = err+1
end function

integer function test_parser_read_conformal_sgbc_material() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use FDETYPES_m, only: EPSILON_VACUUM, MU_VACUUM, RKIND
   use Report_m, only: resetFatalError
   implicit none

   type(parser_t) :: parser
   type(Parseador_t) :: problem

   err = 0
   call resetFatalError()
   parser = parser_t(PATH_TO_TEST_DATA//INPUT_EXAMPLES//'conformal_sgbc_material.fdtd.json')
   problem = parser%readProblemDescription()
   if (.not. associated(problem%conformalRegs%sgbc_surfaces)) then
      err = err+1
      return
   end if
   if (size(problem%conformalRegs%sgbc_surfaces) /= 1) err = err+1
   if (problem%conformalRegs%sgbc_surfaces(1)%sgbc_profile%material_id /= 7) err = err+1
   if (problem%conformalRegs%sgbc_surfaces(1)%sgbc_profile%num_layers /= 2) err = err+1
   if (abs(problem%conformalRegs%sgbc_surfaces(1)%sgbc_profile%thickness(2)-0.002_RKIND) > 1e-7_RKIND) err = err+1
   if (abs(problem%conformalRegs%sgbc_surfaces(1)%sgbc_profile%eps(1)-2.0_RKIND*EPSILON_VACUUM) > &
       1e-5_RKIND*EPSILON_VACUUM) err = err+1
   if (abs(problem%conformalRegs%sgbc_surfaces(1)%sgbc_profile%mu(2)-4.0_RKIND*MU_VACUUM) > &
       1e-5_RKIND*MU_VACUUM) err = err+1
   if (problem%lossyThinSurfs%length /= 0) err = err+1
end function