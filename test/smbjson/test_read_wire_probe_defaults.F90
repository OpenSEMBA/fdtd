integer function test_read_wire_probe_defaults() bind (C) result(err)
   use smbjson_m
   use smbjson_testingTools_m

   implicit none

   character(len=*),parameter :: filename = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'wireProbeDefaults.fdtd.json'
   character(len=*),parameter :: hollandFilename = &
      PATH_TO_TEST_DATA//INPUT_EXAMPLES//'wireProbeDefaults_hollandFlavor.fdtd.json'
   type(Parseador_t) :: problem
   type(parser_t) :: parser
   integer :: i, found
   err = 0

   ! A wire probe which does not specify a "field" entry must default to current.
   ! With the default mtln flavor it is an MTLN probe.
   ! OFF builds cannot read mtln inputs (deprecated, unsupported: #552).
#ifdef CompileWithMTLN
   found = 0
   parser = parser_t(filename)
   problem = parser%readProblemDescription()
   call buildParsedMTLN(problem)
   do i = 1, size(problem%mtln%probes)
      if (problem%mtln%probes(i)%probe_name == "no_field_probe") then
         found = found + 1
         call expect_eq_int(err, PROBE_TYPE_CURRENT, problem%mtln%probes(i)%probe_type)
      end if
   end do
   call expect_eq_int(err, 1, found)
#endif

   ! With the holland flavor it is a classic wire probe.
   found = 0
   parser = parser_t(hollandFilename)
   problem = parser%readProblemDescription()
   do i = 1, size(problem%Sonda%collection)
      if (problem%Sonda%collection(i)%outputrequest == "no_field_probe") then
         found = found + 1
         call expect_eq_int(err, NP_COR_WIRECURRENT, problem%Sonda%collection(i)%cordinates(1)%Or)
      end if
   end do
   call expect_eq_int(err, 1, found)

end function
