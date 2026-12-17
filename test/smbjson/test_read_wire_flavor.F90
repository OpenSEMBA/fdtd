! Tests of general.wireFlavor: the default, and the features that only MTLN can model.
! An unknown flavor stops the run with LOG_FATAL, so it is tested end to end, not here.

module wire_flavor_tests_m
   implicit none
contains
   ! Parses one input example and tells whether the parser reported an error.
   logical function reports_error(inputName) result(res)
      use smbjson_m
      use smbjson_testingTools_m
      use NFDETypes_m
      use Report_m, only: isFatalError, resetFatalError

      character(len=*), intent(in) :: inputName
      type(Parseador_t) :: pr
      type(parser_t) :: parser

      call resetFatalError()
      parser = parser_t(PATH_TO_TEST_DATA//INPUT_EXAMPLES//inputName)
      pr = parser%readProblemDescription()
      res = isFatalError()
      call resetFatalError()
   end function
end module

integer function test_read_wire_flavor_default() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use NFDETypes_m

   implicit none

   character(len=*), parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'holland1981.fdtd.json'
   type(Parseador_t) :: pr
   type(parser_t) :: parser
   err = 0

   parser = parser_t(FILENAME)
   pr = parser%readProblemDescription()

   if (trim(pr%general%wireFlavor) /= 'mtln') &
      call testFails(err, 'general.wireFlavor should default to mtln')
   if (pr%tWires%n_tw /= 0) &
      call testFails(err, 'the mtln flavor should not read classic thin wires')
end function

integer function test_read_wire_flavor_holland_valid() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (reports_error('wireFlavor_holland_valid.fdtd.json')) &
      call testFails(err, 'a plain Holland wire case should be accepted')
end function

integer function test_read_wire_flavor_holland_rejects_mtln_problem() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('wireFlavor_holland_mtlnProblem.fdtd.json')) &
      call testFails(err, 'mtlnProblem with the holland flavor should be reported')
end function

integer function test_read_wire_flavor_holland_rejects_shielded_multiwire() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('wireFlavor_holland_shieldedMultiwire.fdtd.json')) &
      call testFails(err, 'a shieldedMultiwire material with the holland flavor should be reported')
end function

integer function test_read_wire_flavor_holland_rejects_circuit_terminal() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('wireFlavor_holland_circuitTerminal.fdtd.json')) &
      call testFails(err, 'a circuit termination with the holland flavor should be reported')
end function

integer function test_read_wire_flavor_holland_rejects_connector() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('wireFlavor_holland_connectorTransferImpedances.fdtd.json')) &
      call testFails(err, 'a connector with transferImpedancesPerMeter with the holland flavor should be reported')
end function

integer function test_read_wire_flavor_holland_rejects_transfer_impedance() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('wireFlavor_holland_transferImpedancePerMeter.fdtd.json')) &
      call testFails(err, 'a transferImpedancePerMeter with the holland flavor should be reported')
end function
