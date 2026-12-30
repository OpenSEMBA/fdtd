! Tests of general.wireFlavor: the default, the final value passed by the solver, and the
! features that only MTLN can model.
! An unknown flavor stops the run with LOG_FATAL, so it is tested end to end, not here.

module wire_flavor_tests_m
   implicit none
contains
   ! Parses one input example, optionally with a final wire flavor that replaces the
   ! input's, and tells whether the parser reported an error.
   logical function reports_error(inputName, wireFlavor) result(res)
      use smbjson_m
      use smbjson_testingTools_m
      use NFDETypes_m
      use Report_m, only: isFatalError, resetFatalError

      character(len=*), intent(in) :: inputName
      character(len=*), intent(in), optional :: wireFlavor
      type(Parseador_t) :: pr
      type(parser_t) :: parser

      call resetFatalError()
      parser = parser_t(PATH_TO_TEST_DATA//INPUT_EXAMPLES//inputName)
      if (present(wireFlavor)) then
         pr = parser%readProblemDescription(wireFlavor)
      else
         pr = parser%readProblemDescription()
      end if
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

integer function test_read_wire_flavor_argument_replaces_input() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use NFDETypes_m

   implicit none

   character(len=*), parameter :: FILENAME = &
      PATH_TO_TEST_DATA//INPUT_EXAMPLES//'wireFlavor_holland_valid.fdtd.json'
   type(Parseador_t) :: pr
   type(parser_t) :: parser
   err = 0

   parser = parser_t(FILENAME)
   pr = parser%readProblemDescription('transition')

   if (trim(pr%general%wireFlavor) /= 'transition') &
      call testFails(err, 'the wireFlavor argument should replace general.wireFlavor')
   if (pr%tWires%n_tw == 0) &
      call testFails(err, 'a non-MTLN flavor should read classic thin wires')
end function

integer function test_read_wire_flavor_argument_is_validated() bind(C) result(err)
   use smbjson_testingTools_m
   use wire_flavor_tests_m
   implicit none

   err = 0
   if (.not. reports_error('shieldedPair.fdtd.json', 'holland')) &
      call testFails(err, 'a holland final flavor should reject the multiwires of an mtln input')
end function
