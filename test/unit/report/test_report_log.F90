! Unit tests for the leveled log API in Report_m

integer function test_log_line_format() bind(C, name="test_log_line_format") result(status)
    use Report_m
    implicit none

    status = 0
    call set_log_step(-1_4)
    call expect_line(log_line(LOG_WARN, '', 'plain message'), 'WARN: plain message')
    call expect_line(log_line(LOG_INFO, 'MTLN', 'with origin'), '[MTLN] INFO: with origin')

    call set_log_step(42_4)
    call expect_line(log_line(LOG_ERROR, 'WIRES', 'in loop'), '[n=42] [WIRES] ERROR: in loop')
    call expect_line(log_line(LOG_WARN, '', 'no origin'), '[n=42] WARN: no origin')
    call set_log_step(-1_4)

contains

    subroutine expect_line(actual, expected)
        character(len=*), intent(in) :: actual, expected
        if (trim(actual) /= expected) then
            print *, 'test_log_line_format FAILED: got "', trim(actual), '" expected "', expected, '"'
            status = 1
        end if
    end subroutine expect_line

end function test_log_line_format

integer function test_log_msg_sets_fatal_error() bind(C, name="test_log_msg_sets_fatal_error") result(status)
    use Report_m
    implicit none

    status = 0
    call resetFatalError()
    call log_msg(LOG_INFO, 'TEST', 'info does not flag')
    call log_msg(LOG_WARN, 'TEST', 'warning does not flag')
    if (isFatalError()) then
        print *, 'test_log_msg_sets_fatal_error FAILED: INFO/WARN flagged a fatal error'
        status = 1
    end if

    call log_msg(LOG_ERROR, 'TEST', 'error flags')
    if (.not. isFatalError()) then
        print *, 'test_log_msg_sets_fatal_error FAILED: ERROR did not flag a fatal error'
        status = 1
    end if
    call resetFatalError()
end function test_log_msg_sets_fatal_error

! print11 and write_report_line reach the report file opened through Report_m.
integer function test_print11_writes_report() bind(C, name="test_print11_writes_report") result(status)
    use Report_m
#ifdef CompileWithMPI
    use mpi
#endif
    implicit none

    character(len=64) :: reportPath
    character(len=256) :: line
    integer :: reportUnit, ios, rank

    status = 0
    ! One file per rank: fdtd_tests may run under mpirun in a shared folder.
    rank = 0
#ifdef CompileWithMPI
    call MPI_Comm_rank(MPI_COMM_WORLD, rank, ios)
#endif
    write(reportPath, '(a,i0,a)') 'test_print11_writes_report_', rank, '_Report.txt'
    call open_report_file(trim(reportPath), .false., ios)
    if (ios /= 0 .or. .not. report_file_is_open()) then
        print *, 'test_print11_writes_report FAILED: report file not opened'
        status = 1
        return
    end if
    call OffPrint
    call print11(0, '   from print11')
    call print11(1, 'not from rank 1')
    call write_report_line('  report only line')
    call close_report_file()

    open(newunit=reportUnit, file=trim(reportPath), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, 'test_print11_writes_report FAILED: report file missing'
        status = 1
        return
    end if
    read(reportUnit, '(a)', iostat=ios) line
    if (ios /= 0 .or. trim(line) /= 'from print11') status = 1
    read(reportUnit, '(a)', iostat=ios) line
    if (ios /= 0 .or. trim(line) /= 'report only line') status = 1
    read(reportUnit, '(a)', iostat=ios) line
    if (ios == 0) status = 1
    close(reportUnit, status='delete')
    if (status /= 0) print *, 'test_print11_writes_report FAILED: unexpected report content'
end function test_print11_writes_report
