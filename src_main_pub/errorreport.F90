! Fortran interface of the solver log. The log itself is semba::report::Logger
! (src_cpp/report), so Fortran and C++ write the same console, report file
! and warnings files; see doc/logging.md.
module Report_m
   use FDETYPES_m
   use iso_c_binding, only: c_char, c_int, c_size_t, c_funptr, c_funloc
   use iso_fortran_env, only: output_unit, error_unit

   implicit none
   private

   type :: time_t
      real(kind = 8) :: segundos
      character(LEN=BUFSIZE) :: hora
      character(LEN=BUFSIZE) :: fecha
   end type

   logical, save :: file10isopen = .false.
   integer(kind=4), save :: logRank = 0

   integer, parameter, public :: LOG_INFO = 1, LOG_WARN = 2, LOG_ERROR = 3, LOG_FATAL = 4

   public CloseReportingFiles, &
   print11,Onprint,Offprint,file10isopen
   public INITWARNINGFILE,CLOSEWARNINGFILE,get_secnds, &
          erasesignalingfiles,openclosedelete,openclose
   public isFatalError, resetFatalError, abort_run
   public log_msg, set_log_step, set_log_rank, log_line
   public open_report_file, close_report_file, flush_report_file, write_report_line, report_file_is_open
   public TRIMNULLCHAR,time_t

   interface
      subroutine semba_log_set_rank(rank, numProcs, comm) bind(c, name="semba_log_set_rank")
         import :: c_int
         integer(c_int), value :: rank, numProcs, comm
      end subroutine semba_log_set_rank

      subroutine semba_log_set_step(step) bind(c, name="semba_log_set_step")
         import :: c_int
         integer(c_int), value :: step
      end subroutine semba_log_set_step

      subroutine semba_log_line(level, origin, originLength, message, messageLength, buffer, bufferLength) &
         bind(c, name="semba_log_line")
         import :: c_int, c_char, c_size_t
         integer(c_int), value :: level
         character(kind=c_char), intent(in) :: origin(*), message(*)
         integer(c_size_t), value :: originLength, messageLength
         character(kind=c_char), intent(out) :: buffer(*)
         integer(c_size_t), value :: bufferLength
      end subroutine semba_log_line

      integer(c_int) function semba_log_message(level, origin, originLength, message, messageLength) &
         bind(c, name="semba_log_message")
         import :: c_int, c_char, c_size_t
         integer(c_int), value :: level
         character(kind=c_char), intent(in) :: origin(*), message(*)
         integer(c_size_t), value :: originLength, messageLength
      end function semba_log_message

      integer(c_int) function semba_log_has_error() bind(c, name="semba_log_has_error")
         import :: c_int
      end function semba_log_has_error

      subroutine semba_log_reset_error() bind(c, name="semba_log_reset_error")
      end subroutine semba_log_reset_error

      subroutine semba_log_set_abort_handler(handler) bind(c, name="semba_log_set_abort_handler")
         import :: c_funptr
         type(c_funptr), value :: handler
      end subroutine semba_log_set_abort_handler

      integer(c_int) function semba_log_open_warnings(root, rootLength, ignoreErrors) &
         bind(c, name="semba_log_open_warnings")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(in) :: root(*)
         integer(c_size_t), value :: rootLength
         integer(c_int), value :: ignoreErrors
      end function semba_log_open_warnings

      integer(c_int) function semba_log_close_warnings(stochasticUndivided, deviationRun, errorsFound) &
         bind(c, name="semba_log_close_warnings")
         import :: c_int
         integer(c_int), value :: stochasticUndivided, deviationRun
         integer(c_int), intent(out) :: errorsFound
      end function semba_log_close_warnings

      subroutine semba_report_set_console(enabled) bind(c, name="semba_report_set_console")
         import :: c_int
         integer(c_int), value :: enabled
      end subroutine semba_report_set_console

      integer(c_int) function semba_report_open(path, pathLength, append) bind(c, name="semba_report_open")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(in) :: path(*)
         integer(c_size_t), value :: pathLength
         integer(c_int), value :: append
      end function semba_report_open

      subroutine semba_report_close() bind(c, name="semba_report_close")
      end subroutine semba_report_close

      subroutine semba_report_flush() bind(c, name="semba_report_flush")
      end subroutine semba_report_flush

      integer(c_int) function semba_report_is_open() bind(c, name="semba_report_is_open")
         import :: c_int
      end function semba_report_is_open

      subroutine semba_report_print_rank(rank, message, messageLength, force) bind(c, name="semba_report_print_rank")
         import :: c_int, c_char, c_size_t
         integer(c_int), value :: rank
         character(kind=c_char), intent(in) :: message(*)
         integer(c_size_t), value :: messageLength
         integer(c_int), value :: force
      end subroutine semba_report_print_rank

      subroutine semba_report_print(message, messageLength, toConsole, toReport) bind(c, name="semba_report_print")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(in) :: message(*)
         integer(c_size_t), value :: messageLength
         integer(c_int), value :: toConsole, toReport
      end subroutine semba_report_print
   end interface

contains

   subroutine OnPrint
      call semba_report_set_console(1_c_int)
   end subroutine

   subroutine OffPrint
      call semba_report_set_console(0_c_int)
   end subroutine

   ! The log writes to the console from C++; Fortran output still buffered
   ! must go out first so that lines keep their order.
   subroutine flush_console()
      flush(output_unit)
      flush(error_unit)
   end subroutine flush_console

   ! Stops every rank. Call it only after a FATAL message has been written;
   ! log_msg(LOG_FATAL, ...) does both.
   subroutine abort_run()
#ifdef CompileWithMPI
      integer(kind=4) :: ierr

      call print11(logRank, 'Trying to kill all MPI processes (may fail!)...', .true.)
      call MPI_Abort(SUBCOMM_MPI, -1, ierr)
      call MPI_FINALIZE(ierr)
#endif
      call CloseReportingFiles
      stop 1
   end subroutine abort_run

   ! Called by C++ code that raises a FATAL message.
   subroutine abort_from_cpp() bind(c)
      call abort_run()
   end subroutine abort_from_cpp

   subroutine CloseReportingFiles
      if (file10isopen) then
         close (10) !energy file
         file10isopen=.false.
      end if
      call close_report_file()
   end subroutine

   subroutine get_secnds(time_out2)
      type(time_t), intent(out) :: time_out2
      integer(kind=8) :: clockCount, clockRate

      ! monotonic clock: callers only use differences of segundos, and wall-clock dates jump at month/DST changes
      call system_clock(clockCount, clockRate)
      time_out2%segundos = real(clockCount, 8) / real(clockRate, 8)
      call date_and_time(date=time_out2%fecha, time=time_out2%hora)
   end subroutine get_secnds

   ! Opens <nInputRoot><layoutnumber+1>_tmpWarnings.txt for this rank.
   subroutine INITWARNINGFILE(layoutnumber,num_procs,nInputRoot,verbosete,ignoreErrors1)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      character(len=*) :: nInputRoot
      logical :: verbosete, ignoreerrors1

      call set_log_rank(layoutnumber, num_procs)
      if (semba_log_open_warnings(nInputRoot, len(nInputRoot, c_size_t), &
                                  merge(1_c_int, 0_c_int, ignoreErrors1)) /= 0) then
         call log_msg(LOG_WARN, 'MAIN', 'Cannot open the warnings file of '//trim(adjustl(nInputRoot)))
      end if
   end subroutine INITWARNINGFILE

   ! Rank 0 merges the warnings files of every rank into <root>_Warnings.txt.
   ! fatalerror_final tells whether an error was logged on any rank and errors
   ! are not ignored; it is left unchanged if no warnings file was open.
   subroutine CLOSEWARNINGFILE(layoutnumber,num_procs,fatalerror_final,stoch_undivided,simu_devia)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      logical :: fatalerror_final, stoch_undivided, simu_devia
      integer(c_int) :: errorsFound

      call set_log_rank(layoutnumber, num_procs)
      call flush_console()
      if (semba_log_close_warnings(merge(1_c_int, 0_c_int, stoch_undivided), &
                                   merge(1_c_int, 0_c_int, simu_devia), errorsFound) /= 0) then
         fatalerror_final = errorsFound /= 0
      end if
   end subroutine

   ! Writes '(rank/nprocs) [n=step] [ORIGIN] LEVEL: message' to the warnings file and stderr.
   ! LOG_FATAL does not return: it also writes to stdout and _Report.txt, then aborts the run.
   subroutine log_msg(level, origin, message)
      integer, intent(in) :: level
      character(len=*), intent(in) :: origin, message

      call flush_console()
      if (semba_log_message(int(level, c_int), origin, len(origin, c_size_t), &
                            message, len(message, c_size_t)) /= 0) then
         call abort_run()
      end if
   end subroutine log_msg

   ! Rank prefix '(rank/nprocs)' of every message; call it as soon as the MPI rank is known.
   subroutine set_log_rank(layoutnumber, num_procs)
      integer(kind=4), intent(in) :: layoutnumber, num_procs
      integer(c_int) :: comm

      logRank = layoutnumber
      comm = 0_c_int
#ifdef CompileWithMPI
      comm = int(SUBCOMM_MPI, c_int)
      if (SUBCOMM_MPI == 0_4) comm = int(MPI_COMM_WORLD, c_int)
#endif
      call semba_log_set_rank(int(layoutnumber, c_int), int(num_procs, c_int), comm)
      call semba_log_set_abort_handler(c_funloc(abort_from_cpp))
   end subroutine set_log_rank

   ! Time step attached to every message; negative values (outside the time loop) are omitted.
   subroutine set_log_step(step)
      integer(kind=4), intent(in) :: step
      call semba_log_set_step(int(step, c_int))
   end subroutine set_log_step

   function log_line(level, origin, message) result(res)
      integer, intent(in) :: level
      character(len=*), intent(in) :: origin, message
      character(len=BUFSIZE) :: res

      call semba_log_line(int(level, c_int), origin, len(origin, c_size_t), message, len(message, c_size_t), &
                          res, len(res, c_size_t))
   end function log_line

   function isFatalError() result(res)
      logical :: res
      res = semba_log_has_error() /= 0
   end function

   subroutine resetFatalError()
      call semba_log_reset_error()
   end subroutine

   ! Opens the report file (_Report.txt) that print11 writes on rank 0,
   ! replacing it unless append is true. ios is 0 on success.
   subroutine open_report_file(path, append, ios)
      character(len=*), intent(in) :: path
      logical, intent(in) :: append
      integer, intent(out), optional :: ios
      integer :: status

      status = int(semba_report_open(path, len(path, c_size_t), merge(1_c_int, 0_c_int, append)))
      if (present(ios)) then
         ios = status
      else if (status /= 0) then
         call log_msg(LOG_WARN, 'MAIN', 'Cannot open the report file '//trim(adjustl(path)))
      end if
   end subroutine open_report_file

   subroutine close_report_file()
      call semba_report_close()
   end subroutine close_report_file

   subroutine flush_report_file()
      call semba_report_flush()
   end subroutine flush_report_file

   logical function report_file_is_open()
      report_file_is_open = semba_report_is_open() /= 0
   end function report_file_is_open

   ! Writes a left-adjusted line to the report file only.
   subroutine write_report_line(line)
      character(len=*), intent(in) :: line
      call semba_report_print(line, len(line, c_size_t), 0_c_int, 1_c_int)
   end subroutine write_report_line

   subroutine trimnullchar(string)
      character(len=*), intent(inout) :: string
      integer :: i,longi
      integer :: ind
      longi=len(string)
      do i=1,bufsize
         ind = scan(string(i:longi), char(0))
         if (ind/=0) string(ind:ind) = ' '
      end do
      string=trim(adjustl(string))
   end subroutine trimnullchar

   ! Human-oriented output: rank 0 (or forceprint2) prints to the console while
   ! printing is on, and rank 0 writes to _Report.txt. A leading '&' keeps the
   ! leading blanks of the rest of the message.
   subroutine print11(layoutnumber,message,forceprint2)
      character(len=*), intent(in) :: message
      integer(kind=4), intent(in) :: layoutnumber
      logical , optional  :: forceprint2
      logical :: forceprint

      forceprint=.false.
      if (present(forceprint2)) forceprint=forceprint2
      call flush_console()
      call semba_report_print_rank(int(layoutnumber, c_int), message, len(message, c_size_t), &
                                   merge(1_c_int, 0_c_int, forceprint))
   end subroutine


   subroutine erasesignalingfiles(simu_devia)
      logical :: simu_devia
      character(len=BUFSIZE) :: lockFile
      if (.not.simu_devia) then
          !!force erasing the signaling files
          lockFile='stop'
          call openclosedelete(lockFile)
          lockFile='stopflushing'
          call openclosedelete(lockFile)
          lockFile='flush'
          call openclosedelete(lockFile)
          lockFile='flushdata'
          call openclosedelete(lockFile)
          lockFile='unpack'
          call openclosedelete(lockFile)
          lockFile='postprocess'
          call openclosedelete(lockFile)
          lockFile='flushxdmf'
          call openclosedelete(lockFile)
          lockFile='flushvtk'
          call openclosedelete(lockFile)
          lockFile='snap'
          call openclosedelete(lockFile)         !
          !
          lockFile='stop_only'
          call openclosedelete(lockFile)
          lockFile='stopflushing_only'
          call openclosedelete(lockFile)
          lockFile='flush_only'
          call openclosedelete(lockFile)
          lockFile='flushdata_only'
          call openclosedelete(lockFile)
          !
          !
          lockFile='stop_dontwritevtk'
          call openclosedelete(lockFile)
          lockFile='stop_only_dontwritevtk'
          call openclosedelete(lockFile)
          lockFile='stopflushing_dontwritevtk'
          call openclosedelete(lockFile)
          lockFile='stopflushing_only_dontwritevtk'
          call openclosedelete(lockFile)
          lockFile='flush_dontwritevtk'
          call openclosedelete(lockFile)
          lockFile='flush_only_dontwritevtk'
          call openclosedelete(lockFile)
      !     
          lockFile='unpack'
          call openclosedelete(lockFile)
          lockFile='postprocess'
          call openclosedelete(lockFile)
          lockFile='flushxdmf'
          call openclosedelete(lockFile)
          lockFile='flushvtk'
          call openclosedelete(lockFile)
      end if
      return
        
   
  end subroutine erasesignalingfiles

   
   subroutine openclosedelete(ficherin)
      character(len=*) :: ficherin
      integer(kind=4) :: my_iostat, myunit
      my_iostat = 0
4216  if(my_iostat /= 0) write(*,FMT='(a)',advance='no'), '.'
      open  (newunit=myunit,file=trim(adjustl(ficherin)),form='formatted',err=4216,iostat=my_iostat)
      write (myunit,*) '!END'
      close (myunit,status='delete')
      return
   end subroutine openclosedelete
   
   subroutine openclose(ficherin)
      character(len=*) :: ficherin
      integer(kind=4) :: my_iostat, myunit
      my_iostat = 0
5216  if(my_iostat /= 0) write(*,FMT='(a)',advance='no'), '.'
      open  (newunit=myunit,file=trim(adjustl(ficherin)),form='formatted',err=5216,iostat=my_iostat)
      write (myunit,*) '!END'
      close (myunit)
      return
   end subroutine openclose
   
end module
