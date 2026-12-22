! Console and report messages printed by every rank. They go through the C++
! log (src_cpp/report), which owns the console and the report file.
module logUtils_m
   use iso_c_binding, only: c_char, c_int, c_size_t
   use iso_fortran_env, only: output_unit

   implicit none

   private

   public :: printMessage
   public :: printMessageWithSeparator
   public :: printMessageWithEndingSeparator
   public :: printSeparator

   character(len=*), parameter :: SEPARATOR = '__________________________________________________'

   interface
      subroutine semba_report_print(message, messageLength, toConsole, toReport) bind(c, name="semba_report_print")
         import :: c_int, c_char, c_size_t
         character(kind=c_char), intent(in) :: message(*)
         integer(c_size_t), value :: messageLength
         integer(c_int), value :: toConsole, toReport
      end subroutine semba_report_print
   end interface

contains

   ! Prints message on every rank, and writes it to the report file on rank 0.
   subroutine printMessage(layoutNumber, message)
      integer, intent(in) :: layoutNumber
      character(len=*), intent(in) :: message

      flush(output_unit)
      call semba_report_print(message, len(message, c_size_t), 1_c_int, merge(1_c_int, 0_c_int, layoutNumber == 0))
   end subroutine printMessage

   subroutine printMessageWithSeparator(layoutNumber, message)
      integer, intent(in) :: layoutNumber
      character(len=*), intent(in) :: message

      call printSeparator(layoutNumber)
      call printMessage(layoutNumber, message)
      call printSeparator(layoutNumber)
   end subroutine printMessageWithSeparator

   subroutine printMessageWithEndingSeparator(layoutNumber, message)
      integer, intent(in) :: layoutNumber
      character(len=*), intent(in) :: message

      call printMessageWithSeparator(layoutNumber, message)
   end subroutine printMessageWithEndingSeparator

   subroutine printSeparator(layoutNumber)
      integer, intent(in) :: layoutNumber

      call printMessage(layoutNumber, SEPARATOR)
   end subroutine printSeparator

end module logUtils_m
