program test_z_neighbour_exchange
   ! Every rank sends distinct real and integer buffers to its z neighbours and checks that it
   ! receives exactly what they sent. The outer ranks have only one neighbour; an empty buffer
   ! towards a neighbour that also expects nothing must not block.
   use mpi
   use FDETYPES_m, only: RKIND, SUBCOMM_MPI
   use MPIcomm_m, only: exchange_z_neighbours
   use Report_m, only: OnPrint
   implicit none

   integer :: ierr, rank, nprocs
   integer(kind=4) :: layout, procs
   real(kind=RKIND), dimension(:), allocatable :: send_up, recv_up, send_down, recv_down
   integer(kind=4), dimension(:), allocatable :: isend_up, irecv_up, isend_down, irecv_down
   integer(kind=4), dimension(0) :: empty
   integer :: failures

   call MPI_Init(ierr)
   call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
   call MPI_Comm_size(MPI_COMM_WORLD, nprocs, ierr)
   call OnPrint
   SUBCOMM_MPI = MPI_COMM_WORLD
   layout = int(rank, 4)
   procs = int(nprocs, 4)
   failures = 0

   ! Upward messages carry two values, downward messages one.
   send_up = [real(100*rank + 1, RKIND), real(100*rank + 2, RKIND)]
   send_down = [real(100*rank + 3, RKIND)]
   allocate(recv_up(1), recv_down(2))
   recv_up = -1.0_RKIND
   recv_down = -1.0_RKIND
   call exchange_z_neighbours(send_up, recv_up, send_down, recv_down, layout, procs, 41_4)
   if (rank < nprocs - 1) then
      if (recv_up(1) /= real(100*(rank + 1) + 3, RKIND)) failures = failures + 1
   end if
   if (rank > 0) then
      if (any(recv_down /= [real(100*(rank - 1) + 1, RKIND), real(100*(rank - 1) + 2, RKIND)])) failures = failures + 1
   end if

   isend_up = [10*rank + 1]
   isend_down = [10*rank + 2]
   allocate(irecv_up(1), irecv_down(1))
   irecv_up = -1
   irecv_down = -1
   call exchange_z_neighbours(isend_up, irecv_up, isend_down, irecv_down, layout, procs, 43_4)
   if (rank < nprocs - 1) then
      if (irecv_up(1) /= 10*(rank + 1) + 2) failures = failures + 1
   end if
   if (rank > 0) then
      if (irecv_down(1) /= 10*(rank - 1) + 1) failures = failures + 1
   end if

   ! Nothing to send or receive on either side: returns at once.
   call exchange_z_neighbours(empty, empty, empty, empty, layout, procs, 45_4)

   if (failures /= 0) then
      print *, 'rank ', rank, ' failed ', failures, ' checks'
      error stop 1
   end if
   call MPI_Barrier(MPI_COMM_WORLD, ierr)
   call MPI_Finalize(ierr)
end program test_z_neighbour_exchange
