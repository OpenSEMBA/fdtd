module MPIcomm_m

#ifdef CompileWithMPI
   !
   use Report_m
   use FDETYPES_m

   use wiresHolland_constants_m
   use HollandWires_m

   implicit none
   private

   type(Thinwires_t), pointer  :: HwiresMPI


   type buffer_t
      real(kind=RKIND_WIRES), pointer, dimension(:) :: SendUP,SendDown,RecUp,RecDown !for the wire exchange
      integer(kind=4) :: SendSizeUp,SendSizeDown,RecSizeUp ,RecSizeDown  !,uno
   end type

   type ibuffer_t
      integer(kind=4), pointer, dimension(:) :: SendUP,SendDown,RecUp,RecDown !for the wire exchange
      integer(kind=4) :: SendSizeUp,SendSizeDown,RecSizeUp,RecSizeDown !,uno
   end type

   !!!LOCAL VARIABLES
   type(buffer_t) , save :: buffer
   type(ibuffer_t), save  :: ibuffer

   logical, save :: FlushExtraInfoDown,FlushExtraInfoUp
   integer(kind=4), save  :: sizeHx,sizeHy,HxXI,HxXE,HyXI,HyXE,HxYI,HxYE,HyYI,HyYE,comZ,finZ
   integer(kind=4), save  :: sizeEx,sizeEy,ExXI,ExXE,EyXI,EyXE,ExYI,ExYE,EyYI,EyYE
   integer(kind=4), save  :: sizeEz,sizeHz,EzXI,EzXE,HzXI,HzXE,EzYI,EzYE,HzYI,HzYE
   integer(kind=4), save,pointer, dimension(:) :: mpiZcom ,mpiZfin


   public FlushMPI_E,FlushMPI_H,InitMPI,MPIupdateMin, InitGeneralMPI,MPIdivide
   public MPIupdateBloques, MPIinitSubcomm
   !public InitWiresMPI
   public newInitWiresMPI,NewFlushWiresMPI
   public InitExtraFlushMPI


   !jag bug Antares more than 65295 steps
   type, public :: t_databuf_t
      integer :: ip_target
      integer :: sizex, sizey, sizez
      logical :: FlushExtraInfo
      real(kind = RKIND), dimension(:, :), pointer :: buf_x_rx, buf_y_rx, buf_z_rx
      real(kind = RKIND), dimension(:, :), pointer :: buf_x_tx, buf_y_tx, buf_z_tx
   end type t_databuf_t

   type :: t_databuf_Set_t
      logical :: syncUp, pbcUp
      type(t_databuf_t) :: databuf_Up
      !--->
      logical :: syncDown, pbcDown
      type(t_databuf_t) :: databuf_Down
   end type t_databuf_Set_t
   !
   type(t_databuf_Set_t),save, target :: databuf_SetH
   type(t_databuf_Set_t),save, target :: databuf_SetE
   public FlushMPI_E_Cray,FlushMPI_H_Cray,InitMPI_Cray
   public barrier_timed,wait_requests_timed
   public exchange_z_neighbours

   interface exchange_z_neighbours
      module procedure exchange_z_neighbours_real, exchange_z_neighbours_int
   end interface

   public InitExtraFlushMPI_Cray

contains


   subroutine InitGeneralMPI(layoutnumber,num_procs)
      integer(kind=4) :: layoutnumber,num_procs  !careful I have removed the , intent(in) because both are output 031218
      character(len=MPI_MAX_PROCESSOR_NAME) :: name
      integer(kind=4) namelen, ierr
      call MPI_INIT (ierr)
      call MPI_COMM_SIZE (MPI_COMM_WORLD, num_procs, ierr)
      call MPI_COMM_RANK (MPI_COMM_WORLD, layoutnumber, ierr)
      call MPI_GET_PROCESSOR_NAME (name, namelen, ierr)
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      return
   end subroutine

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! DIVIDES COMPUTATIONAL REGION INTO LAYOUTS AND READS GEOM DATA
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine MPIdivide(sgg,fullsize,SINPML_FULLSIZE,layoutnumber,num_procs,forcing,forced,slicesoriginales,resume,fatalerror)

      type(SGGFDTDINFO_t), intent(inout) :: sgg
      type(limit_t), dimension(1:6) :: fullsize,SINPML_fullsize
      integer(kind=4) num_procs, layoutnumber,ilay,padding,elementindex(1:1),j
      integer(kind=4) forced
      logical :: forcing
      integer(kind=4), dimension(:), pointer :: trancos
      real(kind=RKIND), dimension(:), pointer :: cZI,cZE
      real(kind=RKIND) :: workload,guess,ZE(1:3),cargaZE(1:3)
      real(kind=RKIND) :: deltatrancos
      character(len=*), intent(in) :: slicesoriginales
      character(len=BUFSIZE_LONG) :: slices=' '
      character(len=BUFSIZE) :: dubuf
      logical :: resume,fatalerror,originalPML_up_or_down
      character(len=BUFSIZE) :: buff 
      character(len=BUFSIZE) :: whoami
      integer(kind=4), dimension(1:2) :: sggPMLNumLayers_original
      
      
      sggPMLNumLayers_original(:)=sgg%PML%NumLayers(3,:) !bug 310124 slices right on the PML
      originalPML_up_or_down=sgg%Border%IsUpPML.or.sgg%Border%IsDownPML !bug 310124 slices right on the PML
      
      write(whoami, '(a,i5,a,i5,a)') '(', layoutnumber + 1, '/', num_procs, ') '
      cZE => null(); cZI=> null(); trancos=> null(); mpizcom=> null(); mpizfin=> null();
      !
      !clip the simulation region
      !Take into account the PML overhead factor plusCPU_PML (2= double overhead, 1=no overhead)
      allocate(trancos(0 : num_procs-1),cZI(0 : num_procs),cZE(0 : num_procs-1))
      workload= 1.0_RKIND *(fullsize(IHZ)%ZE        - fullsize(IHZ)%ZI)/(1.0_RKIND * num_procs) + &
      (PLUSCPU_PML-1.0_RKIND)*((SINPML_fullsize(IHZ)%ZI - fullsize(IHZ)%ZI)   + &
      (fullsize(IHZ)%ZE - SINPML_fullsize(IHZ)%ZE))/(1.0_RKIND * num_procs)
      cZI(0)=fullsize(IHZ)%ZI
      do ilay=0,num_procs-1
         guess=workload+cZI(ilay)+(PLUSCPU_PML-1.0_RKIND)*(min(cZI(ilay),1.0_RKIND * sinpml_fullsize(IHZ)%ZI) + &
         max(cZI(ilay),1.0_RKIND * sinpml_fullsize(IHZ)%ZE))
         ZE(1)=(guess-(PLUSCPU_PML-1.0_RKIND)*(sinpml_fullsize(IHZ)%ZI))/(1.0_RKIND+(PLUSCPU_PML-1.0_RKIND))
         ZE(2)=(guess-(PLUSCPU_PML-1.0_RKIND)*(sinpml_fullsize(IHZ)%ZE))/(1.0_RKIND+(PLUSCPU_PML-1.0_RKIND))
         ZE(3)=(guess-(PLUSCPU_PML-1.0_RKIND)*(sinpml_fullsize(IHZ)%ZE)-(PLUSCPU_PML-1.0_RKIND)*(sinpml_fullsize(IHZ)%ZI))
         do j=1,3
            cargaZE(j)=ABS( (ZE(j)-cZI(ilay)) + &
            (PLUSCPU_PML-1.0_RKIND)*(min(1.0_RKIND * SINPML_fullsize(IHZ)%ZI,ZE(j)) - Min(1.0_RKIND * SINPML_fullsize(IHZ)%ZI,cZI(ilay))  + &
            max(1.0_RKIND * SINPML_fullsize(IHZ)%ZE,ZE(j)) - Max(1.0_RKIND * SINPML_fullsize(IHZ)%ZE,cZI(ilay)))-workload)
         end do
         !select the closest to 0 one
         elementIndex=minloc(cargaZE)
         cZE(ilay)=ZE(elementindex(1))
         cZI(ilay+1)=cZE(ilay)
      end do
 
     if (forcing) then
        if (num_procs==2) then
            write(dubuf,*) 'Forcing MPI cut at ',forced
            call print11(layoutnumber,dubuf)
            cZI=-1;cZE=-1; !voided
            ilay=0
            !
            cZI(ilay)= fullsize(IHZ)%ZI
            cZE(ilay)=forced
            ilay=ilay+1
            !repeat as many times as wanted for more cuts in a future
            cZI(ilay)=cZE(ilay-1)
            cZE(ilay)= fullsize(IHZ)%ZE  !14
        else
            write(dubuf,*) 'Cannot force for more than 1 cut in a num_procs=2 MPI'
            call print11(layoutnumber,dubuf,.true.)
        end if
     end if
      
      do ilay=0,num_procs-1
         cZE(ilay)=nint(cZE(ilay))
         cZI(ilay+1)=cZE(ilay)
         trancos(ilay)=int(cZE(ilay)-cZI(0))
      end do
      !end PML CPU overhead tunning

      allocate (mpiZcom(0:num_procs-1),mpiZfin(0:num_procs-1))
      mpiZcom(0)=fullsize(IHZ)%ZI
      mpiZfin(0)=fullsize(IHZ)%ZI+trancos(0)
      do ilay=1,num_procs-2
         mpiZcom(ilay)=fullsize(IHZ)%ZI+trancos(ilay-1)
         mpiZfin(ilay)=fullsize(IHZ)%ZI+trancos(ilay)
      end do
      mpiZcom(num_procs-1)=fullsize(IHZ)%ZI+trancos(num_procs-2)
      mpiZfin(num_procs-1)=fullsize(IHZ)%ZE

      !asign the  limits
      if ((LAYOUTNUMBER>0).and.(LAYOUTNUMBER<num_procs-1)) then
         sgg%Sweep(1:6)%ZI=fullsize(1:6)%ZI+trancos(LAYOUTNUMBER-1)
         sgg%Sweep(1:6)%ZE=fullsize(1:6)%ZI+trancos(LAYOUTNUMBER)
      else if ((layoutnumber == 0).and.(LAYOUTNUMBER/=num_procs-1))  then
         sgg%Sweep(1:6)%ZI=fullsize(1:6)%ZI
         sgg%Sweep(1:6)%ZE=fullsize(1:6)%ZI+trancos(LAYOUTNUMBER)
      else if ((LAYOUTNUMBER/=0).and.(LAYOUTNUMBER==num_procs-1)) then
         sgg%Sweep(1:6)%ZI=fullsize(1:6)%ZI+trancos(LAYOUTNUMBER-1)
         sgg%Sweep(1:6)%ZE=fullsize(1:6)%ZE
      end if
      !adjust THE ENDINGS OF THE INTERMDIATE computational limits
      if ((LAYOUTNUMBER>0).and.(LAYOUTNUMBER<num_procs-1)) then
         !adjust computational limits
         sgg%Sweep(IEZ)%ZE=sgg%Sweep(IEZ)%ZE-1
         sgg%Sweep(IHX)%ZE=sgg%Sweep(IHX)%ZE-1
         sgg%Sweep(IHY)%ZE=sgg%Sweep(IHY)%ZE-1
      else if ((layoutnumber == 0).and.(LAYOUTNUMBER/=num_procs-1))  then
         !adjust computational limits
         sgg%Sweep(IEZ)%ZE=sgg%Sweep(IEZ)%ZE-1
         sgg%Sweep(IHX)%ZE=sgg%Sweep(IHX)%ZE-1
         sgg%Sweep(IHY)%ZE=sgg%Sweep(IHY)%ZE-1
      else if ((LAYOUTNUMBER/=0).and.(LAYOUTNUMBER==num_procs-1)) then
         continue
         !adjustment not necessary since fullsize%ZE is already adjusted
      end if


      !set also the dimensions of the computational layout which will be different from those of the mediamatrix
      !because of the extra padding

      padding=1
      if (padding >= minval(trancos)) then
         buff='Number of cells per processor less than 2. Decrease the number of MPI processors'
!I try to recover from this error
         call log_msg(LOG_FATAL, 'MPI', buff); 
         if (associated(cZe)) deallocate(cZe,cZi)
         if (associated(mpizcom)) deallocate(mpizcom,mpizfin)
         if (associated(trancos)) deallocate(trancos)
         fatalerror=.true.
         return
      end if
      if (minval(trancos) <= 2) then
         buff='Number of cells per processor less than 2. Decrease the number of MPI processors'
         call log_msg(LOG_FATAL, 'MPI', buff)
         if (associated(cZe)) deallocate(cZe,cZi)
         if (associated(mpizcom)) deallocate(mpizcom,mpizfin)
         if (associated(trancos)) deallocate(trancos)
         fatalerror=.true.
         return
      end if
      !must be in agreement with the timestepping padding stuff
      if ((layoutnumber>0).and.(layoutnumber<num_procs-1)) then
         sgg%alloc(1:6)%ZI=sgg%Sweep(1:6)%ZI - padding !I read one more MM for routines (wires, e.g.) requiring it
         sgg%alloc(1:6)%ZE=sgg%Sweep(1:6)%ZE + padding !I read one more MM for routines (wires, e.g.) requiring it
      else if ((layoutnumber == 0).and.(layoutnumber/=num_procs-1)) then
         sgg%alloc(1:6)%ZI=sgg%Sweep(1:6)%ZI-1  !I use this extra length in the global boundaries
         sgg%alloc(1:6)%ZE=sgg%Sweep(1:6)%ZE + padding !I read one more MM for routines (wires, e.g.) requiring it
      else if ((layoutnumber/=0).and.(layoutnumber==num_procs-1)) then
         sgg%alloc(1:6)%ZI=sgg%Sweep(1:6)%ZI - padding
         sgg%alloc(1:6)%ZE=sgg%Sweep(1:6)%ZE+1   !I use this extra length in the global boundaries
      end if

      !ARRANGE PML BORDERS
      if (layoutnumber == 0) then
         sgg%Border%IsUpPML=.false.
         sgg%Border%IsUpmur=.false.
         sgg%Border%IsUpPMC=.false.
         sgg%Border%IsUpPEC=.false.   !no PML layers UP
      else if (layoutnumber==num_procs-1) then
         sgg%Border%IsDownPML=.false.
         sgg%Border%IsDownmur=.false.
         sgg%Border%IsDownPMC=.false.
         sgg%Border%IsDownPEC=.false. !no PML layers DOWN
      else
         sgg%Border%IsUpPMC=.false.
         sgg%Border%IsUpPEC=.false.
         sgg%Border%IsDownPMC=.false.
         sgg%Border%IsDownPEC=.false.   
         !careful  in the future with this bare <  when the PML is right at the mpi division 1310124
         if ((sgg%Sweep(IEX)%ZI<SINPML_fullsize(IEX)%ZI)) then
            sgg%Border%IsDownPML=.true.
         else
            sgg%Border%IsDownPML=.false. !no PML layers DOWN
         end if
         !careful  in the future with this bare >  when the PML is right at the mpi division 1310124
         if ((sgg%Sweep(IEX)%ZE>SINPML_fullsize(IEX)%ZE))   then 
            sgg%Border%IsUpPML=.true.
         else
            sgg%Border%IsUpPML=.false.  !no PML layers UP
         end if
         sgg%Border%IsUpMur=.false.
         sgg%Border%IsDownMur=.false.
      end if

      !I readjust this since mpicomm touches this variable.
      if (.not.(sgg%Border%IsUpPML  )) sgg%PML%NumLayers(3,2)=0 !no PML layers UP
      if (.not.(sgg%Border%IsDownPML)) sgg%PML%NumLayers(3,1)=0 !no PML layers DOWN

      !writing
      if (layoutnumber==0) then
         slices='!SLICES'
         do ilay=0,num_procs-1
            write(buff,'(i7)') mpiZfin(ilay)-mpiZcom(ilay)
            Slices=trim(adjustl(slices))//'_'//trim(adjustl(buff))
         end do
         if (resume.and.(Slices /= SlicesOriginales)) then
            buff='Different resumed/original MPI slices: ' &
            //trim(adjustl(Slices))//' '//trim(adjustl(SlicesOriginales))
            call log_msg(LOG_FATAL, 'MPI', buff)
         end if
         call print11(layoutnumber,trim(adjustl(slices)))
         do ilay=0,num_procs-1
            write(buff,'(a,i5,a,i5,a,i7,a,i7,a,i7)')  &
            '(',ilay+1,'/',num_procs,') Spanning from z=',mpiZcom(ilay),' to ',mpiZfin(ilay), &
            ' = ',mpiZfin(ilay)-mpiZcom(ilay)
            call print11(layoutnumber,buff)
         end do
      end if
      !end writing

      !bug 310124 when the PML coincides with the first cell of the last partition
      !I do not complicate myself and force fewer MPI num_procs
      if ((originalPML_up_or_down).and. &
             (mpiZfin(layoutnumber)-mpiZcom(layoutnumber)<=minval(sggPMLNumLayers_original))) then
           write(buff,'(a,i3,i3)') trim(adjustl(whoami))//' Minimum slice sizes along MPI should be larger that PML number of layers ', &
              mpiZfin(layoutnumber)-mpiZcom(layoutnumber), minval(sggPMLNumLayers_original)
            call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      deallocate(cZE,cZI,trancos,mpizcom,mpizfin)

      return
   end subroutine mpidivide
   !

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! INITIALIZES THE BOUNDS AND SIZES TO COMMUNICATE
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine InitMPI(sggsweep,sggalloc)
      type(XYZlimit_t), dimension(1:6) :: sggalloc,sggsweep
      !not necessary at this moment since nothing is read at this mmoment
      FlushExtraInfoDown=.false.
      FlushExtraInfoUp=.false.

      ExXI=sggalloc(IEX)%XI
      ExXE=sggalloc(IEX)%XE
      EyXI=sggalloc(IEY)%XI
      EyXE=sggalloc(IEY)%XE
      EzXI=sggalloc(IEZ)%XI
      EzXE=sggalloc(IEZ)%XE

      ExYI=sggalloc(IEX)%YI
      ExYE=sggalloc(IEX)%YE
      EyYI=sggalloc(IEY)%YI
      EyYE=sggalloc(IEY)%YE
      EzYI=sggalloc(IEZ)%YI
      EzYE=sggalloc(IEZ)%YE

      HxXI=sggalloc(IHX)%XI
      HxXE=sggalloc(IHX)%XE
      HyXI=sggalloc(IHY)%XI
      HyXE=sggalloc(IHY)%XE
      HzXI=sggalloc(IHZ)%XI
      HzXE=sggalloc(IHZ)%XE

      HxYI=sggalloc(IHX)%YI
      HxYE=sggalloc(IHX)%YE
      HyYI=sggalloc(IHY)%YI
      HyYE=sggalloc(IHY)%YE
      HzYI=sggalloc(IHZ)%YI
      HzYE=sggalloc(IHZ)%YE

      sizeEx=(ExXE-ExXI+1)*(ExYE-ExYI+1)
      sizeEy=(EyXE-EyXI+1)*(EyYE-EyYI+1)
      sizeEz=(EzXE-EzXI+1)*(EzYE-EzYI+1)

      sizeHx=(HxXE-HxXI+1)*(HxYE-HxYI+1)
      sizeHy=(HyXE-HyXI+1)*(HyYE-HyYI+1)
      sizeHz=(HzXE-HzXI+1)*(HzYE-HzYI+1)
      !
      ComZ=sggsweep(IHX)%ZI !both Hx and Hy coincide in this
      FinZ=sggsweep(IHX)%ZE

      return
   end subroutine

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FORCES THE TIME STEP TO BE EQUAL BY EVERY LAYER
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine MPIupdateMin(dtlay,dt)
      real(kind=RKIND), intent(in) :: dtlay
      real(kind=RKIND), intent(out) :: dt
      integer(kind=4) :: ierr
      call MPI_AllReduce(dtlay, dt, 1_4, REALSIZE, MPI_MIN, SUBCOMM_MPI, ierr)
      return
   end subroutine

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Sync the Bloque current data
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine MPIupdateBloques(layoutnumber,valores,newvalores,SubComm)
      integer(kind=4) :: ierr,sizeofvalores,SubComm
      real(kind=RKIND), intent(in), dimension(0:BUFFOBSE) :: valores
      real(kind=RKIND), intent(out), dimension(0:BUFFOBSE) :: newvalores
      integer :: layoutnumber
      
      sizeofvalores=BUFFOBSE+1
      call MPI_AllReduce(valores, newvalores, sizeofvalores, REALSIZE, MPI_SUM, SubComm, ierr)
   end subroutine

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Init the sync the Bloque current data
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine MPIinitSubcomm(layoutnumber,num_procs,SubComm,Root,group1)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: countValue,i
      integer(kind=4) :: ierr,wgroup,GROUP1,SubComm,Root,NewRoot
      logical, pointer, dimension(:) :: newallranks ,allranks
      integer(kind=4), pointer, dimension(:) :: NGroup
      allocate (allranks(0 : num_procs-1),newallranks(0 : num_procs-1))
      !         
      allranks=.false.
      !print *,'---layoutnumber, subcomm',layoutnumber,subcomm
      if (Subcomm == 1) allranks(layoutnumber)=.true.
      call MPI_AllReduce(allranks, newallranks, num_procs, MPI_LOGICAL, MPI_LOR, SUBCOMM_MPI, ierr)
      !choose the maximum layer to be root !careful do not put the minimum because it is -1 (voided from the start)
      call MPI_AllReduce(Root, newRoot, 1_4, MPI_INTEGER, MPI_MAX, SUBCOMM_MPI, ierr)
      Root=newRoot
      countValue=-1
      do i=0,num_procs-1
         if (newallranks(i)) countValue=countValue+1
      end do
      allocate (NGroup(0 : countValue))
      countValue=-1
      do i=0,num_procs-1
         if (newallranks(i)) then
            countValue=countValue+1
            NGroup(countValue)=i
         end if
      end do
      !all must create the same subcomm group though only some will synchronize
      if (countValue >= 0) then
         call MPI_COMM_GROUP(SUBCOMM_MPI, WGROUP, IERR) ! get default group
         call MPI_GROUP_INCL(WGROUP, countValue+1_4, NGroup, GROUP1, IERR) !create a group called group1
         call MPI_COMM_CREATE(SUBCOMM_MPI, GROUP1, SUBCOMM, IERR)!create a communicator for group1
      else
         SUBCOMM=-1
         group1=-1
         WGROUP=-1
      end if
      if (.not.newallranks(layoutnumber)) subcomm=-1 !override it since it will never synchronize
      !print *,'Init lay,count, subcomm',layoutnumber+1,count,subcomm
      deallocate(allranks,newallranks)
      deallocate(NGroup)
      return
   end subroutine



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! TRANSFERS THE FIELDS AMONG LAYERS
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine FlushMPI_H(sggalloc,layoutnumber,num_procs, Hx,Hy,Hz)
      type(XYZlimit_t), dimension(1:6), intent(in)                      :: sggAlloc
!!!! I reuse this subroutine to synchronize media matrices. The field ones are done by the _Cray ones 210815
!!!! careful it must also be changed if this routine is ever used again to communicate reals INTEGERSIZE by REALSIZE
!!!!      real(kind=RKIND)   , intent(inout) :: &
      integer(kind=INTEGERSIZEOFMEDIAMATRICES) , intent(inout) :: &
      Hx(sggalloc(IHX)%XI : sggalloc(IHX)%XE,sggalloc(IHX)%YI : sggalloc(IHX)%YE,sggalloc(IHX)%ZI : sggalloc(IHX)%ZE), &
      Hy(sggalloc(IHY)%XI : sggalloc(IHY)%XE,sggalloc(IHY)%YI : sggalloc(IHY)%YE,sggalloc(IHY)%ZI : sggalloc(IHY)%ZE), &
      Hz(sggalloc(IHZ)%XI : sggalloc(IHZ)%XE,sggalloc(IHZ)%YI : sggalloc(IHZ)%YE,sggalloc(IHZ)%ZI : sggalloc(IHZ)%ZE)




      integer(kind=4) :: ierr1,ierr2,ierr3,ierr4,ierr5,ierr6,ierr7,ierr8,ierr9,ierr10,ierr11,ierr12,ierr100,ierr100b
      integer(kind=4) :: jerr1,jerr2,jerr3,jerr4,jerr5,jerr6,jerr7,jerr8,jerr9,jerr10,jerr11,jerr12,jerr100,jerr100b
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: req1 (1 : 4),req2 (1 : 4),status1 (MPI_STATUS_SIZE,1 : 4),status2 (MPI_STATUS_SIZE,1 : 4)
      integer(kind=4) :: req1b(1 : 2),req2b(1 : 2),status1b(MPI_STATUS_SIZE,1 : 2),status2b(MPI_STATUS_SIZE,1 : 2)



      ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;ierr100=0;ierr100b=0;
      jerr1=0;jerr2=0;jerr3=0;jerr4=0;jerr5=0;jerr6=0;jerr7=0;jerr8=0;jerr9=0;jerr10=0;jerr11=0;jerr12=0;jerr100=0;jerr100b=0;
      if (layoutnumber/=num_procs-1) then !syncUp
         !print *,'---fluHup>',layoutnumber
         call MPI_IRECV     (Hx(HxXI,HxYI,finZ+1), sizeHx, INTEGERSIZE, layoutnumber+1_4,  1_4, SUBCOMM_MPI, req1(1), ierr1)
         call MPI_ISEND     (Hx(HxXI,HxYI,finZ), sizeHx, INTEGERSIZE, layoutnumber+1_4,  2_4, SUBCOMM_MPI, req1(2), ierr2)
         call MPI_IRECV     (Hy(HyXI,HyYI,finZ+1), sizeHy, INTEGERSIZE, layoutnumber+1_4,  3_4, SUBCOMM_MPI, req1(3), ierr3)
         call MPI_ISEND     (Hy(HyXI,HyYI,finZ), sizeHy, INTEGERSIZE, layoutnumber+1_4,  4_4, SUBCOMM_MPI, req1(4), ierr4)
         if (FlushExtraInfoUp) then
            !print *,'---fluHextraup>',layoutnumber
            call MPI_IRECV (Hz(HzXI,HzYI,finZ+2), sizeHz, INTEGERSIZE, layoutnumber+1_4, 5_4, SUBCOMM_MPI, req1b(1), ierr11)
            call MPI_ISEND (Hz(HzXI,HzYI,finZ), sizeHz, INTEGERSIZE, layoutnumber+1_4, 6_4, SUBCOMM_MPI, req1b(2), ierr12)
         end if
      else !only NEEDED BY THE PERIODIC BOUNDARY CONDITIONS !no real MPI burden since all layers communicate two sets
         !print *,'---fluHup>',layoutnumber
         call MPI_IRECV     (Hx(HxXI,HxYI,finZ+1), sizeHx, INTEGERSIZE, 0_4,  1_4, SUBCOMM_MPI, req1(1), ierr1)
         call MPI_ISEND     (Hx(HxXI,HxYI,finZ), sizeHx, INTEGERSIZE, 0_4,  2_4, SUBCOMM_MPI, req1(2), ierr2)
         call MPI_IRECV     (Hy(HyXI,HyYI,finZ+1), sizeHy, INTEGERSIZE, 0_4,  3_4, SUBCOMM_MPI, req1(3), ierr3)
         call MPI_ISEND     (Hy(HyXI,HyYI,finZ), sizeHy, INTEGERSIZE, 0_4,  4_4, SUBCOMM_MPI, req1(4), ierr4)
      end if
      if (layoutnumber/=0) then !syncDown
         !print *,'---fluHdown>',layoutnumber
         call MPI_ISEND     (Hx(HxXI,HxYI,comZ), sizeHx, INTEGERSIZE, layoutnumber-1_4,  1_4, SUBCOMM_MPI, req2(1), jerr1)
         call MPI_IRECV     (Hx(HxXI,HxYI,comZ-1), sizeHx, INTEGERSIZE, layoutnumber-1_4,  2_4, SUBCOMM_MPI, req2(2), jerr2)
         call MPI_ISEND     (Hy(HyXI,HyYI,comZ), sizeHy, INTEGERSIZE, layoutnumber-1_4,  3_4, SUBCOMM_MPI, req2(3), jerr3)
         call MPI_IRECV     (Hy(HyXI,HyYI,comZ-1), sizeHy, INTEGERSIZE, layoutnumber-1_4,  4_4, SUBCOMM_MPI, req2(4), jerr4)
         if (FlushExtraInfoDown) then
            !print *,'---fluHextradown>',layoutnumber
            call MPI_ISEND (Hz(HzXI,HzYI,comZ+1), sizeHz, INTEGERSIZE, layoutnumber-1_4, 5_4, SUBCOMM_MPI, req2b(1), jerr11)
            call MPI_IRECV (Hz(HzXI,HzYI,comZ-1), sizeHz, INTEGERSIZE, layoutnumber-1_4, 6_4, SUBCOMM_MPI, req2b(2), jerr12)
         end if
      else !only NEEDED BY THE PERIODIC BOUNDARY CONDITIONS
         call MPI_ISEND     (Hx(HxXI,HxYI,comZ), sizeHx, INTEGERSIZE, num_procs-1_4,  1_4, SUBCOMM_MPI, req2(1), jerr1)
         call MPI_IRECV     (Hx(HxXI,HxYI,comZ-1), sizeHx, INTEGERSIZE, num_procs-1_4,  2_4, SUBCOMM_MPI, req2(2), jerr2)
         call MPI_ISEND     (Hy(HyXI,HyYI,comZ), sizeHy, INTEGERSIZE, num_procs-1_4,  3_4, SUBCOMM_MPI, req2(3), jerr3)
         call MPI_IRECV     (Hy(HyXI,HyYI,comZ-1), sizeHy, INTEGERSIZE, num_procs-1_4,  4_4, SUBCOMM_MPI, req2(4), jerr4)
      end if
      !
      if (layoutnumber/=0)  then
         call MPI_WAITALL(4_4,req2,status2,ierr100)
         if (FlushExtraInfoDown) then
            call MPI_WAITALL(2_4,req2b,status2b,ierr100b)
         end if
      end if
      if (layoutnumber/=num_procs-1) then
         call MPI_WAITALL(4_4,req1,status1,jerr100)
         if (FlushExtraInfoUp) then
            call MPI_WAITALL(2_4,req1b,status1b,jerr100b)
         end if
      end if

      !
      !call MPI_Barrier(SUBCOMM_MPI,ierr12)
      !

      if (ierr1+ierr2+ierr3+ierr4+ierr5+ierr6+ierr7+ierr8+ierr9+ierr10+ierr11+ierr12+ierr100+ierr100b+ &
      jerr1+jerr2+jerr3+jerr4+jerr5+jerr6+jerr7+jerr8+jerr9+jerr10+jerr11+jerr12+jerr100+jerr100b /= 0) &
      call log_msg(LOG_FATAL, 'MPI', 'FLUSHMPI')

      return
   end subroutine
   !
   !

   subroutine FlushMPI_E(sggalloc,layoutnumber,num_procs, Ex,Ey,Ez)
      type(XYZlimit_t), dimension(1:6), intent(in)                      :: sggAlloc
!!!! I reuse this subroutine to synchronize media matrices. The field ones are done by the _Cray ones 210815
!!!! careful it must also be changed if this routine is ever used again to communicate reals INTEGERSIZE by REALSIZE
!!!!      real(kind=RKIND)   , intent(inout) :: &
      integer(kind=INTEGERSIZEOFMEDIAMATRICES) , intent(inout) :: &
      Ex(sggalloc(IEX)%XI : sggalloc(IEX)%XE,sggalloc(IEX)%YI : sggalloc(IEX)%YE,sggalloc(IEX)%ZI : sggalloc(IEX)%ZE),&
      Ey(sggalloc(IEY)%XI : sggalloc(IEY)%XE,sggalloc(IEY)%YI : sggalloc(IEY)%YE,sggalloc(IEY)%ZI : sggalloc(IEY)%ZE),&
      Ez(sggalloc(IEZ)%XI : sggalloc(IEZ)%XE,sggalloc(IEZ)%YI : sggalloc(IEZ)%YE,sggalloc(IEZ)%ZI : sggalloc(IEZ)%ZE)




      integer(kind=4) :: ierr1,ierr2,ierr3,ierr4,ierr5,ierr6,ierr7,ierr8,ierr9,ierr10,ierr11,ierr12,ierr100,ierr100b
      integer(kind=4) :: jerr1,jerr2,jerr3,jerr4,jerr5,jerr6,jerr7,jerr8,jerr9,jerr10,jerr11,jerr12,jerr100,jerr100b
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: req1 (1 : 2),req2 (1 : 2),status1 (MPI_STATUS_SIZE,1 : 2),status2 (MPI_STATUS_SIZE,1 : 2)
      integer(kind=4) :: req1b(1 : 4),req2b(1 : 4),status1b(MPI_STATUS_SIZE,1 : 4),status2b(MPI_STATUS_SIZE,1 : 4)

      ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;ierr100=0;ierr100b=0;
      jerr1=0;jerr2=0;jerr3=0;jerr4=0;jerr5=0;jerr6=0;jerr7=0;jerr8=0;jerr9=0;jerr10=0;jerr11=0;jerr12=0;jerr100=0;jerr100b=0;
      if (layoutnumber/=num_procs-1) then !syncUp
         if (FlushExtraInfoUp) then
            !print *,'---fluEextraup>',layoutnumber
            call MPI_IRECV (Ez(EzXI,EzYI,finZ+1), sizeEz, INTEGERSIZE, layoutnumber+1_4,  1_4, SUBCOMM_MPI, req1(1), ierr5)
            call MPI_ISEND (Ez(EzXI,EzYI,finZ), sizeEz, INTEGERSIZE, layoutnumber+1_4,  2_4, SUBCOMM_MPI, req1(2), ierr6)
            !
            call MPI_IRECV (Ex(ExXI,ExYI,finZ+2), sizeEx, INTEGERSIZE, layoutnumber+1_4,  3_4, SUBCOMM_MPI, req1b(1), ierr7)
            call MPI_ISEND (Ex(ExXI,ExYI,finZ), sizeEx, INTEGERSIZE, layoutnumber+1_4,  4_4, SUBCOMM_MPI, req1b(2), ierr8)
            call MPI_IRECV (Ey(EyXI,EyYI,finZ+2), sizeEy, INTEGERSIZE, layoutnumber+1_4,  5_4, SUBCOMM_MPI, req1b(3), ierr9)
            call MPI_ISEND (Ey(EyXI,EyYI,finZ), sizeEy, INTEGERSIZE, layoutnumber+1_4,  6_4, SUBCOMM_MPI, req1b(4), ierr10)
         end if
      end if
      if (layoutnumber/=0) then !syncDown
         if (FlushExtraInfoDown) then
            !print *,'---fluEextradown>',layoutnumber
            call MPI_ISEND (Ez(EzXI,EzYI,comZ), sizeEz, INTEGERSIZE, layoutnumber-1_4,  1_4, SUBCOMM_MPI, req2(1), jerr5)
            call MPI_IRECV (Ez(EzXI,EzYI,comZ-1), sizeEz, INTEGERSIZE, layoutnumber-1_4,  2_4, SUBCOMM_MPI, req2(2), jerr6)
            !
            call MPI_ISEND (Ex(ExXI,ExYI,comZ+1), sizeEx, INTEGERSIZE, layoutnumber-1_4,  3_4, SUBCOMM_MPI, req2b(1), jerr7)
            call MPI_IRECV (Ex(ExXI,ExYI,comZ-1), sizeEx, INTEGERSIZE, layoutnumber-1_4,  4_4, SUBCOMM_MPI, req2b(2), jerr8)
            call MPI_ISEND (Ey(EyXI,EyYI,comZ+1), sizeEy, INTEGERSIZE, layoutnumber-1_4,  5_4, SUBCOMM_MPI, req2b(3), jerr9)
            call MPI_IRECV (Ey(EyXI,EyYI,comZ-1), sizeEy, INTEGERSIZE, layoutnumber-1_4,  6_4, SUBCOMM_MPI, req2b(4), jerr10)
         end if
      end if
      !
      if (layoutnumber/=0)  then
         if (FlushExtraInfoDown) then
            call MPI_WAITALL(2_4,req2,status2,ierr100)
            call MPI_WAITALL(4_4,req2b,status2b,ierr100b)
         end if
      end if
      if (layoutnumber/=num_procs-1) then
         if (FlushExtraInfoUp) then
            call MPI_WAITALL(2_4,req1,status1,jerr100)
            call MPI_WAITALL(4_4,req1b,status1b,jerr100b)
         end if
      end if

      !
      !call MPI_Barrier(SUBCOMM_MPI,ierr12)
      !

      if (ierr1+ierr2+ierr3+ierr4+ierr5+ierr6+ierr7+ierr8+ierr9+ierr10+ierr11+ierr12+ierr100+ierr100b+ &
      jerr1+jerr2+jerr3+jerr4+jerr5+jerr6+jerr7+jerr8+jerr9+jerr10+jerr11+jerr12+jerr100+jerr100b /= 0) &
      call log_msg(LOG_FATAL, 'MPI', 'FLUSHMPI')

      return
   end subroutine
   !
   !



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! new routine: works without the MediaMatrix Info
   ! supports multiwires
   !ADJUSTS THE WIRE DATA NEEDED FOR TRANSVER
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


   subroutine newInitWiresMPI(layoutnumber,therearewires,num_procs,resume,c)
      type(XYZlimit_t), dimension(1:6), intent(in) :: c
      !
      logical, intent(in) :: resume,therearewires  !controls wether to read something for resuming
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: i1,i,j
      integer(kind=4) :: SharescontaMPIdown,SharescontaMPIup,NeedscontaMPIdown,NeedscontaMPIup


      integer(kind=4) :: ni,nj,nk,norigindex,idum
      type(CurrentSegments_t), pointer  :: segmento
      character(len=BUFSIZE) :: whoami
      write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '



      !Get info from wires
      if (therearewires) then
         HwiresMPI => GetHwires()
      else
         allocate (HwiresMPI)
         HwiresMPI%NumChargeNodes=0
         HwiresMPI%NumCurrentSegments=0
         HwiresMPI%NumNeededCurrentUpMPI=0
         HwiresMPI%NumNeededCurrentDownMPI=0
      end if

      !checks the segments that are in the 1-cell padding

      NeedscontaMPIdown=0
      NeedscontaMPIup=0
      !
      if (layoutnumber/=num_procs-1) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZE+1).and.(segmento%fieldKind==IEZ)) NeedscontaMPIup = NeedscontaMPIup + 1
         end do
      end if
      !
      if (layoutnumber/=0) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZI-1).and.(segmento%fieldKind==IEZ)) NeedscontaMPIdown = NeedscontaMPIdown + 1
         end do
      end if

      !
      SharescontaMPIdown=0
      SharescontaMPIup=0
      if (layoutnumber/=num_procs-1) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZE).and.(segmento%fieldKind==IEZ)) SharescontaMPIup = SharescontaMPIup + 1
         end do
      end if
      !
      if (layoutnumber/=0) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZI).and.(segmento%fieldKind==IEZ)) SharescontaMPIdown = SharescontaMPIdown + 1
         end do
      end if


      allocate (HwiresMPI%MPIUpSharedCurrentSegment(1 : SharescontaMPIup))
      allocate (HwiresMPI%MPIDownSharedCurrentSegment(1 : SharescontaMPIdown))
      HwiresMPI%NumSharedCurrentUpMPI   = SharescontaMPIup !I only define it for my own info
      HwiresMPI%NumSharedCurrentDownMPI = SharescontaMPIdown

      !create space for the new ghost MPI segments (only their actual current is needed)
      !already allocated by the thin-wires routine

      if (.not.resume) then
         allocate (HwiresMPI%MPIUpNeededCurrentSegment(1 : NeedscontaMPIup))
         allocate (HwiresMPI%MPIDownNeededCurrentSegment(1 : NeedscontaMPIdown))
         HwiresMPI%NumNeededCurrentUpMPI=NeedscontaMPIup
         HwiresMPI%NumNeededCurrentDownMPI=NeedscontaMPIdown
         HwiresMPI%MPIUpNeededCurrentSegment(:)%Current   =0.0_RKIND
         HwiresMPI%MPIDownNeededCurrentSegment(:)%Current =0.0_RKIND
      else
         ! otherwise should have already been read by the thin-wires routine
         !but override the needed number
         NeedscontaMPIup  =HwiresMPI%NumNeededCurrentUpMPI
         NeedscontaMPIdown=HwiresMPI%NumNeededCurrentDownMPI
      end if

      NeedscontaMPIdown=0
      NeedscontaMPIup=0
      !
      if (layoutnumber/=num_procs-1) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZE+1).and.(segmento%fieldKind==IEZ)) then
               NeedscontaMPIup = NeedscontaMPIup + 1
               HwiresMPI%MPIUpNeededCurrentSegment (NeedscontaMPIup)%equivalentIndex = i1
            end if
         end do
      end if
      !
      if (layoutnumber/=0) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZI-1).and.(segmento%fieldKind==IEZ)) then
               NeedscontaMPIdown = NeedscontaMPIdown + 1
               HwiresMPI%MPIDownNeededCurrentSegment (NeedscontaMPIdown)%equivalentIndex = i1
            end if
         end do
      end if

      SharescontaMPIdown=0
      SharescontaMPIup=0
      if (layoutnumber/=num_procs-1) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZE).and.(segmento%fieldKind==IEZ)) then
               SharescontaMPIup = SharescontaMPIup + 1
               HwiresMPI%MPIUpSharedCurrentSegment(SharescontaMPIup)%equivalentIndex = i1
            end if
         end do
      end if
      !
      if (layoutnumber/=0) then
         do i1=1,HwiresMPI%NumCurrentSegments
            segmento =>HwiresMPI%CurrentSegment(i1)
            if ((segmento%k==C(IEZ)%ZI).and.(segmento%fieldKind==IEZ)) then
               SharescontaMPIdown = SharescontaMPIdown + 1
               HwiresMPI%MPIDownSharedCurrentSegment(SharescontaMPIdown)%equivalentIndex = i1
            end if
         end do
      end if



      !allocate buffers
      Buffer%SendSizeUp=SharescontaMPIup
      Buffer%SendSizeDown=SharescontaMPIdown
      Buffer%RecSizeUp=NeedscontaMPIup
      Buffer%RecSizeDown=NeedscontaMPIdown

      allocate (Buffer%SendUp(1 : SharescontaMPIup),buffer%SendDown(1 : SharescontaMPIdown), &
      Buffer%RecUp(1 : NeedscontaMPIup),buffer%RecDown(1 : NeedscontaMPIdown))


      !reorder correctly to match the order the data is sent and received

      !allocate ibuffers
      iBuffer%SendSizeUp=   4*SharescontaMPIup
      iBuffer%SendSizeDown= 4*SharescontaMPIdown
      iBuffer%RecSizeUp=    4*NeedscontaMPIup
      iBuffer%RecSizeDown=  4*NeedscontaMPIdown

      allocate (iBuffer%SendUp(1 : iBuffer%SendSizeUp),ibuffer%SendDown(1 : iBuffer%SendSizeDown), &
      iBuffer%RecUp(1 : iBuffer%RecSizeUp),ibuffer%RecDown(1 : iBuffer%RecSizeDown))

      do i=1,SharescontaMPIup
         iBuffer%SendUp(4*i-3)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIUpSharedCurrentSegment(i)%EquivalentIndex)%i
         iBuffer%SendUp(4*i-2)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIUpSharedCurrentSegment(i)%EquivalentIndex)%j
         iBuffer%SendUp(4*i-1)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIUpSharedCurrentSegment(i)%EquivalentIndex)%k
         iBuffer%SendUp(4*i)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIUpSharedCurrentSegment(i)%EquivalentIndex)%origindex
      end do
      do i=1,SharescontaMPIDown
         iBuffer%SendDown(4*i-3)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIDownSharedCurrentSegment(i)%EquivalentIndex)%i
         iBuffer%SendDown(4*i-2)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIDownSharedCurrentSegment(i)%EquivalentIndex)%j
         iBuffer%SendDown(4*i-1)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIDownSharedCurrentSegment(i)%EquivalentIndex)%k
         iBuffer%SendDown(4*i)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIDownSharedCurrentSegment(i)%EquivalentIndex)%origindex
      end do

      call newFlushWiresMPIorigindexInfo(layoutnumber,num_procs)

      do j=1,NeedscontaMPIdown
         ni       =IBuffer%RecDown(4*j-3)
         nj       =IBuffer%RecDown(4*j-2)
         nk       =IBuffer%RecDown(4*j-1)
         norigindex=IBuffer%RecDown(4*j)
         busca: do i=1,NeedscontaMPIdown
            if ((ni == HwiresMPI%CurrentSegment(HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex)%i) .and. &
            (nj == HwiresMPI%CurrentSegment(HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex)%j) .and. &
            (nk == HwiresMPI%CurrentSegment(HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex)%k) .and. &
            (norigindex == HwiresMPI%CurrentSegment(HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex)%origindex)) then
               idum=HwiresMPI%MPIDownNeededCurrentSegment(j)%EquivalentIndex !swap indexes
               HwiresMPI%MPIDownNeededCurrentSegment(j)%EquivalentIndex=HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex
               HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex=idum
               exit busca
            end if
         end do busca
      end do

      do j=1,NeedscontaMPIUp
         ni       =IBuffer%RecUp(4*j-3)
         nj       =IBuffer%RecUp(4*j-2)
         nk       =IBuffer%RecUp(4*j-1)
         norigindex=IBuffer%RecUp(4*j)
         busca2: do i=1,NeedscontaMPIUp
            if ((ni == HwiresMPI%CurrentSegment(HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex)%i) .and. &
            (nj == HwiresMPI%CurrentSegment(HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex)%j) .and. &
            (nk == HwiresMPI%CurrentSegment(HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex)%k) .and. &
            (norigindex == HwiresMPI%CurrentSegment(HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex)%origindex)) then
               idum=HwiresMPI%MPIUpNeededCurrentSegment(j)%EquivalentIndex !swap indexes
               HwiresMPI%MPIUpNeededCurrentSegment(j)%EquivalentIndex=HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex
               HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex=idum
               exit busca2
            end if
         end do busca2
      end do
      deallocate(iBuffer%SendUp,ibuffer%SendDown,iBuffer%RecUp,ibuffer%RecDown)


      return
   end subroutine newInitWiresMPI


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FLUSH WIRE DATA
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine newFlushWiresMPIorigindexInfo(layoutnumber,num_procs)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: ierr1=0,ierr2=0,ierr3=0,ierr4=0,ierr5=0,ierr6=0,ierr7=0,ierr8=0,ierr9=0,ierr10=0,ierr11=0,ierr12=0
      integer  :: status1(MPI_STATUS_SIZE),status2(MPI_STATUS_SIZE)
      integer  :: req1,req2,req11,req21
      character(len=BUFSIZE) :: whoami
      character(len=BUFSIZE) :: buff
      write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '


      ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;

      !
      if ((layoutnumber/=num_procs-1).and.(ibuffer%RecSizeUp/=0)) & !syncUp
      call MPI_IRECV (ibuffer%RecUp(1),  &
      ibuffer%RecSizeUp,  MPI_INTEGER, layoutnumber+1_4, 1_4, SUBCOMM_MPI, req1,  ierr5)
      if ((layoutnumber/=num_procs-1).and.(ibuffer%SendSizeUp/=0)) & !syncUp
      call MPI_ISEND (ibuffer%SendUp(1), &
      ibuffer%SendSizeUp, MPI_INTEGER, layoutnumber+1_4, 2_4, SUBCOMM_MPI, req11,  ierr6)
      if ((layoutnumber/=0    ).and.(ibuffer%SendSizeDown/=0)) & !syncDown
      call MPI_ISEND (ibuffer%SendDown(1), &
      ibuffer%SendSizeDown, MPI_INTEGER, layoutnumber-1_4, 1_4, SUBCOMM_MPI, req2,  ierr7)
      if ((layoutnumber/=0    ).and.(ibuffer%RecSizeDown/=0)) & !syncDown
      call MPI_IRECV (ibuffer%RecDown(1), &
      ibuffer%RecSizeDown, MPI_INTEGER, layoutnumber-1_4, 2_4, SUBCOMM_MPI, req21,  ierr8)

      !
      if ((layoutnumber/=num_procs-1).and.(ibuffer%RecSizeUp/=0))    call MPI_WAIT(req1 ,status1,ierr9)
      if ((layoutnumber/=num_procs-1).and.(ibuffer%SendSizeUp/=0))   call MPI_WAIT(req11,status1,ierr10)
      if ((layoutnumber/=0     ).and.(ibuffer%SendSizeDown/=0)) call MPI_WAIT(req2 ,status2,ierr10)
      if ((layoutnumber/=0     ).and.(ibuffer%RecSizeDown/=0))  call MPI_WAIT(req21,status2,ierr10)
      !

      !
      !call MPI_Barrier(SUBCOMM_MPI,ierr12)
      !careful, not everyone enters here and therefore the barrier creates a deadlock
      !
      if ((layoutnumber/=0    ).and.(ierr1+ierr2+ierr3+ierr4 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr1,ierr2,ierr3,ierr4',LAYOUTNUMBER+1_4,ierr1,ierr2,ierr3,ierr4
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if ((layoutnumber/=num_procs-1).and.(ierr5+ierr6+ierr7+ierr8 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr5,ierr6,ierr7,ierr8',LAYOUTNUMBER+1_4,ierr5,ierr6,ierr7,ierr8
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if (ierr9+ierr10+ierr11+ierr12 /= 0) then
         write(buff,*) 'FLUSHMPI ierr9,ierr10,ierr11,ierr12',LAYOUTNUMBER+1_4,ierr9,ierr10,ierr11,ierr12
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      return
   end subroutine newFlushWiresMPIorigindexInfo

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FLUSH WIRE DATA
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine newFlushWiresMPI(layoutnumber,num_procs)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: ierr1=0,ierr2=0,ierr3=0,ierr4=0,ierr5=0,ierr6=0,ierr7=0,ierr8=0,ierr9=0,ierr10=0,ierr11=0,ierr12=0,i
      integer :: status1(MPI_STATUS_SIZE),status2(MPI_STATUS_SIZE)
      integer :: req1,req2,req11,req21
      character(len=BUFSIZE) :: whoami
      character(len=BUFSIZE) :: buff
      write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '


      ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;

      do i=1,Buffer%SendSizeUP
         Buffer%SendUp(i)  =HwiresMPI%CurrentSegment(HwiresMPI%MPIUpSharedCurrentSegment(i)%EquivalentIndex)%Current
      end do
      do i=1,Buffer%SendSizeDown
         Buffer%SendDown(i)=HwiresMPI%CurrentSegment(HwiresMPI%MPIDownSharedCurrentSegment(i)%EquivalentIndex)%Current
      end do

      !
      if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0)) & !syncUp
      call MPI_IRECV (Buffer%RecUp(1),  &
      Buffer%RecSizeUp, REALSIZE_WIRES, layoutnumber+1_4, 1_4, SUBCOMM_MPI, req1,  ierr5)
      if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0)) & !syncUp
      call MPI_ISEND (Buffer%SendUp(1), &
      Buffer%SendSizeUp, REALSIZE_WIRES, layoutnumber+1_4, 2_4, SUBCOMM_MPI, req11,  ierr6)
      if ((layoutnumber/=0    ).and.(Buffer%SendSizeDown/=0)) & !syncDown
      call MPI_ISEND (Buffer%SendDown(1), &
      Buffer%SendSizeDown, REALSIZE_WIRES, layoutnumber-1_4, 1_4, SUBCOMM_MPI, req2,  ierr7)
      if ((layoutnumber/=0    ).and.(Buffer%RecSizeDown/=0)) & !syncDown
      call MPI_IRECV (Buffer%RecDown(1), &
      Buffer%RecSizeDown, REALSIZE_WIRES, layoutnumber-1_4, 2_4, SUBCOMM_MPI, req21,  ierr8)

      !
      if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0))    call MPI_WAIT(req1 ,status1,ierr9)
      if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0))   call MPI_WAIT(req11,status1,ierr10)
      if ((layoutnumber/=0     ).and.(Buffer%SendSizeDown/=0)) call MPI_WAIT(req2 ,status2,ierr10)
      if ((layoutnumber/=0     ).and.(Buffer%RecSizeDown/=0))  call MPI_WAIT(req21,status2,ierr10)
      !

      do i=1,Buffer%RecSizeDown
         HwiresMPI%CurrentSegment(HwiresMPI%MPIDownNeededCurrentSegment(i)%EquivalentIndex)%Current=Buffer%RecDown(i)
      end do
      do i=1,Buffer%RecSizeUp
         HwiresMPI%CurrentSegment(HwiresMPI%MPIUpNeededCurrentSegment(i)%EquivalentIndex)%Current  =Buffer%RecUp(i)
      end do
      !
      !call MPI_Barrier(SUBCOMM_MPI,ierr12)
      !careful, not everyone enters here and therefore the barrier creates a deadlock
      !
      if ((layoutnumber/=0    ).and.(ierr1+ierr2+ierr3+ierr4 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr1,ierr2,ierr3,ierr4',LAYOUTNUMBER+1_4,ierr1,ierr2,ierr3,ierr4
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if ((layoutnumber/=num_procs-1).and.(ierr5+ierr6+ierr7+ierr8 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr5,ierr6,ierr7,ierr8',LAYOUTNUMBER+1_4,ierr5,ierr6,ierr7,ierr8
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if (ierr9+ierr10+ierr11+ierr12 /= 0) then
         write(buff,*) 'FLUSHMPI ierr9,ierr10,ierr11,ierr12',LAYOUTNUMBER+1_4,ierr9,ierr10,ierr11,ierr12
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      return
   end subroutine newFlushWiresMPI



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FLUSH WIRE additional info DATA
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine FlushWiresMPIorigindexInfo(layoutnumber,num_procs)
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      integer(kind=4) :: ierr1=0,ierr2=0,ierr3=0,ierr4=0,ierr5=0,ierr6=0,ierr7=0,ierr8=0,ierr9=0,ierr10=0,ierr11=0,ierr12=0,i
      integer :: status1(MPI_STATUS_SIZE),status2(MPI_STATUS_SIZE)
      integer :: req1,req2,req11,req21
      character(len=BUFSIZE) :: whoami
      character(len=BUFSIZE) :: buff
      write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '


      ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;

      do i=1,Buffer%SendSizeUP
         Buffer%SendUp(i)  =HwiresMPI%MPIUpChargeNode(i)%MPIsharedCurrent%origindex * 1.0_RKIND_WIRES
      end do
      do i=1,Buffer%SendSizeDown
         Buffer%SendDown(i)=HwiresMPI%MPIDownChargeNode(i)%MPIsharedCurrent%origindex * 1.0_RKIND_WIRES
      end do

      !
      if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0)) & !syncUp
      call MPI_IRECV (Buffer%RecUp(1),  &
      Buffer%RecSizeUp, REALSIZE_WIRES, layoutnumber+1_4, 1_4, SUBCOMM_MPI, req1,  ierr5)
      if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0)) & !syncUp
      call MPI_ISEND (Buffer%SendUp(1), &
      Buffer%SendSizeUp, REALSIZE_WIRES, layoutnumber+1_4, 2_4, SUBCOMM_MPI, req11,  ierr6)
      if ((layoutnumber/=0    ).and.(Buffer%SendSizeDown/=0)) & !syncDown
      call MPI_ISEND (Buffer%SendDown(1), &
      Buffer%SendSizeDown, REALSIZE_WIRES, layoutnumber-1_4, 1_4, SUBCOMM_MPI, req2,  ierr7)
      if ((layoutnumber/=0    ).and.(Buffer%RecSizeDown/=0)) & !syncDown
      call MPI_IRECV (Buffer%RecDown(1), &
      Buffer%RecSizeDown, REALSIZE_WIRES, layoutnumber-1_4, 2_4, SUBCOMM_MPI, req21,  ierr8)

      !
      if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0))    call MPI_WAIT(req1 ,status1,ierr9)
      if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0))   call MPI_WAIT(req11,status1,ierr10)
      if ((layoutnumber/=0     ).and.(Buffer%SendSizeDown/=0)) call MPI_WAIT(req2 ,status2,ierr10)
      if ((layoutnumber/=0     ).and.(Buffer%RecSizeDown/=0))  call MPI_WAIT(req21,status2,ierr10)
      !

      do i=1,Buffer%RecSizeDown
         HwiresMPI%MPIDownNeededCurrentSegment(i)%origindex=nINT(Buffer%RecDown(i))
      end do
      do i=1,Buffer%RecSizeUp
         HwiresMPI%MPIUpNeededCurrentSegment(i)%origindex  =nINT(Buffer%RecUp(i))
      end do
      !
      !call MPI_Barrier(SUBCOMM_MPI,ierr12)
      !careful, not everyone enters here and therefore the barrier creates a deadlock
      !
      if ((layoutnumber/=0    ).and.(ierr1+ierr2+ierr3+ierr4 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr1,ierr2,ierr3,ierr4',LAYOUTNUMBER+1_4,ierr1,ierr2,ierr3,ierr4
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if ((layoutnumber/=num_procs-1).and.(ierr5+ierr6+ierr7+ierr8 /= 0)) then
         write(buff,*) 'FLUSHMPI ierr5,ierr6,ierr7,ierr8',LAYOUTNUMBER+1_4,ierr5,ierr6,ierr7,ierr8
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      if (ierr9+ierr10+ierr11+ierr12 /= 0) then
         write(buff,*) 'FLUSHMPI ierr9,ierr10,ierr11,ierr12',LAYOUTNUMBER+1_4,ierr9,ierr10,ierr11,ierr12
         call log_msg(LOG_FATAL, 'MPI', buff)
      end if
      return
   end subroutine

   !!!!!!!!!


   !deprecated
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!! FLUSH WIRE DATA
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!subroutine FlushWiresMPI(layoutnumber,num_procs)
   !!!integer(kind=4), intent(in) :: layoutnumber,num_procs
   !!!integer(kind=4) :: ierr1=0,ierr2=0,ierr3=0,ierr4=0,ierr5=0,ierr6=0,ierr7=0,ierr8=0,ierr9=0,ierr10=0,ierr11=0,ierr12=0
   !!!integer(kind=4) :: status1(MPI_STATUS_SIZE,1 : 2),status2(MPI_STATUS_SIZE,1 : 2),i
   !!!integer(kind=4) :: req1,req2,req11,req21
   !!!character(len=BUFSIZE) :: whoami
   !!!write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '
   !!!
   !!!
   !!!ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;
   !!!
   !!!do i=1,Buffer%SendSizeUP
   !!!   Buffer%SendUp(i)  =HwiresMPI%MPIUpChargeNode(i)%MPIsharedCurrent%Current
   !!!end do
   !!!do i=1,Buffer%SendSizeDown
   !!!    Buffer%SendDown(i)=HwiresMPI%MPIDownChargeNode(i)%MPIsharedCurrent%Current
   !!!end do
   !!!
   !!!!
   !!!if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0)) & !syncUp
   !!!    call MPI_IRECV (Buffer%RecUp(1),  &
   !!!                    Buffer%RecSizeUp, REALSIZE_wires, layoutnumber+1_4, 1_4, SUBCOMM_MPI, req1,  ierr5)
   !!!if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0)) & !syncUp
   !!!    call MPI_ISEND (Buffer%SendUp(1), &
   !!!                    Buffer%SendSizeUp, REALSIZE_wires, layoutnumber+1_4, 2_4, SUBCOMM_MPI, req11,  ierr6)
   !!!if ((layoutnumber/=0    ).and.(Buffer%SendSizeDown/=0)) & !syncDown
   !!!    call MPI_ISEND (Buffer%SendDown(1), &
   !!!                    Buffer%SendSizeDown, REALSIZE_wires, layoutnumber-1_4, 1_4, SUBCOMM_MPI, req2,  ierr7)
   !!!if ((layoutnumber/=0    ).and.(Buffer%RecSizeDown/=0)) & !syncDown
   !!!    call MPI_IRECV (Buffer%RecDown(1), &
   !!!                    Buffer%RecSizeDown, REALSIZE_wires, layoutnumber-1_4, 2_4, SUBCOMM_MPI, req21,  ierr8)
   !!!
   !!!!
   !!!if ((layoutnumber/=num_procs-1).and.(Buffer%RecSizeUp/=0))    call MPI_WAIT(req1 ,status1,ierr9)
   !!!if ((layoutnumber/=num_procs-1).and.(Buffer%SendSizeUp/=0))   call MPI_WAIT(req11,status1,ierr10)
   !!!if ((layoutnumber/=0     ).and.(Buffer%SendSizeDown/=0)) call MPI_WAIT(req2 ,status2,ierr10)
   !!!if ((layoutnumber/=0     ).and.(Buffer%RecSizeDown/=0))  call MPI_WAIT(req21,status2,ierr10)
   !!!!
   !!!
   !!!do i=1,Buffer%RecSizeDown
   !!!!   print *,whoami,'setting down',i,'ijk', &
   !!!!   HwiresMPI%MPIDownNeededCurrentSegment(i)%i, &
   !!!!   HwiresMPI%MPIDownNeededCurrentSegment(i)%j, &
   !!!!   HwiresMPI%MPIDownNeededCurrentSegment(i)%k, &
   !!!!   HwiresMPI%MPIDownNeededCurrentSegment(i)%tipofield, 'to',Buffer%RecDown(i)
   !!!    HwiresMPI%MPIDownNeededCurrentSegment(i)%Current=Buffer%RecDown(i)
   !!!end do
   !!!do i=1,Buffer%RecSizeUp
   !!!!   print *,whoami,'setting up',i,'ijk', &
   !!!!   HwiresMPI%MPIUpNeededCurrentSegment(i)%i, &
   !!!!   HwiresMPI%MPIUpNeededCurrentSegment(i)%j, &
   !!!!   HwiresMPI%MPIUpNeededCurrentSegment(i)%k, &
   !!!!   HwiresMPI%MPIUpNeededCurrentSegment(i)%tipofield,' to',Buffer%RecUp(i)
   !!!    HwiresMPI%MPIUpNeededCurrentSegment(i)%Current  =Buffer%RecUp(i)
   !!!end do
   !!!!
   !!!!call MPI_Barrier(SUBCOMM_MPI,ierr12)
   !!!!careful, not everyone enters here and therefore the barrier creates a deadlock
   !!!!
   !!!if ((layoutnumber/=0    ).and.(ierr1+ierr2+ierr3+ierr4 /= 0)) &
   !!!      call StopOnError(layoutnumber,num_procs,'FLUSHMPI ierr1,ierr2,ierr3,ierr4',LAYOUTNUMBER+1_4,ierr1,ierr2,ierr3,ierr4)
   !!!if ((layoutnumber/=num_procs-1).and.(ierr5+ierr6+ierr7+ierr8 /= 0)) &
   !!!      call StopOnError(layoutnumber,num_procs,'FLUSHMPI ierr5,ierr6,ierr7,ierr8',LAYOUTNUMBER+1_4,ierr5,ierr6,ierr7,ierr8)
   !!!if (ierr9+ierr10+ierr11+ierr12 /= 0) &
   !!!      call StopOnError(layoutnumber,num_procs,'FLUSHMPI ierr9,ierr10,ierr11,ierr12',LAYOUTNUMBER+1_4,ierr9,ierr10,ierr11,ierr12)
   !!!return
   !!!end subroutine FlushWiresMPI
   !!!!
   !!!!


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! new routine: works without the MediaMatrix Info
   ! supports multiwires
   !ADJUSTS THE WIRE DATA NEEDED FOR TRANSVER
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! FLUSH WIRE DATA
   !! it is not used. detected and commented 260815 bug gra_simple.nfde in the mpi sync of wires that fold over themselves and share coincident stretches
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!subroutine newFlushWiresMPIindexmedInfo(layoutnumber,num_procs)
   !!!   integer(kind=4) :: ierr1=0,ierr2=0,ierr3=0,ierr4=0,ierr5=0,ierr6=0,ierr7=0,ierr8=0,ierr9=0,ierr10=0,ierr11=0,ierr12=0
   !!!   integer(kind=4) :: status1(MPI_STATUS_SIZE,1 : 2),status2(MPI_STATUS_SIZE,1 : 2)
   !!!   integer(kind=4), intent(in) :: layoutnumber,num_procs
   !!!   integer(kind=4) :: req1,req2,req11,req21
   !!!   character(len=BUFSIZE) :: whoami
   !!!   character(len=BUFSIZE) :: buff
   !!!   write(whoami,'(a,i5,a,i5,a)') '(',layoutnumber+1,'/',num_procs,') '
   !!!
   !!!
   !!!   ierr1=0;ierr2=0;ierr3=0;ierr4=0;ierr5=0;ierr6=0;ierr7=0;ierr8=0;ierr9=0;ierr10=0;ierr11=0;ierr12=0;
   !!!
   !!!   !
   !!!   if ((layoutnumber/=num_procs-1).and.(ibuffer%RecSizeUp/=0)) & !syncUp
   !!!   call MPI_IRECV (ibuffer%RecUp(1),  &
   !!!   ibuffer%RecSizeUp,  MPI_INTEGER, layoutnumber+1_4, 1_4, SUBCOMM_MPI, req1,  ierr5)
   !!!   if ((layoutnumber/=num_procs-1).and.(ibuffer%SendSizeUp/=0)) & !syncUp
   !!!   call MPI_ISEND (ibuffer%SendUp(1), &
   !!!   ibuffer%SendSizeUp, MPI_INTEGER, layoutnumber+1_4, 2_4, SUBCOMM_MPI, req11,  ierr6)
   !!!   if ((layoutnumber/=0    ).and.(ibuffer%SendSizeDown/=0)) & !syncDown
   !!!   call MPI_ISEND (ibuffer%SendDown(1), &
   !!!   ibuffer%SendSizeDown, MPI_INTEGER, layoutnumber-1_4, 1_4, SUBCOMM_MPI, req2,  ierr7)
   !!!   if ((layoutnumber/=0    ).and.(ibuffer%RecSizeDown/=0)) & !syncDown
   !!!   call MPI_IRECV (ibuffer%RecDown(1), &
   !!!   ibuffer%RecSizeDown, MPI_INTEGER, layoutnumber-1_4, 2_4, SUBCOMM_MPI, req21,  ierr8)
   !!!
   !!!   !
   !!!   if ((layoutnumber/=num_procs-1).and.(ibuffer%RecSizeUp/=0))    call MPI_WAIT(req1 ,status1,ierr9)
   !!!   if ((layoutnumber/=num_procs-1).and.(ibuffer%SendSizeUp/=0))   call MPI_WAIT(req11,status1,ierr10)
   !!!   if ((layoutnumber/=0     ).and.(ibuffer%SendSizeDown/=0)) call MPI_WAIT(req2 ,status2,ierr10)
   !!!   if ((layoutnumber/=0     ).and.(ibuffer%RecSizeDown/=0))  call MPI_WAIT(req21,status2,ierr10)
   !!!   !
   !!!
   !!!   !
   !!!   !call MPI_Barrier(SUBCOMM_MPI,ierr12)
   !!!   !careful, not everyone enters here and therefore the barrier creates a deadlock
   !!!   !
   !!!   if ((layoutnumber/=0    ).and.(ierr1+ierr2+ierr3+ierr4 /= 0)) then
   !!!      write(buff,*) 'FLUSHMPI ierr1,ierr2,ierr3,ierr4',LAYOUTNUMBER+1_4,ierr1,ierr2,ierr3,ierr4
   !!!      call stoponerror (layoutnumber,num_procs,buff)
   !!!   end if
   !!!   if ((layoutnumber/=num_procs-1).and.(ierr5+ierr6+ierr7+ierr8 /= 0)) then
   !!!      write(buff,*) 'FLUSHMPI ierr5,ierr6,ierr7,ierr8',LAYOUTNUMBER+1_4,ierr5,ierr6,ierr7,ierr8
   !!!      call stoponerror (layoutnumber,num_procs,buff)
   !!!   end if
   !!!   if (ierr9+ierr10+ierr11+ierr12 /= 0) then
   !!!      write(buff,*) 'FLUSHMPI ierr9,ierr10,ierr11,ierr12',LAYOUTNUMBER+1_4,ierr9,ierr10,ierr11,ierr12
   !!!      call stoponerror (layoutnumber,num_procs,buff)
   !!!   end if
   !!!   return
   !!!end subroutine newFlushWiresMPIindexmedInfo

   subroutine InitExtraFlushMPI (layoutnumber,sggsweep,sggalloc,med,nummed,sggmiez,sggMiHz)
      type(XYZlimit_t), dimension(1:6) :: sggalloc,sggsweep
      integer(kind=4) :: layoutnumber
      integer(kind=INTEGERSIZEOFMEDIAMATRICES), intent(in) :: &
      sggMiEz(sggalloc(IEZ)%XI : sggalloc(IEZ)%XE,sggalloc(IEZ)%YI : sggalloc(IEZ)%YE,sggalloc(IEZ)%ZI : sggalloc(IEZ)%ZE), &
      sggMiHz(sggalloc(IHZ)%XI : sggalloc(IHZ)%XE,sggalloc(IHZ)%YI : sggalloc(IHZ)%YE,sggalloc(IHZ)%ZI : sggalloc(IHZ)%ZE)

      integer(kind=4) :: j1,i1,jmed
      integer(kind=4) , intent(in) :: nummed
      type(MediaData_t), dimension(0:NumMed), intent(in) :: med

      !thanks to overlapping of media matrix to detect media
      !an anistropic boundary will be detected both by the upper and the lower layouts
      !regardless of what happened with the wires (I think this formulation would not pass either with
      !the wires, but I have not touched it)
      FlushExtraInfoDown=.false.
      FlushExtraInfoUp  =.false.

      !is enough to check Ez and Hz

      do jmed=1,NumMed
         if(Med(jmed)%Is%Anisotropic) then
            !!!Ez
            do j1=sggsweep(IEZ)%YI,sggsweep(IEZ)%YE
               do i1=sggsweep(IEZ)%XI,sggsweep(IEZ)%XE
                  if ((sggMiEz(i1,j1,   comZ)) == jmed)   then
                     FlushExtraInfoDown=.true.
                  end if
                  if ((sggMiEz(i1,j1,-1+comZ)) == jmed)   then
                     FlushExtraInfoDown=.true.
                  end if
                  if ((sggMiEz(i1,j1,   finZ)) == jmed)   then
                     FlushExtraInfoUp  =.true.
                  end if
                  if ((sggMiEz(i1,j1, 1+finZ)) == jmed)   then
                     FlushExtraInfoUp  =.true.
                  end if
               end do
            end do
            !!!Hz
            do j1=sggsweep(IHZ)%YI,sggsweep(IHZ)%YE
               do i1=sggsweep(IHZ)%XI,sggsweep(IHZ)%XE
                  if ((sggMiHz(i1,j1,   comZ)) == jmed)   then
                     FlushExtraInfoDown=.true.
                  end if
                  if ((sggMiHz(i1,j1, 1+comZ)) == jmed)   then
                     FlushExtraInfoDown=.true.
                  end if
                  if ((sggMiHz(i1,j1, 1+finZ)) == jmed)  then
                      FlushExtraInfoUp  =.true.
                  end if
                  if ((sggMiHz(i1,j1, 2+finZ)) == jmed)  then
                      FlushExtraInfoUp  =.true.
                  end if
               end do
            end do
         end if
         if(Med(jmed)%Is%SGBC .or. Med(jmed)%Is%Multiport .or. Med(jmed)%Is%AnisMultiport) then
            !!!Hz
            do j1=sggsweep(IHZ)%YI,sggsweep(IHZ)%YE
               do i1=sggsweep(IHZ)%XI,sggsweep(IHZ)%XE
                  if ((sggMiHz(i1,j1,   comZ)) == jmed) then
                     FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 1+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
                  !I think this is not necessary for ss multiports but I do not think it loads much and I do not know if Ian needs it
                  !I leave it as a precaution
                  if ((sggMiHz(i1,j1, 1+comZ)) == jmed) then
                       FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 2+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
               end do
            end do
         end if
      end do

!      print *,'----> layout,FlushExtraInfoDown,FlushExtraInfoUp',layoutnumber,FlushExtraInfoDown,FlushExtraInfoUp
      return

   end subroutine InitExtraFlushMPI



   !!!!!!!!Cray stuff



   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! INITIALIZES THE BOUNDS AND SIZES TO COMMUNICATE
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine InitMPI_Cray( layoutnumber, num_procs, sggsweep, sggalloc, PBCDown, PBCUp, &
   Ex, Ey, Ez, Hx, Hy, Hz)
      !---------------- inputs -----------------------------------------------------------------------
      type(XYZlimit_t), dimension(1: 6), intent(in) :: sggalloc, sggsweep
      real(kind = RKIND), intent(in), target :: &
      Hx(sggalloc(IHX)%XI: sggalloc(IHX)%XE, sggalloc(IHX)%YI: sggalloc(IHX)%YE, sggalloc(IHX)%ZI: sggalloc(IHX)%ZE), &
      Hy(sggalloc(IHY)%XI: sggalloc(IHY)%XE, sggalloc(IHY)%YI: sggalloc(IHY)%YE, sggalloc(IHY)%ZI: sggalloc(IHY)%ZE), &
      Hz(sggalloc(IHZ)%XI: sggalloc(IHZ)%XE, sggalloc(IHZ)%YI: sggalloc(IHZ)%YE, sggalloc(IHZ)%ZI: sggalloc(IHZ)%ZE)
      real(kind=RKIND)   , intent(in),target :: &
      Ex(sggalloc(IEX)%XI: sggalloc(IEX)%XE, sggalloc(IEX)%YI: sggalloc(IEX)%YE, sggalloc(IEX)%ZI: sggalloc(IEX)%ZE), &
      Ey(sggalloc(IEY)%XI: sggalloc(IEY)%XE, sggalloc(IEY)%YI: sggalloc(IEY)%YE, sggalloc(IEY)%ZI: sggalloc(IEY)%ZE), &
      Ez(sggalloc(IEZ)%XI: sggalloc(IEZ)%XE, sggalloc(IEZ)%YI: sggalloc(IEZ)%YE, sggalloc(IEZ)%ZI: sggalloc(IEZ)%ZE)
      integer(kind = 4), intent(in) :: layoutnumber, num_procs
      logical, intent(in) :: PBCDown, PBCUp
      !---------------- local variables ------------------------------------------------------------
      type(t_databuf_t), pointer :: databufH, databufE
      !---------------- starts InitMPI_Cray ---------------------------------------------------------
      !not necessary at this moment since nothing is read at this mmoment
      ExXI=sggalloc(IEX)%XI
      ExXE=sggalloc(IEX)%XE
      EyXI=sggalloc(IEY)%XI
      EyXE=sggalloc(IEY)%XE
      EzXI=sggalloc(IEZ)%XI
      EzXE=sggalloc(IEZ)%XE
      !--->
      ExYI=sggalloc(IEX)%YI
      ExYE=sggalloc(IEX)%YE
      EyYI=sggalloc(IEY)%YI
      EyYE=sggalloc(IEY)%YE
      EzYI=sggalloc(IEZ)%YI
      EzYE=sggalloc(IEZ)%YE
      !--->
      HxXI=sggalloc(IHX)%XI
      HxXE=sggalloc(IHX)%XE
      HyXI=sggalloc(IHY)%XI
      HyXE=sggalloc(IHY)%XE
      HzXI=sggalloc(IHZ)%XI
      HzXE=sggalloc(IHZ)%XE
      !--->
      HxYI=sggalloc(IHX)%YI
      HxYE=sggalloc(IHX)%YE
      HyYI=sggalloc(IHY)%YI
      HyYE=sggalloc(IHY)%YE
      HzYI=sggalloc(IHZ)%YI
      HzYE=sggalloc(IHZ)%YE
      !--->
      sizeEx=(ExXE-ExXI+1)*(ExYE-ExYI+1)
      sizeEy=(EyXE-EyXI+1)*(EyYE-EyYI+1)
      sizeEz=(EzXE-EzXI+1)*(EzYE-EzYI+1)
      !--->
      sizeHx=(HxXE-HxXI+1)*(HxYE-HxYI+1)
      sizeHy=(HyXE-HyXI+1)*(HyYE-HyYI+1)
      sizeHz=(HzXE-HzXI+1)*(HzYE-HzYI+1)
      !--->
      ComZ=sggsweep(IHX)%ZI !both Hx and Hy coincide in this
      FinZ=sggsweep(IHX)%ZE
      !--->
      !jag: bug Antares more than 65295 steps
      databuf_SetH%syncUp = layoutnumber /= (num_procs-1)
      databuf_SetH%pbcUp = (layoutnumber == (num_procs-1)) .and. PBCUp
      databufH => databuf_SetH%databuf_Up
      databufE => databuf_SetE%databuf_Up
      databufH%FlushExtraInfo = .FALSE. !later overriden by the anisotropic MPI init
      if(databuf_SetH%syncUp .OR. databuf_SetH%pbcUp) then
         databufH%sizex = sizeHx
         databufH%sizey = sizeHy
         databufH%sizez = -1
         !--->
         databufH%buf_x_rx => Hx(HxXI: HxXE, HxYI: HxYE, finZ+1)
         databufH%buf_x_tx => Hx(HxXI: HxXE, HxYI: HxYE, finZ)
         databufH%buf_y_rx => Hy(HyXI: HyXE, HyYI: HyYE, finZ+1)
         databufH%buf_y_tx => Hy(HyXI: HyXE, HyYI: HyYE, finZ)
         databufH%buf_z_rx => null()
         databufH%buf_z_tx => null()
         !--->
         databufE%sizex = -1
         databufE%sizey = -1
         databufE%sizez = -1
         !--->
         databufE%buf_z_rx => null()
         databufE%buf_z_tx => null()
         databufE%buf_x_rx => null()
         databufE%buf_x_tx => null()
         databufE%buf_y_rx => null()
         databufE%buf_y_tx => null()
         !--->
         if(databuf_SetH%pbcUp) then
            databufH%ip_target = 0
            databufE%ip_target = 0
         else
            databufH%ip_target = layoutnumber + 1
            databufE%ip_target = layoutnumber + 1
         end if
      else
         databufH%ip_target = -1
         !--->
         databufH%sizex = -1
         databufH%sizey = -1
         databufH%sizez = -1
         !--->
         databufH%buf_x_tx => null()
         databufH%buf_y_tx => null()
         databufH%buf_x_rx => null()
         databufH%buf_y_rx => null()
         databufH%buf_z_tx => null()
         databufH%buf_z_rx => null()
         !--->
         databufE%ip_target = -1
         !--->
         databufE%sizex = -1
         databufE%sizey = -1
         databufE%sizez = -1
         !--->
         databufE%buf_z_rx => null()
         databufE%buf_z_tx => null()
         databufE%buf_x_rx => null()
         databufE%buf_x_tx => null()
         databufE%buf_y_rx => null()
         databufE%buf_y_tx => null()
      end if
      !-----------------------------------------------------> DW
      databuf_SetH%syncDown = layoutnumber/=0
      databuf_SetH%pbcDown = (layoutnumber==0).and. PBCDown
      databufH => databuf_SetH%databuf_Down
      databufE => databuf_SetE%databuf_Down
      databufH%FlushExtraInfo = .FALSE. !later overriden by the anisotropic MPI init
      if(databuf_SetH%syncDown .OR. databuf_SetH%pbcDown) then
         databufH%sizex = sizeHx
         databufH%sizey = sizeHy
         databufH%sizez = -1
         !--->
         databufH%buf_x_tx => Hx(HxXI: HxXE, HxYI: HxYE, comZ)
         databufH%buf_x_rx => Hx(HxXI: HxXE, HxYI: HxYE, comZ-1)
         databufH%buf_y_tx => Hy(HyXI: HyXE, HyYI: HyYE, comZ)
         databufH%buf_y_rx => Hy(HyXI: HyXE, HyYI: HyYE, comZ-1)
         databufH%buf_z_rx => null()
         databufH%buf_z_tx => null()
         !--->
         databufE%sizex = -1
         databufE%sizey = -1
         databufE%sizez = -1
         !--->
         databufE%buf_z_rx => null()
         databufE%buf_z_tx => null()
         databufE%buf_x_rx => null()
         databufE%buf_x_tx => null()
         databufE%buf_y_rx => null()
         databufE%buf_y_tx => null()
         !--->
         if(databuf_SetH%pbcDown) then
            databufH%ip_target = num_procs-1
            databufE%ip_target = num_procs-1
         else
            databufH%ip_target = layoutnumber - 1
            databufE%ip_target = layoutnumber - 1
         end if
      else
         databufH%ip_target = -1
         !--->
         databufH%sizex = -1
         databufH%sizey = -1
         databufH%sizez = -1
         !--->
         databufH%buf_x_tx => null()
         databufH%buf_y_tx => null()
         databufH%buf_x_rx => null()
         databufH%buf_y_rx => null()
         databufH%buf_z_tx => null()
         databufH%buf_z_rx => null()
         !--->
         databufE%ip_target = -1
         !--->
         databufE%sizex = -1
         databufE%sizey = -1
         databufE%sizez = -1
         !--->
         databufE%buf_z_rx => null()
         databufE%buf_z_tx => null()
         databufE%buf_x_rx => null()
         databufE%buf_x_tx => null()
         databufE%buf_y_rx => null()
         databufE%buf_y_tx => null()
      end if
      !---------------- ends InitMPI_Cray -----------------------------------------------------------
      return
   end subroutine InitMPI_Cray
   subroutine wait_requests_timed(reqs, peer)
   !Waits for the requests without blocking forever: a neighbour that stops answering aborts the run.
   !shortcut: busy polling keeps one core at 100% while waiting, as the blocking wait did, add a short sleep between polls if idle CPU matters.
      integer, dimension(:), intent(inout) :: reqs
      integer, intent(in), optional :: peer
      real(kind=8) :: t0
      character(len=BUFSIZE) :: buff
      integer :: ierr
      logical :: done
      call MPI_Testall(size(reqs), reqs, done, MPI_STATUSES_IGNORE, ierr)
      if (done) return
      t0 = MPI_Wtime()
      do while (.not. done)
         call MPI_Testall(size(reqs), reqs, done, MPI_STATUSES_IGNORE, ierr)
         if (.not. done .and. MPI_Wtime() - t0 > sync_timeout_s()) then
            if (present(peer)) then
               write (buff, '(a,i0,a,f0.1,a)') 'No answer from a neighbour rank ', peer, ' after ', sync_timeout_s(), &
                  ' s during the halo exchange. Set SEMBA_FDTD_SYNC_TIMEOUT_S to change the limit.'
            else
               write (buff, '(a,f0.1,a)') 'No answer from a neighbour rank after ', sync_timeout_s(), &
                  ' s during the halo exchange. Set SEMBA_FDTD_SYNC_TIMEOUT_S to change the limit.'
            end if
            call log_msg(LOG_FATAL, 'MPI', buff)
         end if
      end do
   end subroutine wait_requests_timed
   subroutine exchange_z_neighbours_real(send_up, recv_up, send_down, recv_down, layoutnumber, num_procs, tag)
   !Sends send_up to rank layoutnumber+1 and send_down to rank layoutnumber-1 and receives their
   !counterparts. Empty buffers are skipped, so both sides must agree on the sizes beforehand.
   !Messages travelling up use tag, messages travelling down use tag+1.
      real(kind=RKIND), dimension(:), contiguous, intent(in) :: send_up, send_down
      real(kind=RKIND), dimension(:), contiguous, intent(inout) :: recv_up, recv_down
      integer(kind=4), intent(in) :: layoutnumber, num_procs, tag
      integer, dimension(4) :: reqs
      integer :: n, ierr
      n = 0
      if (layoutnumber < num_procs - 1) then
         if (size(recv_up) > 0) then
            n = n + 1
            call MPI_IRECV(recv_up, size(recv_up), REALSIZE, layoutnumber + 1, tag + 1, SUBCOMM_MPI, reqs(n), ierr)
         end if
         if (size(send_up) > 0) then
            n = n + 1
            call MPI_ISEND(send_up, size(send_up), REALSIZE, layoutnumber + 1, tag, SUBCOMM_MPI, reqs(n), ierr)
         end if
      end if
      if (layoutnumber > 0) then
         if (size(recv_down) > 0) then
            n = n + 1
            call MPI_IRECV(recv_down, size(recv_down), REALSIZE, layoutnumber - 1, tag, SUBCOMM_MPI, reqs(n), ierr)
         end if
         if (size(send_down) > 0) then
            n = n + 1
            call MPI_ISEND(send_down, size(send_down), REALSIZE, layoutnumber - 1, tag + 1, SUBCOMM_MPI, reqs(n), ierr)
         end if
      end if
      if (n > 0) call wait_requests_timed(reqs(1:n))
   end subroutine exchange_z_neighbours_real

   subroutine exchange_z_neighbours_int(send_up, recv_up, send_down, recv_down, layoutnumber, num_procs, tag)
   !Integer counterpart of exchange_z_neighbours_real.
      integer(kind=4), dimension(:), contiguous, intent(in) :: send_up, send_down
      integer(kind=4), dimension(:), contiguous, intent(inout) :: recv_up, recv_down
      integer(kind=4), intent(in) :: layoutnumber, num_procs, tag
      integer, dimension(4) :: reqs
      integer :: n, ierr
      n = 0
      if (layoutnumber < num_procs - 1) then
         if (size(recv_up) > 0) then
            n = n + 1
            call MPI_IRECV(recv_up, size(recv_up), MPI_INTEGER, layoutnumber + 1, tag + 1, SUBCOMM_MPI, reqs(n), ierr)
         end if
         if (size(send_up) > 0) then
            n = n + 1
            call MPI_ISEND(send_up, size(send_up), MPI_INTEGER, layoutnumber + 1, tag, SUBCOMM_MPI, reqs(n), ierr)
         end if
      end if
      if (layoutnumber > 0) then
         if (size(recv_down) > 0) then
            n = n + 1
            call MPI_IRECV(recv_down, size(recv_down), MPI_INTEGER, layoutnumber - 1, tag, SUBCOMM_MPI, reqs(n), ierr)
         end if
         if (size(send_down) > 0) then
            n = n + 1
            call MPI_ISEND(send_down, size(send_down), MPI_INTEGER, layoutnumber - 1, tag + 1, SUBCOMM_MPI, reqs(n), ierr)
         end if
      end if
      if (n > 0) call wait_requests_timed(reqs(1:n))
   end subroutine exchange_z_neighbours_int

   subroutine barrier_timed(comm)
   !Barrier with the same timeout as wait_requests_timed.
      integer, intent(in) :: comm
      integer, dimension(1) :: req
      integer :: ierr
      call MPI_Ibarrier(comm, req(1), ierr)
      call wait_requests_timed(req)
   end subroutine barrier_timed
   real(kind=8) function sync_timeout_s()
   !Seconds to wait for a neighbour before aborting. Default 600, override with SEMBA_FDTD_SYNC_TIMEOUT_S.
      real(kind=8), save :: cached = -1.0_8
      character(len=32) :: text
      integer :: status, iostatus
      if (cached < 0.0_8) then
         cached = 600.0_8
         call get_environment_variable('SEMBA_FDTD_SYNC_TIMEOUT_S', text, status=status)
         if (status == 0) then
            read (text, *, iostat=iostatus) cached
            if (iostatus /= 0) cached = 600.0_8
         end if
      end if
      sync_timeout_s = cached
   end function sync_timeout_s
   subroutine FlushMPI_H_Cray
      !---------------- local variables ------------------------------------------------------------
      type(t_databuf_t), pointer :: databuf_Up, databuf_Down
      integer, dimension(4) :: req1, req2
      integer, dimension(2) :: req1b, req2b
      !---------------- starts FlushMPI_H -----------------------------------------------------------
      databuf_Up => databuf_SetH%databuf_Up
      databuf_Down => databuf_SetH%databuf_Down
      !------------------------------------------->
      !print *,'flush H antes ',databuf_Down%ip_target,databuf_Up%ip_target
      !
      !syncUp AND PBC !only NEEDED BY THE PERIODIC BOUNDARY CONDITIONS !no real MPI burden since all layers communicate two sets
      if(databuf_SetH%syncUp .OR. databuf_SetH%pbcUp) then
         call MPI_VAMOS_ALLA_Hup(databuf_Up, req1, req1b)
      end if
      !------------------------------------------->
      !syncDown AND PBC !only NEEDED BY THE PERIODIC BOUNDARY CONDITIONS !no real MPI burden since all layers communicate two sets
      if(databuf_SetH%syncDown .OR. databuf_SetH%pbcDown) then
         call MPI_VAMOS_ALLA_Hdown(databuf_Down, req2, req2b)
      end if
      ! jag: I check that there has been Rx of all my receptions with MPI_TEST
      ! if so I continue. I do not think there is much difference
      if(databuf_SetH%syncDown .OR. databuf_SetH%pbcDown) then
         call wait_requests_timed(req2, databuf_Down%ip_target)
         if(databuf_Down%FlushExtraInfo) then
            call wait_requests_timed(req2b, databuf_Down%ip_target)
         end if
      end if
      if(databuf_SetH%syncUp .OR. databuf_SetH%pbcUp) then
         call wait_requests_timed(req1, databuf_Up%ip_target)
         if(databuf_Up%FlushExtraInfo) then
            call wait_requests_timed(req1b, databuf_Up%ip_target)
         end if
      end if
      !   call MPI_Barrier(SUBCOMM_MPI,ierr)
      !-----------------------------------------------------------------------------------------------
      return
   contains
      subroutine MPI_VAMOS_ALLA_Hup(databufH, req, reqb)
         !---------------- inputs --------------------------------------------------------------------
         type(t_databuf_t), intent(in) :: databufH
         !---------------- outputs -------------------------------------------------------------------
         integer, dimension(4), intent(out) :: req
         integer, dimension(2), intent(out) :: reqb
         integer :: ierr
         !---------------- starts MPI_VAMOS_ALLA_Hup ------------------------------------------------
         call MPI_IRECV(databufH%buf_x_rx, databufH%sizex, REALSIZE, databufH%ip_target, 1_4, SUBCOMM_MPI, req(1), ierr)
         call MPI_ISEND(databufH%buf_x_tx, databufH%sizex, REALSIZE, databufH%ip_target, 2_4, SUBCOMM_MPI, req(2), ierr)
         call MPI_IRECV(databufH%buf_y_rx, databufH%sizey, REALSIZE, databufH%ip_target, 3_4, SUBCOMM_MPI, req(3), ierr)
         call MPI_ISEND(databufH%buf_y_tx, databufH%sizey, REALSIZE, databufH%ip_target, 4_4, SUBCOMM_MPI, req(4), ierr)
         if(databufH%FlushExtraInfo) then
            !         print *,'---fluHextraup>',layoutnumber
            call MPI_IRECV(databufH%buf_z_rx, databufH%sizez, REALSIZE, databufH%ip_target, 5_4, SUBCOMM_MPI, reqb(1), ierr)
            call MPI_ISEND(databufH%buf_z_tx, databufH%sizez, REALSIZE, databufH%ip_target, 6_4, SUBCOMM_MPI, reqb(2), ierr)
         end if
         !---------------- ends MPI_VAMOS_ALLA_Hup --------------------------------------------------
         return
      end subroutine MPI_VAMOS_ALLA_Hup
      !***********************************************************************************************
      subroutine MPI_VAMOS_ALLA_Hdown(databufH, req, reqb)
         !---------------- inputs --------------------------------------------------------------------
         type(t_databuf_t), intent(in) :: databufH
         !---------------- outputs -------------------------------------------------------------------
         integer, dimension(4), intent(out) :: req
         integer, dimension(2), intent(out) :: reqb
         integer :: ierr
         !---------------- starts MPI_VAMOS_ALLA_Hdown ----------------------------------------------
         call MPI_ISEND(databufH%buf_x_tx, databufH%sizex, REALSIZE, databufH%ip_target, 1_4, SUBCOMM_MPI, req(1), ierr)
         call MPI_IRECV(databufH%buf_x_rx, databufH%sizex, REALSIZE, databufH%ip_target, 2_4, SUBCOMM_MPI, req(2), ierr)
         call MPI_ISEND(databufH%buf_y_tx, databufH%sizey, REALSIZE, databufH%ip_target, 3_4, SUBCOMM_MPI, req(3), ierr)
         call MPI_IRECV(databufH%buf_y_rx, databufH%sizey, REALSIZE, databufH%ip_target, 4_4, SUBCOMM_MPI, req(4), ierr)
         if(databufH%FlushExtraInfo) then
            !         print *,'---fluHextraup>',layoutnumber
            call MPI_ISEND(databufH%buf_z_tx, databufH%sizez, REALSIZE, databufH%ip_target, 5_4, SUBCOMM_MPI, reqb(1), ierr)
            call MPI_IRECV(databufH%buf_z_rx, databufH%sizez, REALSIZE, databufH%ip_target, 6_4, SUBCOMM_MPI, reqb(2), ierr)
         end if
         !---------------- ends MPI_VAMOS_ALLA_Hdown ------------------------------------------------
         return
      end subroutine MPI_VAMOS_ALLA_Hdown
      !---------------- ends FlushMPI_H -------------------------------------------------------------
   end subroutine FlushMPI_H_Cray
   !**************************************************************************************************
   subroutine FlushMPI_E_Cray
      !---------------- local variables ------------------------------------------------------------
      type(t_databuf_t), pointer :: databuf_Up, databuf_Down
      integer, dimension(2) :: req1, req2
      integer, dimension(4) :: req1b, req2b
      !---------------- starts FlushMPI_E -----------------------------------------------------------
      databuf_Up => databuf_SetE%databuf_Up
      databuf_Down => databuf_SetE%databuf_Down
      !------------------------------------------->
      !print *,'entrando en flush E antes up'
      if(databuf_SetE%syncUp .OR. databuf_SetE%pbcUp .or. databuf_up%FlushExtraInfo) then
         ! print *,'flush E antes up',databuf_Up%ip_target,databuf_Up%ip_target
         call MPI_VAMOS_ALLA_Eup(databuf_Up, req1, req1b)
      end if
      !------------------------------------------->
      if(databuf_SetE%syncDown .OR. databuf_SetE%pbcDown .or. databuf_down%FlushExtraInfo) then
         ! print *,'flush E antes down',databuf_Down%ip_target,databuf_Down%ip_target
         call MPI_VAMOS_ALLA_Edown(databuf_Down, req2, req2b)
      end if
      !------------------------------------------->
      if(databuf_SetE%syncDown .OR. databuf_SetE%pbcDown .or. databuf_down%FlushExtraInfo) then
         if(databuf_Down%FlushExtraInfo) then
            call wait_requests_timed(req2, databuf_Down%ip_target)
            call wait_requests_timed(req2b, databuf_Down%ip_target)
         end if
      end if
      if(databuf_SetE%syncUp .OR. databuf_SetE%pbcUp .or. databuf_up%FlushExtraInfo) then
         if(databuf_Up%FlushExtraInfo) then
            call wait_requests_timed(req1, databuf_Up%ip_target)
            call wait_requests_timed(req1b, databuf_Up%ip_target)
         end if
      end if
      !   call MPI_Barrier(SUBCOMM_MPI,ierr)
      !-----------------------------------------------------------------------------------------------
      return
   contains
      subroutine MPI_VAMOS_ALLA_Eup(databufE, req, reqb)
         !---------------- inputs --------------------------------------------------------------------
         type(t_databuf_t), intent(in) :: databufE
         !---------------- outputs -------------------------------------------------------------------
         integer, dimension(2), intent(out) :: req
         integer, dimension(4), intent(out) :: reqb
         integer :: ierr
         !---------------- starts MPI_VAMOS_ALLA_Eup ------------------------------------------------
         if(databufE%FlushExtraInfo) then
            !print *,'---fluEextraup>'
            call MPI_IRECV(databufE%buf_z_rx, databufE%sizez, REALSIZE, databufE%ip_target, 1_4, SUBCOMM_MPI, req(1), ierr)
            call MPI_ISEND(databufE%buf_z_tx, databufE%sizez, REALSIZE, databufE%ip_target, 2_4, SUBCOMM_MPI, req(2), ierr)
            !
            call MPI_IRECV(databufE%buf_x_rx, databufE%sizex, REALSIZE, databufE%ip_target, 3_4, SUBCOMM_MPI, reqb(1), ierr)
            call MPI_ISEND(databufE%buf_x_tx, databufE%sizex, REALSIZE, databufE%ip_target, 4_4, SUBCOMM_MPI, reqb(2), ierr)
            call MPI_IRECV(databufE%buf_y_rx, databufE%sizey, REALSIZE, databufE%ip_target, 5_4, SUBCOMM_MPI, reqb(3), ierr)
            call MPI_ISEND(databufE%buf_y_tx, databufE%sizey, REALSIZE, databufE%ip_target, 6_4, SUBCOMM_MPI, reqb(4), ierr)
         end if
         !---------------- ends MPI_VAMOS_ALLA_Eup --------------------------------------------------
         return
      end subroutine MPI_VAMOS_ALLA_Eup
      !***********************************************************************************************
      subroutine MPI_VAMOS_ALLA_Edown(databufE, req, reqb)
         !---------------- inputs --------------------------------------------------------------------
         type(t_databuf_t), intent(in) :: databufE
         !---------------- outputs -------------------------------------------------------------------
         integer, dimension(2), intent(out) :: req
         integer, dimension(4), intent(out) :: reqb
         integer :: ierr
         !---------------- starts MPI_VAMOS_ALLA_Edown ----------------------------------------------
         if(databufE%FlushExtraInfo) then
            !print *,'---fluEextradown>'
            call MPI_ISEND(databufE%buf_z_tx, databufE%sizez, REALSIZE, databufE%ip_target, 1_4, SUBCOMM_MPI, req(1), ierr)
            call MPI_IRECV(databufE%buf_z_rx, databufE%sizez, REALSIZE, databufE%ip_target, 2_4, SUBCOMM_MPI, req(2), ierr)
            !
            call MPI_ISEND(databufE%buf_x_tx, databufE%sizex, REALSIZE, databufE%ip_target, 3_4, SUBCOMM_MPI, reqb(1), ierr)
            call MPI_IRECV(databufE%buf_x_rx, databufE%sizex, REALSIZE, databufE%ip_target, 4_4, SUBCOMM_MPI, reqb(2), ierr)
            call MPI_ISEND(databufE%buf_y_tx, databufE%sizey, REALSIZE, databufE%ip_target, 5_4, SUBCOMM_MPI, reqb(3), ierr)
            call MPI_IRECV(databufE%buf_y_rx, databufE%sizey, REALSIZE, databufE%ip_target, 6_4, SUBCOMM_MPI, reqb(4), ierr)
         end if
         !---------------- ends MPI_VAMOS_ALLA_Edown ------------------------------------------------
         return
      end subroutine MPI_VAMOS_ALLA_Edown
      !---------------- ends FlushMPI_E -------------------------------------------------------------
   end subroutine FlushMPI_E_Cray
   !**************************************************************************************************
   !--->
   subroutine InitExtraFlushMPI_Cray( layoutnumber, sggsweep, sggalloc, med, nummed, sggmiez, sggMiHz, &
   Ex, Ey, Ez, Hx, Hy, Hz,therearemurborders)
      !---------------- inputs -----------------------------------------------------------------------
      logical, intent(in) :: therearemurborders
      type(XYZlimit_t), dimension(1: 6), intent(in) :: sggalloc, sggsweep
      integer(kind = 4), intent(in) :: layoutnumber
      integer(kind = INTEGERSIZEOFMEDIAMATRICES), intent(in) :: &
      sggMiEz(sggalloc(IEZ)%XI: sggalloc(IEZ)%XE, sggalloc(IEZ)%YI: sggalloc(IEZ)%YE, sggalloc(IEZ)%ZI: sggalloc(IEZ)%ZE), &
      sggMiHz(sggalloc(IHZ)%XI: sggalloc(IHZ)%XE, sggalloc(IHZ)%YI: sggalloc(IHZ)%YE, sggalloc(IHZ)%ZI: sggalloc(IHZ)%ZE)
      real(kind=RKIND), intent(in), target :: &
      Hx(sggalloc(IHX)%XI: sggalloc(IHX)%XE, sggalloc(IHX)%YI: sggalloc(IHX)%YE, sggalloc(IHX)%ZI: sggalloc(IHX)%ZE), &
      Hy(sggalloc(IHY)%XI: sggalloc(IHY)%XE, sggalloc(IHY)%YI: sggalloc(IHY)%YE, sggalloc(IHY)%ZI: sggalloc(IHY)%ZE), &
      Hz(sggalloc(IHZ)%XI: sggalloc(IHZ)%XE, sggalloc(IHZ)%YI: sggalloc(IHZ)%YE, sggalloc(IHZ)%ZI: sggalloc(IHZ)%ZE)
      real(kind=RKIND), intent(in), target :: &
      Ex(sggalloc(IEX)%XI: sggalloc(IEX)%XE, sggalloc(IEX)%YI: sggalloc(IEX)%YE, sggalloc(IEX)%ZI: sggalloc(IEX)%ZE), &
      Ey(sggalloc(IEY)%XI: sggalloc(IEY)%XE, sggalloc(IEY)%YI: sggalloc(IEY)%YE, sggalloc(IEY)%ZI: sggalloc(IEY)%ZE), &
      Ez(sggalloc(IEZ)%XI: sggalloc(IEZ)%XE, sggalloc(IEZ)%YI: sggalloc(IEZ)%YE, sggalloc(IEZ)%ZI: sggalloc(IEZ)%ZE)
      integer(kind = 4), intent(in) :: nummed
      type(MediaData_t), dimension(0: NumMed), intent(in) :: med
      !---------------- local variables ------------------------------------------------------------
      integer(kind = 4) :: j1, i1, jmed
      type(t_databuf_t), pointer :: databufH, databufE
      !---------------- starts InitExtraFlushMPI_Cray ----------------------------------------------
      !thanks to overlapping of media matrix to detect media
      !an anistropic boundary will be detected both by the upper and the lower layouts
      !regardless of what happened with the wires (I think this formulation would not pass either with
      !the wires, but I have not touched it)
      FlushExtraInfoDown = .false.
      FlushExtraInfoUp = .false.
      !
      if (therearemurborders) then
         FlushExtraInfoDown = .true.
         FlushExtraInfoUp = .true.
      end if
      !is enough to check Ez and Hz
      do jmed = 1, NumMed
         if(Med(jmed)%Is%Anisotropic) then
            !!!Ez
            do j1 = sggsweep(IEZ)%YI, sggsweep(IEZ)%YE
               do i1=sggsweep(IEZ)%XI,sggsweep(IEZ)%XE
                  if((sggMiEz(i1, j1, comZ)) == jmed) then
                          FlushExtraInfoDown =.true.
                  end if
                  if((sggMiEz(i1, j1, -1+comZ)) == jmed) then
                       FlushExtraInfoDown =.true.
                  end if
                  if((sggMiEz(i1, j1, finZ)) == jmed)  then
                         FlushExtraInfoUp   =.true.
                  end if
                  if((sggMiEz(i1, j1, 1+finZ)) == jmed) then
                        FlushExtraInfoUp   =.true.
                  end if
               end do
            end do
            !!!Hz
            do j1=sggsweep(IHZ)%YI,sggsweep(IHZ)%YE
               do i1=sggsweep(IHZ)%XI,sggsweep(IHZ)%XE
                  if ((sggMiHz(i1,j1,   comZ)) == jmed) then
                       FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 1+comZ)) == jmed) then
                       FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 1+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
                  if ((sggMiHz(i1,j1, 2+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
               end do
            end do
         end if
         if(Med(jmed)%Is%SGBC .or. Med(jmed)%Is%Multiport .or. Med(jmed)%Is%AnisMultiport) then
            !!!Hz
            do j1=sggsweep(IHZ)%YI,sggsweep(IHZ)%YE
               do i1=sggsweep(IHZ)%XI,sggsweep(IHZ)%XE
                  if ((sggMiHz(i1,j1,   comZ)) == jmed) then
                     FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 1+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
                  !I think this is not necessary for ss multiports but I do not think it loads much and I do not know if Ian needs it
                  !I leave it as a precaution
                  if ((sggMiHz(i1,j1, 1+comZ)) == jmed) then
                       FlushExtraInfoDown  = .true.
                  end if
                  if ((sggMiHz(i1,j1, 2+finZ)) == jmed) then
                       FlushExtraInfoUp    = .true.
                  end if
               end do
            end do
         end if
      end do
      !jag bug Antares more than 65295 steps
      !print *,'------',FlushExtraInfoDown,FlushExtraInfoUp,comZ,finZ,sggMiHz(4,4,21)
      databufH => databuf_SetH%databuf_Up
      databufE => databuf_SetE%databuf_Up
      if(databuf_SetH%syncUp) then
         databufH%FlushExtraInfo = FlushExtraInfoUp
         databufE%FlushExtraInfo = FlushExtraInfoUp
         if(databufH%FlushExtraInfo) then
            databufE%sizex = sizeEx
            databufE%sizey = sizeEy
            databufE%sizez = sizeEz
            databufH%sizez = sizeHz
            databufH%buf_z_rx => Hz(HzXI: HzXE, HzYI: HzYE, finZ+2)
            databufH%buf_z_tx => Hz(HzXI: HzXE, HzYI: HzYE, finZ)
            databufE%buf_z_rx => Ez(EzXI: EzXE, EzYI: EzYE, finZ+1)
            databufE%buf_z_tx => Ez(EzXI: EzXE, EzYI: EzYE, finZ)
            databufE%buf_x_rx => Ex(ExXI: ExXE, ExYI: ExYE, finZ+2)
            databufE%buf_x_tx => Ex(ExXI: ExXE, ExYI: ExYE, finZ)
            databufE%buf_y_rx => Ey(EyXI: EyXE, EyYI: EyYE, finZ+2)
            databufE%buf_y_tx => Ey(EyXI: EyXE, EyYI: EyYE, finZ)
         end if
      end if
      !-----------------------------------------------------> DW
      databufH => databuf_SetH%databuf_Down
      databufE => databuf_SetE%databuf_Down
      if(databuf_SetH%syncDown) then
         databufH%FlushExtraInfo = FlushExtraInfoDown
         databufE%FlushExtraInfo = FlushExtraInfoDown
         if(databufH%FlushExtraInfo) then
            databufE%sizex = sizeEx
            databufE%sizey = sizeEy
            databufE%sizez = sizeEz
            databufH%sizez = sizeHz
            databufH%buf_z_tx => Hz(HzXI: HzXE, HzYI: HzYE, comZ+1)
            databufH%buf_z_rx => Hz(HzXI: HzXE, HzYI: HzYE, comZ-1)
            databufE%buf_z_tx => Ez(EzXI: EzXE, EzYI: EzYE, comZ)
            databufE%buf_z_rx => Ez(EzXI: EzXE, EzYI: EzYE, comZ-1)
            databufE%buf_x_tx => Ex(ExXI: ExXE, ExYI: ExYE, comZ+1)
            databufE%buf_x_rx => Ex(ExXI: ExXE, ExYI: ExYE, comZ-1)
            databufE%buf_y_tx => Ey(EyXI: EyXE, EyYI: EyYE, comZ+1)
            databufE%buf_y_rx => Ey(EyXI: EyXE, EyYI: EyYE, comZ-1)
         end if
      end if
      !---------------- ends InitExtraFlushMPI_Cray ------------------------------------------------
      return
   end subroutine InitExtraFlushMPI_Cray
  
    
#endif
   !of compilewithmpi

end module
 
module build_t_linea_mpi_m

#ifdef CompileWithMPI
   !
   use NFDETypes_m
   use Report_m, only: log_msg, LOG_ERROR

contains


    subroutine build_derived_t_linea(mesg_mpi_t_line)


    implicit none


    ! local
    integer(kind=4),parameter              :: NUMBER=2
    integer(kind=4)                        :: ierr, i
    integer(kind=4)                        :: block_lengths(1:number)
    integer(kind=MPI_ADDRESS_KIND) :: displacements(1:number)
    integer(kind=4)                        :: typelist(1:number)

    !output
    integer(kind=4),intent(out) :: mesg_mpi_t_line

    !----------------------------------------

    !THE FIRST ONE IS integer
    typelist(1) = MPI_INTEGER4
    block_lengths(1) = 1
    displacements(1) = 0
    !THE SECOND ONE IS character
    typelist(2) =  MPI_CHARACTER
    block_lengths(2) = BUFSIZE
    displacements(2) = 4 !the second one is shifted by 4 because the first one has 4 bytes

    ! build the derived data type
    call MPI_Type_create_struct(number,block_lengths,displacements,&
                    typelist,mesg_mpi_t_line,ierr)
    if (ierr /= 0) then
        call log_msg(LOG_ERROR, 'MPI', 'MPI_Type_create_struct failed for the message line type')
        call MPI_Abort(SUBCOMM_MPI, ierr, ierr)
    end if

    ! commit it to the system, so it knows we ll use it
    ! for communication
    call MPI_TYPE_COMMIT(mesg_mpi_t_line,ierr)
    if (ierr /= 0) then
        call log_msg(LOG_ERROR, 'MPI', 'MPI_Type_commit failed for the message line type')
        call MPI_Abort(SUBCOMM_MPI, ierr, ierr)
    end if

    return

    end subroutine build_derived_t_linea

#endif
!------------- end subroutine----------------------------
end module build_t_linea_mpi_m