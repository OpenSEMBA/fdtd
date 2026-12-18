

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! This module defines a class to deal with the transfering information
! from the parser to a class where it can be stored into memory and
! used in any further development of the FDTD simulation
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!#define DetectAdj              : call the calculus of
!!!!!!!!!                                 since the routine is not deeply tested)
module Preprocess_m
#undef DetectAdj
   !
   use Report_m
   use NFDETypes_m
   use fhash, only: fhash_tbl_t, fhash_key
#ifdef CompileWithMTLN
   use mtln_types_m, only: cable_t, unshielded_multiwire_t
#endif
   use CreateMatrices_m

   use FDETYPES_m
   use DMMA_m
   use directoryUtils_m, only: file_has_samples
   use memoryBudget_m, only: check_memory_budget
   use conformal_media_m, F_X => FACE_X, F_Y => FACE_Y, F_Z => FACE_Z, E_X => EDGE_X, E_Y => EDGE_Y, E_Z => EDGE_Z
   implicit none
!!!module global variables
   real(kind=RKIND), save           :: cluz,zvac
   real(kind=RKIND), save           :: eps0,mu0
!!!
   private
   !
   public read_geomData, read_limits_nogeom,AssigLossyOrPECtoNodes,searchtag
  public checkDielectricTagForDuplicate, checkAnimatedTagForDuplicate, checkLossyTagForDuplicate
   public expandSurfaceThinSlots
   !
   ! Information about a thin slot component that is only known after the PEC
   ! has been stamped into the media matrices: the normal of the PEC plane
   ! that contains it. It is kept outside ThinSlotComp_t so that the
   ! component preserves the signed direction coming from the input.
   type :: thinSlotPreprocessed_t
      integer(kind=4), allocatable :: normal(:)
   end type
   !
contains
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine read_geomData (sgg,media,tag_numbers, fichin, layoutnumber, num_procs, SINPML_fullsize, fullsize, this, &
      groundwires,attfactor,mibc,SGBC,SGBCDispersive,extraMedium,maxSourceValue,skindepthpre,createmapvtk,input_conformal_flag,CLIPREGION,boundwireradius,maxwireradius,updateshared,run_with_dmma, &
      eps00,mu00,simu_devia,hay_slanted_wires,verbose,ignoresamplingerrors,tagtype,wiresflavor)
      type(media_matrices_t), intent(inout) :: media
      logical :: simu_devia,verbose,hay_slanted_wires
      real(kind=RKIND) :: eps00,mu00

      type(ExtraMedium_t), intent (inout) :: extraMedium
      !
      character(len=BUFSIZE), intent(in) :: wiresflavor
      logical, intent(in) :: updateshared,run_with_dmma,ignoresamplingerrors
      logical, intent (inout) :: mibc,SGBC,CLIPREGION,boundwireradius,SGBCDispersive,skindepthpre
      logical, intent (inout) :: createmapvtk
      type(limit_t), dimension(1:6) :: SINPML_fullsize, fullsize
      type(XYZlimit_t), dimension(1:6) :: global_alloc
      integer(kind=INTEGERSIZEOFMEDIAMATRICES), parameter :: UNSEEDED_MEDIUM = -1
      integer(kind=IKINDMTAG), parameter :: TAG_UNSET = -huge(0_IKINDMTAG)
      type(SGGFDTDINFO_t), intent(inout) :: sgg
      character(len=BUFSIZE) :: extraSwitches

      type(taglist_t) :: tag_numbers
      type(Parseador_t), intent(inout) :: this
      integer(kind=4) :: tama, tama2, tama3, tama4, tama5, tama6, i, j, k, tempType, tamaSonda,  &
      &      tamaoldSONDA, tamaBloquePrb, tamaScrPrb,pozi,tama2bis,numberOfAssignments,ci
      character(len=*), intent(in) :: fichin
      !
      character(len=BUFSIZE) :: probenumber
      real(kind=RKIND) :: ex, ey, ez, px, py, pz, amplitud,attfactor,maxSourceValue,minSpaceStep,maxwireradius

      character(len=BUFSIZE) :: tag

      type(XYZlimit_t) :: gridPoint, BoundingBox, conf_bounding_box
      type(xyzlimit_scaled_t) :: pointArray
      integer(kind=4) :: orientationIndex,orientacionL,orientacionR, direccion, contamedia,oldcontamedia, maxcontamedia, mincontamedia, inicontamedia, &
         i1, j1, field, k1, pecMedium, ii, sondas,CONTACURR,CONTAVOLT,I_,J_
      integer(kind=INTEGERSIZEOFMEDIAMATRICES) :: medium1, medium2
      !
      logical :: isathinwire, isValid, existia,medioespecial,input_conformal_flag,trappedNode
      logical :: errnofile,errnofile1,errnofile2,errnofile3,errnofile4
      real(kind=RKIND) :: time1, time2, field1, field2,rdummy
      integer(kind=4) :: nsurfs, numus, layoutnumber, num_procs,OrigIndex,numminus
      real(kind=RKIND) :: delta,del,sig_max
      integer(kind=4), dimension(:), allocatable :: pointCount
      integer(kind=4) :: conta1, conta2, medium,imenos1,jmenos1,kmenos1,o,p,pointXI,pointYI,pointZI, &
         bboxwirXI,dummy_bboxwirXI,bboxwirYI,dummy_bboxwirYI,bboxwirzI,dummy_bboxwirzI, &
         bboxwirXE,dummy_bboxwirXE,bboxwirYE,dummy_bboxwirYE,bboxwirZE,dummy_bboxwirZE,IERR
      integer(kind=8) :: memo
      character(len=BUFSIZE) :: MultiportFile,MultiportFile2
      character(len=BUFSIZE) :: buff
      real(kind=RKIND), allocatable, dimension(:) :: dummy_px,dummy_py,dummy_pz,dummy_ex,dummy_ey,dummy_ez,dummy_INCERT
      !
      character(len=BUFSIZE) :: whoami
      character(len=BUFSIZE) :: whoamishort
      character(len=BUFSIZE) :: ext,extpoint
      character(len=BUFSIZE) :: chari,charj,chark,chari2,charj2,chark2
      !
      logical :: paraerrhilo,groundwires,islossy,isInside
      real(kind=RKIND) :: width, dir (1:3), epr1, mur1
      logical :: oriX, oriY, oriZ, oriX2, oriY2, oriZ2, oriX3, oriY3, oriZ3, isEqual
      logical :: oriX4, oriY4, oriZ4
      real(kind=RKIND), dimension(3, 3) :: EprSlot, MurSlot
      integer(kind=4) :: mediumIndex
      integer(kind=4) :: i11, j11
      !
      type(tagtype_t) :: tagtype
      type(thinSlotPreprocessed_t), allocatable :: thinSlotData(:)
      type(FreqDepenMaterial_t), pointer :: fdgeom
      !
      integer(kind=4) :: numertag
      integer(kind=4) :: Alloc_iEx_XI, Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, &
      & Alloc_iEy_XE, Alloc_iEy_YI, Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, &
      & Alloc_iEz_YE, Alloc_iEz_ZI, Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, &
      & Alloc_iHx_ZE, Alloc_iHy_XI, Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, &
      & Alloc_iHz_XE, Alloc_iHz_YI, Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE
      !
      !
      type(ConformalMedia_t), dimension(:), allocatable :: conformal_volumes, conformal_surfaces, conformal_sgbc_surfaces
      real(kind=rkind), dimension(:), allocatable :: edge_ratios, face_ratios, sgbc_edge_ratios, sgbc_face_ratios
      integer(kind=4), dimension(:), allocatable :: sgbc_new_media
      type(side_tris_map_t), dimension(:), allocatable :: volume_side_maps, surface_side_maps, sgbc_side_maps
      type(steps_t) :: steps
      eps0=eps00; mu0=mu00; !hack to turn the step variables into globals
      cluz=1.0_RKIND/sqrt(eps0*mu0)
      zvac=sqrt(mu0/eps0)
!
      if (associated(this%tSlots)) call expandSurfaceThinSlots(this%tSlots)
      call cuentatags(this,tagtype,layoutnumber,fichin)
!
      delta=-1 !so that gfortran does not complain about uninitialized variables

      sgg%thereAreMagneticMedia=.true.  !most general case
      sgg%thereArePMLMagneticMedia=.true. !most general case
      !before doing anything, preprocess if needed and do not allocate anything
      !09/07/13 !SGBCs with skindepth must be preprocessed
      if (skindepthpre) then
         if (layoutnumber == 0) then
            call print11(layoutnumber,'Preprocessing SGBC materials to include skin-depth effects....')
            call prepro_skindepth(this,fichin)
            call print11(layoutnumber,'Finished preprocessing for skin-depth.')
         end if
#ifdef CompileWithMPI
         call MPI_Barrier(MPI_COMM_WORLD,ierr)
#endif
         return
      end if
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      write(whoami, '(a,i5,a,i5,a)') '(', layoutnumber + 1, '/', num_procs, ') '
      write(whoamishort,'(i5)') layoutnumber+1
      !create space for the etangential shared info
      sgg%EShared%Conta = 0
      sgg%EShared%MaxConta = 10
      allocate(sgg%EShared%elem(1:sgg%EShared%MaxConta))

      steps%dx => sgg%dx
      steps%dy => sgg%dy
      steps%dz => sgg%dz
      ! Conformal media are built from the global (unsplit) allocation so that every MPI rank
      ! obtains the same bounding boxes and time-step scaling as a serial run.
      global_alloc(1:6)%XI = fullsize(1:6)%XI - 1
      global_alloc(1:6)%XE = fullsize(1:6)%XE + 1
      global_alloc(1:6)%YI = fullsize(1:6)%YI - 1
      global_alloc(1:6)%YE = fullsize(1:6)%YE + 1
      global_alloc(1:6)%ZI = fullsize(1:6)%ZI - 1
      global_alloc(1:6)%ZE = fullsize(1:6)%ZE + 1
      call buildConformalMedia(this%conformalRegs, conformal_volumes, conformal_surfaces, conformal_sgbc_surfaces, global_alloc, steps)
      sgg%dt = changeTimeStepIfConformalNeeded(sgg%dt)
      if (associated(this%conformalRegs%volumes)) then
         volume_side_maps = buildSideMaps(this%conformalRegs%volumes)
      else
         allocate(volume_side_maps(0))
      end if
      if (associated(this%conformalRegs%surfaces)) then
         surface_side_maps = buildSideMaps(this%conformalRegs%surfaces)
      else
         allocate(surface_side_maps(0))
      end if
      if (associated(this%conformalRegs%sgbc_surfaces)) then
         sgbc_side_maps = buildSideMaps(this%conformalRegs%sgbc_surfaces)
      else
         allocate(sgbc_side_maps(0))
      end if


      ! Count the media
      !!!!!compute sizes
      !reserve space
      !medium 0 is reserved for PEC
      !PEC regions
      !medium 1 is reserved for substrate and we skip it
      contamedia = 1
      if ((this%pmcregs%nvols)+(this%pmcregs%nsurfs)+(this%pmcregs%nLINS) /= 0) then
         !PMCs start at 2
         contamedia = 2
         !end PMC regions
      end if
      !materialList
      !NonMetalREgions   and frequencydependent media
      !Anisotropic
      !
      contamedia = contamedia + (this%DielRegs%nvols) + (this%DielRegs%nsurfs) + (this%DielRegs%nLINS) + this%FRQDEPMATS%nvols + &
      & this%FRQDEPMATS%nsurfs + this%FRQDEPMATS%nLINS + (this%ANIMATS%nvols+this%ANIMATS%nsurfs+this%ANIMATS%nLINS)
      !Multiports
      !worst case 6 orientations per surface plus the the lossy padding
      contamedia = contamedia + this%LossyThinSurfs%length * 7
      !wires
      !new formulation that also stores the lengths
      contamedia = contamedia + this%twires%n_tw
      contamedia = contamedia + this%swires%n_sw
      !thrown in for good measure; it should be pre-counted but that is complicated because it depends on the processing
      !thin Slots

      if (run_with_dmma) then
         do j = 1, this%tSlots%n_tg
            contamedia = contamedia + this%tSlots%Tg(j)%N_tgc
         end do
      end if

      !end thin Slots
      !FOR THE EXTRA LAYER 2013
      if (extraMedium%exists) then
         CONTAMEDIA = CONTAMEDIA+1
         extraMedium%elementIndex=CONTAMEDIA
      end if
      !for modules that need to flag with already_YEEadvanced_byconformal and split_and_useless (e.g. conformal)
      !always created by default
      contamedia = contamedia+2 !to accommodate the no_use no_use_notouch
      !!!!!!!!!!!!!
      contamedia = contamedia +1 !to accommodate nodal sources as a special case of empty line

      call getDifferentEdgeRatios(edge_ratios, conformal_volumes)
      call getDifferentEdgeRatios(edge_ratios, conformal_surfaces)
      call getDifferentFaceRatios(face_ratios, conformal_volumes)
      call getDifferentFaceRatios(face_ratios, conformal_surfaces)
      contamedia = contamedia + ubound(edge_ratios,1) + ubound(face_ratios,1)
      if (findloc(edge_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1
      if (findloc(face_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1

      call getDifferentEdgeRatios(sgbc_edge_ratios, conformal_sgbc_surfaces)
      call getDifferentFaceRatios(sgbc_face_ratios, conformal_sgbc_surfaces)

      ! how many surfaces with different profiles have ratios that are 0
      call getSGBCProfilesWithNullRatios(sgbc_new_media, conformal_sgbc_surfaces)

      if (ubound(conformal_sgbc_surfaces, 1) > 0) then
         contamedia = contamedia + ubound(sgbc_edge_ratios,1) + ubound(sgbc_face_ratios,1)
         if (findloc(sgbc_edge_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1
         contamedia = contamedia + size(sgbc_new_media)
         if (findloc(sgbc_face_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1
      end if

      ! block
      !    type(LossyThinSurface_t), pointer :: expanded(:)
      !    integer :: old_size, lower, extra_lossy, n_lossy, idx, num_layers
      !    extra_lossy = size(sgbc_new_media)
      !    if (extra_lossy > 0) then 
            
      !       old_size = size(this%LossyThinSurfs%cs)
      !       if (old_size == 0 .and. .not. associated(this%LossyThinSurfs%cs)) allocate(this%LossyThinSurfs%cs(0))
      !       lower = lbound(this%LossyThinSurfs%cs, 1)
      !       allocate(expanded(lower:lower + old_size + extra_lossy - 1))
      !       expanded(lower:lower + old_size - 1) = this%LossyThinSurfs%cs

      !       n_lossy = 0
      !       do i = 1, size(conformal_sgbc_surfaces)
      !          idx = minloc(abs(sgbc_new_media - conformal_sgbc_surfaces(i)%sgbc_profile%material_id),1)
      !          if (idx == 0) continue
      !          n_lossy = n_lossy + 1
      !          num_layers = conformal_sgbc_surfaces(i)%sgbc_profile%num_layers
      !          expanded(lower + old_size - 1 + n_lossy)%numLayers = num_layers
      !          ! how many edge ratios are copied to c?
      !          do j = 1, conformal_sgbc_surfaces(i)%n_edges_media
      !             if (conformal_sgbc_surfaces(i)%edge_media(j)%ratio == 0) then
      !                allocate(expanded(lower + old_size  -1 + n_lossy)%c(size(conformal_sgbc_surfaces(i)%edge_media(j)%edges)))    
      !                do k = 1, size(conformal_sgbc_surfaces(i)%edge_media(j)%edges)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%Or = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%direction
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%xi = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(1)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%yi = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(2)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%zi = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(3)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%xe = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(1)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%ye = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(2)
      !                   expanded(lower + old_size  -1 + n_lossy)%c(k)%ze = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%cell(3)
      !                   select case (conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%direction)
      !                   case(E_X)
      !                      expanded(lower + old_size  -1 + n_lossy)%c(k)%xe = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%material_coords(2)
      !                   case(E_Y)
      !                      expanded(lower + old_size  -1 + n_lossy)%c(k)%ye = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%material_coords(2)
      !                   case(E_Z)
      !                      expanded(lower + old_size  -1 + n_lossy)%c(k)%ze = conformal_sgbc_surfaces(i)%edge_media(j)%edges(k)%material_coords(2)
      !                   end select
      !                   allocate(expanded(lower + old_size  -1 + n_lossy)%sigma(num_layers),source = conformal_sgbc_surfaces(i)%sgbc_profile%sigma)
      !                   allocate(expanded(lower + old_size  -1 + n_lossy)%eps(num_layers), source = conformal_sgbc_surfaces(i)%sgbc_profile%eps)
      !                   allocate(expanded(lower + old_size  -1 + n_lossy)%mu(num_layers), source = conformal_sgbc_surfaces(i)%sgbc_profile%mu)
      !                   allocate(expanded(lower + old_size  -1 + n_lossy)%sigmam(num_layers), source = conformal_sgbc_surfaces(i)%sgbc_profile%sigmam)
      !                   allocate(expanded(lower + old_size  -1 + n_lossy)%thk(num_layers), source = conformal_sgbc_surfaces(i)%sgbc_profile%thickness)
      !                end do
      !             end if
      !          end do
      !       end do
      !       ! add nc, add "files"
      !       ! lossy assumes a surface? what happens with a line?
      !       deallocate(this%LossyThinSurfs%cs)
      !       this%LossyThinSurfs%cs => expanded
      !       nullify(expanded)
      !       this%LossyThinSurfs%length_max = old_size + extra_lossy
      !    end if 
      ! end block
      ! expand lossyThinSurface to hold an additional medium for each sgbc profile that has at least one edge with ratio = 0


#ifdef CompileWithMTLN
      contamedia = contamedia + this%mtln%n_unsh
#endif
      if (ubound(conformal_volumes, 1) > 0 .and. ubound(conformal_surfaces, 1) > 0) then
         contamedia = contamedia + ubound(edge_ratios,1) + ubound(face_ratios,1)
         if (findloc(edge_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1
         if (findloc(face_ratios, 0.0, 1) /= 0) contamedia = contamedia - 1
      end if

      sgg%NumMedia = contamedia
      sgg%AllocMed = contamedia
      !reserve space
     allocate(sgg%Med(0:sgg%NumMedia))
      !start of the remaining sweep: media and observations
      BoundingBox%XI = sgg%Alloc(IHX)%XI
      BoundingBox%XE = sgg%Alloc(IHX)%XE
      BoundingBox%YI = sgg%Alloc(IHY)%YI
      BoundingBox%YE = sgg%Alloc(IHY)%YE
      BoundingBox%ZI = sgg%Alloc(IHZ)%ZI
      BoundingBox%ZE = sgg%Alloc(IHZ)%ZE
      !
      Alloc_iEx_XI = sgg%Alloc(IEX)%XI
      Alloc_iEx_XE = sgg%Alloc(IEX)%XE
      Alloc_iEx_YI = sgg%Alloc(IEX)%YI
      Alloc_iEx_YE = sgg%Alloc(IEX)%YE
      Alloc_iEx_ZI = sgg%Alloc(IEX)%ZI
      Alloc_iEx_ZE = sgg%Alloc(IEX)%ZE
      Alloc_iEy_XI = sgg%Alloc(IEY)%XI
      Alloc_iEy_XE = sgg%Alloc(IEY)%XE
      Alloc_iEy_YI = sgg%Alloc(IEY)%YI
      Alloc_iEy_YE = sgg%Alloc(IEY)%YE
      Alloc_iEy_ZI = sgg%Alloc(IEY)%ZI
      Alloc_iEy_ZE = sgg%Alloc(IEY)%ZE
      Alloc_iEz_XI = sgg%Alloc(IEZ)%XI
      Alloc_iEz_XE = sgg%Alloc(IEZ)%XE
      Alloc_iEz_YI = sgg%Alloc(IEZ)%YI
      Alloc_iEz_YE = sgg%Alloc(IEZ)%YE
      Alloc_iEz_ZI = sgg%Alloc(IEZ)%ZI
      Alloc_iEz_ZE = sgg%Alloc(IEZ)%ZE
      Alloc_iHx_XI = sgg%Alloc(IHX)%XI
      Alloc_iHx_XE = sgg%Alloc(IHX)%XE
      Alloc_iHx_YI = sgg%Alloc(IHX)%YI
      Alloc_iHx_YE = sgg%Alloc(IHX)%YE
      Alloc_iHx_ZI = sgg%Alloc(IHX)%ZI
      Alloc_iHx_ZE = sgg%Alloc(IHX)%ZE
      Alloc_iHy_XI = sgg%Alloc(IHY)%XI
      Alloc_iHy_XE = sgg%Alloc(IHY)%XE
      Alloc_iHy_YI = sgg%Alloc(IHY)%YI
      Alloc_iHy_YE = sgg%Alloc(IHY)%YE
      Alloc_iHy_ZI = sgg%Alloc(IHY)%ZI
      Alloc_iHy_ZE = sgg%Alloc(IHY)%ZE
      Alloc_iHz_XI = sgg%Alloc(IHZ)%XI
      Alloc_iHz_XE = sgg%Alloc(IHZ)%XE
      Alloc_iHz_YI = sgg%Alloc(IHZ)%YI
      Alloc_iHz_YE = sgg%Alloc(IHZ)%YE
      Alloc_iHz_ZI = sgg%Alloc(IHZ)%ZI
      Alloc_iHz_ZE = sgg%Alloc(IHZ)%ZE
      !
      !
      field = 1
      !
      numertag = 0
     allocate(media%sggMtag(Alloc_iHx_XI:Alloc_iHx_XE, Alloc_iHy_YI:Alloc_iHy_YE, Alloc_iHz_ZI:Alloc_iHz_ZE))
     allocate(media%sggMiNo(Alloc_iHx_XI:Alloc_iHx_XE, Alloc_iHy_YI:Alloc_iHy_YE, Alloc_iHz_ZI:Alloc_iHz_ZE))

     allocate(tag_numbers%edge%x(Alloc_iEx_XI:Alloc_iEx_XE, Alloc_iEx_YI:Alloc_iEx_YE, Alloc_iEx_ZI:Alloc_iEx_ZE))
     allocate(tag_numbers%edge%y(Alloc_iEy_XI:Alloc_iEy_XE, Alloc_iEy_YI:Alloc_iEy_YE, Alloc_iEy_ZI:Alloc_iEy_ZE))
     allocate(tag_numbers%edge%z(Alloc_iEz_XI:Alloc_iEz_XE, Alloc_iEz_YI:Alloc_iEz_YE, Alloc_iEz_ZI:Alloc_iEz_ZE))
     allocate(tag_numbers%face%x(Alloc_iHx_XI:Alloc_iHx_XE, Alloc_iHx_YI:Alloc_iHx_YE, Alloc_iHx_ZI:Alloc_iHx_ZE))
     allocate(tag_numbers%face%y(Alloc_iHy_XI:Alloc_iHy_XE, Alloc_iHy_YI:Alloc_iHy_YE, Alloc_iHy_ZI:Alloc_iHy_ZE))
     allocate(tag_numbers%face%z(Alloc_iHz_XI:Alloc_iHz_XE, Alloc_iHz_YI:Alloc_iHz_YE, Alloc_iHz_ZI:Alloc_iHz_ZE))

      !!!material nodes: needed for the conformal !sgg310715
     allocate(media%sggMiEx(Alloc_iEx_XI:Alloc_iEx_XE, Alloc_iEx_YI:Alloc_iEx_YE, Alloc_iEx_ZI:Alloc_iEx_ZE))
     allocate(media%sggMiEy(Alloc_iEy_XI:Alloc_iEy_XE, Alloc_iEy_YI:Alloc_iEy_YE, Alloc_iEy_ZI:Alloc_iEy_ZE))
     allocate(media%sggMiEz(Alloc_iEz_XI:Alloc_iEz_XE, Alloc_iEz_YI:Alloc_iEz_YE, Alloc_iEz_ZI:Alloc_iEz_ZE))
     allocate(media%sggMiHx(Alloc_iHx_XI:Alloc_iHx_XE, Alloc_iHx_YI:Alloc_iHx_YE, Alloc_iHx_ZI:Alloc_iHx_ZE))
     allocate(media%sggMiHy(Alloc_iHy_XI:Alloc_iHy_XE, Alloc_iHy_YI:Alloc_iHy_YE, Alloc_iHy_ZI:Alloc_iHy_ZE))
     allocate(media%sggMiHz(Alloc_iHz_XI:Alloc_iHz_XE, Alloc_iHz_YI:Alloc_iHz_YE, Alloc_iHz_ZI:Alloc_iHz_ZE))


      !the tag is voided because later the number goes with the tag's
      media%sggMtag (:, :, :) = 0 !I VOID IT TO 0 INSTEAD OF -1 BECAUSE TAG 0 WILL NEVER EXIST 141020
      tag_numbers%edge%x(:,:,:) = 0
      tag_numbers%edge%y(:,:,:) = 0
      tag_numbers%edge%z(:,:,:) = 0
      tag_numbers%face%x(:,:,:) = 0
      tag_numbers%face%y(:,:,:) = 0
      tag_numbers%face%z(:,:,:) = 0
      !all substrate by default
      media%sggMiNo (:, :, :) = 1
      media%sggMiEx (:, :, :) = 1
      media%sggMiEy (:, :, :) = 1
      media%sggMiEz (:, :, :) = 1
      media%sggMiHx (:, :, :) = 1
      media%sggMiHy (:, :, :) = 1
      media%sggMiHz (:, :, :) = 1


      !planeWaves
      !
      tama = (this%plnSrc%nc)
!!!      write(buff,*) 'More than 1 Huygens box unsupported'
!!!      if (tama > 1) call STOPONERROR(layoutnumber,num_procs,buff)
      !I SET IT BY HAND, careful
      amplitud = 1.0_RKIND
      sgg%NumPlaneWaves = tama
     allocate(sgg%PlaneWave(1:sgg%NumPlaneWaves))
      do i = 1, sgg%NumPlaneWaves
         gridPoint%XI = Min (this%plnSrc%collection(i)%coor1(1), this%plnSrc%collection(i)%coor2(1))
         gridPoint%XE = Max (this%plnSrc%collection(i)%coor1(1), this%plnSrc%collection(i)%coor2(1))
         gridPoint%YI = Min (this%plnSrc%collection(i)%coor1(2), this%plnSrc%collection(i)%coor2(2))
         gridPoint%YE = Max (this%plnSrc%collection(i)%coor1(2), this%plnSrc%collection(i)%coor2(2))
         gridPoint%ZI = Min (this%plnSrc%collection(i)%coor1(3), this%plnSrc%collection(i)%coor2(3))
         gridPoint%ZE = Max (this%plnSrc%collection(i)%coor1(3), this%plnSrc%collection(i)%coor2(3))
         !just for the sake of peace of my mind
         !readjust Huygens surface CLEARLY in/out in case of coincidente
         if ((gridPoint%XI == SINPML_fullsize(IHX)%XI)) then
            gridPoint%XI = SINPML_fullsize(IHX)%XI - 5
         end if
         if ((gridPoint%XE == SINPML_fullsize(IHX)%XE)) then
            gridPoint%XE = SINPML_fullsize(IHX)%XE + 5
         end if
         if ((gridPoint%YI == SINPML_fullsize(IHY)%YI)) then
            gridPoint%YI = SINPML_fullsize(IHY)%YI - 5
         end if
         if ((gridPoint%YE == SINPML_fullsize(IHY)%YE)) then
            gridPoint%YE = SINPML_fullsize(IHY)%YE + 5
         end if
         if ((gridPoint%ZI == SINPML_fullsize(IHZ)%ZI)) then
            gridPoint%ZI = SINPML_fullsize(IHZ)%ZI - 5
         end if
         if ((gridPoint%ZE == SINPML_fullsize(IHZ)%ZE)) then
            gridPoint%ZE = SINPML_fullsize(IHZ)%ZE + 5
         end if
         !
         sgg%PlaneWave(i)%isRC    = this%plnSrc%collection(i)%isRC
         sgg%PlaneWave(i)%numModes= this%plnSrc%collection(i)%numModes
         sgg%PlaneWave(i)%incertmax= this%plnSrc%collection(i)%incertmax
         if (sgg%PlaneWave(i)%isRC) then
            allocate (sgg%PlaneWave(i)%px(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%py(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%pz(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ex(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ey(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ez(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%INCERT(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_px(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_py(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_pz(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_ex(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_ey(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_ez(1:sgg%PlaneWave(i)%numModes))
            allocate (dummy_INCERT(1:sgg%PlaneWave(i)%numModes))
            sgg%PlaneWave(i)%px=0.0
            sgg%PlaneWave(i)%py=0.0
            sgg%PlaneWave(i)%pz=0.0
            sgg%PlaneWave(i)%ex=0.0
            sgg%PlaneWave(i)%ey=0.0
            sgg%PlaneWave(i)%ez=0.0
            sgg%PlaneWave(i)%INCERT=0.0
            if (layoutnumber==0) call populatePlaneWaveRC(sgg%PlaneWave(i),simu_devia) !only the master populates
#ifdef CompileWithMPI
            call MPI_BARRIER(MPI_COMM_WORLD,ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%px, dummy_px, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%py, dummy_py, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%pz, dummy_pz, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%ex, dummy_ex, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%ey, dummy_ey, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%ez, dummy_ez, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_AllReduce(sgg%PlaneWave(i)%INCERT, dummy_INCERT, sgg%PlaneWave(i)%numModes, REALSIZE, MPI_SUM, MPI_COMM_WORLD, ierr)
            call MPI_BARRIER(MPI_COMM_WORLD,ierr)
            sgg%PlaneWave(i)%px=dummy_px
            sgg%PlaneWave(i)%py=dummy_py
            sgg%PlaneWave(i)%pz=dummy_pz
            sgg%PlaneWave(i)%ex=dummy_ex
            sgg%PlaneWave(i)%ey=dummy_ey
            sgg%PlaneWave(i)%ez=dummy_ez
            sgg%PlaneWave(i)%INCERT=dummy_INCERT
#endif
            deallocate(dummy_px)
            deallocate(dummy_py)
            deallocate(dummy_pz)
            deallocate(dummy_ex)
            deallocate(dummy_ey)
            deallocate(dummy_ez)
            deallocate(dummy_INCERT)
         else
            sgg%PlaneWave(i)%numModes=1
            allocate (sgg%PlaneWave(i)%px(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%py(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%pz(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ex(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ey(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%ez(1:sgg%PlaneWave(i)%numModes))
            allocate (sgg%PlaneWave(i)%INCERT(1:sgg%PlaneWave(i)%numModes))
            !
            ez = amplitud * Cos (this%plnSrc%collection(i)%alpha)
            ey = amplitud * Sin (this%plnSrc%collection(i)%alpha) * Sin (this%plnSrc%collection(i)%beta)
            ex = amplitud * Sin (this%plnSrc%collection(i)%alpha) * Cos (this%plnSrc%collection(i)%beta)
            pz = Cos (this%plnSrc%collection(i)%theta)
            py = Sin (this%plnSrc%collection(i)%theta) * Sin (this%plnSrc%collection(i)%phi)
            px = Sin (this%plnSrc%collection(i)%theta) * Cos (this%plnSrc%collection(i)%phi)
            !be careful with these roundings.
            !!!if (Abs(ex/amplitud) < 1e-4) ex = 0.0_RKIND
            !!!if (Abs(ey/amplitud) < 1e-4) ey = 0.0_RKIND
            !!!if (Abs(ez/amplitud) < 1e-4) ez = 0.0_RKIND
            !!!if (Abs(px) < 1e-4) px = 0.0_RKIND
            !!!if (Abs(py) < 1e-4) py = 0.0_RKIND
            !!!if (Abs(pz) < 1e-4) pz = 0.0_RKIND
            if (Abs(px*ex+py*ey+pz*ez) >= 1e-4) then
               write(buff,*) 'NO TEM PLANEWAVE',ex,ey,ez,px,py,pz,(px*ex+py*ey+pz*ez),this%plnSrc%collection(i)%alpha,  &
                  this%plnSrc%collection(i)%beta,this%plnSrc%collection(i)%theta,this%plnSrc%collection(i)%phi
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
            !
            sgg%PlaneWave(i)%px(1) = px
            sgg%PlaneWave(i)%py(1) = py
            sgg%PlaneWave(i)%pz(1) = pz
            sgg%PlaneWave(i)%ex(1) = ex
            sgg%PlaneWave(i)%ey(1) = ey
            sgg%PlaneWave(i)%ez(1) = ez
            sgg%PlaneWave(i)%INCERT(1)=0.0_RKIND
         end if
         sgg%PlaneWave(i)%sourceFile%name = trim (adjustl(this%plnSrc%collection(i)%sourceFileName))
         sgg%PlaneWave(i)%esqx1 = Min (gridPoint%XI, gridPoint%XE)
         sgg%PlaneWave(i)%esqy1 = Min (gridPoint%YI, gridPoint%YE)
         sgg%PlaneWave(i)%esqz1 = Min (gridPoint%ZI, gridPoint%ZE)
         sgg%PlaneWave(i)%esqx2 = Max (gridPoint%XI, gridPoint%XE)
         sgg%PlaneWave(i)%esqy2 = Max (gridPoint%YI, gridPoint%YE)
         sgg%PlaneWave(i)%esqz2 = Max (gridPoint%ZI, gridPoint%ZE)
      end do
      !Media parsing
      !Default
      !background
      sgg%Med%Priority = prior_BV
      sgg%Med%Epr = 1.0
      sgg%Med%Sigma = 0.0
      sgg%Med%Sigmareasignado = .false. !only affects an error check in lumped 120123
      sgg%Med%Mur = 1.0
      sgg%Med%SigmaM = 0.0
      sgg%Med%Is%Interfase = .FALSE.
      sgg%Med%Is%PMLbody = .false.
      sgg%Med%Is%Needed = .TRUE.
      sgg%Med%Is%Anisotropic = .FALSE.
      sgg%Med%Is%DIELECTRIC = .FALSE.
      sgg%Med%Is%EDispersive = .FALSE.
      sgg%Med%Is%EDispersiveAnis = .FALSE.
      sgg%Med%Is%MDispersive = .FALSE.
      sgg%Med%Is%MDispersiveAnis = .FALSE.
      sgg%Med%Is%Lumped = .FALSE.
      sgg%Med%Is%SGBC = .FALSE.
      sgg%Med%Is%SGBCDispersive = .FALSE.
      sgg%Med%Is%Lossy = .FALSE.
      sgg%Med%Is%multiport = .FALSE.
      sgg%Med%Is%multiportpadding = .FALSE.
      sgg%Med%Is%AnisMultiport = .FALSE.
      sgg%Med%Is%ThinWire = .FALSE.
      sgg%Med%Is%Multiwire = .FALSE.
      sgg%Med%Is%SlantedWire = .FALSE.
      sgg%Med%Is%ThinSlot = .FALSE.
      sgg%Med%Is%PEC = .FALSE.
      sgg%Med%Is%ConformalPEC = .FALSE.
      sgg%Med%Is%ConformalSGBC = .FALSE.
      sgg%Med%Is%PMC = .FALSE.
      sgg%Med%Is%PML = .FALSE.
      sgg%Med%Is%Volume = .FALSE.
      sgg%Med%Is%Surface = .FALSE.
      sgg%Med%Is%Line = .FALSE.
      sgg%Med%Is%already_YEEadvanced_byconformal = .FALSE.
      sgg%Med%Is%split_and_useless = .FALSE.
      !be careful to also touch the readjust of healing if new flags are created
      !
      !for PEC and PML medium it is irrelevant whether it is surface or volume
      !they have the highest priority and always contain their tangential electric fields
      !Background    only differences from default are needed
      sgg%Med(1)%Priority = prior_BV
      sgg%Med(1)%Epr = this%mats%mats(1)%eps / Eps0
      sgg%Med(1)%Sigma = this%mats%mats(1)%Sigma
      sgg%Med(1)%Mur = this%mats%mats(1)%mu / Mu0
      sgg%Med(1)%SigmaM = this%mats%mats(1)%SigmaM
      sgg%Med(1)%Is%DIELECTRIC = .false. !I consider vacuum as NOT dielectric '251114
      sgg%Med(1)%Is%Volume = .false.  !I consider vacuum as non-volumic false '251114
      !
      sgg%Med(0)%Is%PEC = .TRUE.
      sgg%Med(0)%Is%Needed = .TRUE.
      sgg%Med(0)%Priority = prior_PEC
      sgg%Med(0)%Epr = this%mats%mats(1)%eps / Eps0
      sgg%Med(0)%Sigma = 1.0e29_RKIND
      sgg%Med(0)%Mur = this%mats%mats(1)%mu / Mu0
      sgg%Med(0)%SigmaM = 0.0_RKIND
      !EXTRA LAYER
      !Background    only differences from default are needed

      if (extraMedium%exists) then
         !!!!estimate in terms of percentage of the maximum PML conductivity the conductivity of the extra medium
         !!!This info is available from read_limits_nogeom
         !the calculus is taken from borderscpml.F90
         sig_max=0.0_RKIND
         do o=1,3
            do p=1,2
               if ((o == 1).and.(p == 1)) del=sgg%dx(SINPML_fullsize(IHX)%XI)
               if ((o == 1).and.(p == 2)) del=sgg%dx(SINPML_fullsize(IHX)%XE-1)
               if ((o == 2).and.(p == 1)) del=sgg%dy(SINPML_fullsize(IHY)%YI)
               if ((o == 2).and.(p == 2)) del=sgg%dy(SINPML_fullsize(IHY)%YE-1)
               if ((o == 3).and.(p == 1)) del=sgg%dz(SINPML_fullsize(IHZ)%ZI)
               if ((o == 3).and.(p == 2)) del=sgg%dz(SINPML_fullsize(IHZ)%ZE-1)
               if (sgg%PML%NumLayers(o,p) /= 0) then
                  if ((sgg%PML%NumLayers(o,p) == 10).or.(sgg%PML%NumLayers(o,p) == 5)) then
                     sig_max = max(sig_max , 0.8*(sgg%PML%orden(o,p)+1)/(zvac*del))
                  else
                     if (sgg%PML%CoeffReflPML(o,p)==1.0_RKIND) then
                        !actually in borderscpml
                        !sig_max(sig_max,-((log( 0.99999d0                 )*(sgg%PML%orden(o,p)+1))/ &
                        !    (2.0_RKIND *sqrt(Mu0/eps0)*sgg%PML%NumLayers(o,p)*del)))
                        !trick so that it then takes the actual conductivity specified and can cancel the PMLs leaving only the physical layer !!?!?
                        sig_max = 1.0_RKIND
                     else
                        sig_max = max(sig_max,-((log(sgg%PML%CoeffReflPML(o,p))*(sgg%PML%orden(o,p)+1))/ &
                           (2.0_RKIND *sqrt(Mu0/eps0)*sgg%PML%NumLayers(o,p)*del)))
                     end if
                  end if
               end if
            end do
         end do
         extraMedium%sigma = extraMedium%sigma * sig_max !the specification is given as a fraction in the command line
         !
         sgg%Med(extraMedium%elementIndex)%Epr = this%mats%mats(1)%eps / Eps0 !later this value is overwritten
         sgg%Med(extraMedium%elementIndex)%Sigma = extraMedium%sigma !later this value is overwritten
         sgg%Med(extraMedium%elementIndex)%Mur = this%mats%mats(1)%mu / Mu0 !later this value is overwritten
         sgg%Med(extraMedium%elementIndex)%SigmaM = 0.0_RKIND !I only create it for the tangential electric ones
         sgg%Med(extraMedium%elementIndex)%Priority = prior_PEC
         sgg%Med(extraMedium%elementIndex)%Is%DIELECTRIC = .TRUE.
         sgg%Med(extraMedium%elementIndex)%Is%Volume = .TRUE.
         sgg%Med(extraMedium%elementIndex)%Is%PML = .TRUE.
      end if
      !
      !sweep the media
      !First all the PECs
      !PECRegions
      !volumes
      !medium 0 is reserved for PEC
      !PEC regions
      !
      if ((this%pecregs%nvols)+(this%pecregs%nsurfs)+(this%pecregs%nLINS) /= 0) then
         pecMedium = 0
         tama = (this%pecregs%nvols)
         !BODIES
         do i = 1, tama
            gridPoint%XI = this%pecregs%vols(i)%XI
            gridPoint%XE = this%pecregs%vols(i)%XE
            gridPoint%YI = this%pecregs%vols(i)%YI
            gridPoint%YE = this%pecregs%vols(i)%YE
            gridPoint%ZI = this%pecregs%vols(i)%ZI
            gridPoint%ZE = this%pecregs%vols(i)%ZE
            numertag = searchtag(tagtype,this%pecregs%vols(i)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz,  Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, pecMedium)
         end do
         !SURFs
         tama = (this%pecregs%nsurfs)
         do i = 1, tama
            gridPoint%XI = this%pecregs%surfs(i)%XI
            gridPoint%XE = this%pecregs%surfs(i)%XE
            gridPoint%YI = this%pecregs%surfs(i)%YI
            gridPoint%YE = this%pecregs%surfs(i)%YE
            gridPoint%ZI = this%pecregs%surfs(i)%ZI
            gridPoint%ZE = this%pecregs%surfs(i)%ZE
            orientationIndex = this%pecregs%surfs(i)%or
            numertag = searchtag(tagtype,this%pecregs%surfs(i)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, &
            & Alloc_iEx_XI, Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, &
            & Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, &
            & Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, Alloc_iEz_ZE, &
            & Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, &
            & Alloc_iHy_XI, Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, &
            & Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, &
            & sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, pecMedium)
         end do
         !LINs
         tama = (this%pecregs%nLINS)
         do i = 1, tama
            gridPoint%XI = this%pecregs%lins(i)%XI
            gridPoint%XE = this%pecregs%lins(i)%XE
            gridPoint%YI = this%pecregs%lins(i)%YI
            gridPoint%YE = this%pecregs%lins(i)%YE
            gridPoint%ZI = this%pecregs%lins(i)%ZI
            gridPoint%ZE = this%pecregs%lins(i)%ZE
            orientationIndex = this%pecregs%lins(i)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%pecregs%lins(i)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & pecMedium, isathinwire, verbose,numberOfAssignments)
         end do
         !PEC regions
      end if

      !medium 1 is reserved for substrate and we skip it
      contamedia = 1

      !for the conformal !it should typically be contamedia =1+1=2 because 0 is PEC and 1 is vacuum. Careful, the PMC was moved because it could make them 3 and 4. 130220!!! and there may be an error because 2 and 3 are checked somewhere
      contamedia = contamedia + 1
      sgg%Med(contamedia)%Is%already_YEEadvanced_byconformal = .TRUE.
      !should be contamedia =2+1=3
      contamedia = contamedia + 1
      sgg%Med(contamedia)%Is%split_and_useless = .TRUE.

!!!!changed here 130220

      !materialList
      !PMC regions
      if ((this%pmcregs%nvols)+(this%pmcregs%nsurfs)+(this%pmcregs%nLINS) /= 0) then
         !if they exist, all PMCs have index 2
         contamedia =contamedia+1      !!!!contamedia = 2 !!!ugh. changed to 130220 due to a possible bug with conformal if there ever were PMC regions
         sgg%Med(contamedia)%Epr = sgg%Med(1)%Epr
         sgg%Med(contamedia)%Mur = sgg%Med(1)%Mur
         sgg%Med(contamedia)%Sigma = 0.0_RKIND
         sgg%Med(contamedia)%SigmaM = 1.0e29_RKIND
         sgg%Med(contamedia)%Priority = prior_PMC
         sgg%Med(contamedia)%Is%PMC = .TRUE.
         !BODIES
         tama = (this%pmcregs%nvols)
         do i = 1, tama
            gridPoint%XI = this%pmcregs%vols(i)%XI
            gridPoint%XE = this%pmcregs%vols(i)%XE
            gridPoint%YI = this%pmcregs%vols(i)%YI
            gridPoint%YE = this%pmcregs%vols(i)%YE
            gridPoint%ZI = this%pmcregs%vols(i)%ZI
            gridPoint%ZE = this%pmcregs%vols(i)%ZE
            !
            !
            numertag = searchtag(tagtype,this%pmcregs%vols(i)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
         !SURFs
         tama = (this%pmcregs%nsurfs)
         do i = 1, tama
            gridPoint%XI = this%pmcregs%surfs(i)%XI
            gridPoint%XE = this%pmcregs%surfs(i)%XE
            gridPoint%YI = this%pmcregs%surfs(i)%YI
            gridPoint%YE = this%pmcregs%surfs(i)%YE
            gridPoint%ZI = this%pmcregs%surfs(i)%ZI
            gridPoint%ZE = this%pmcregs%surfs(i)%ZE
            orientationIndex = this%pmcregs%surfs(i)%or
            numertag = searchtag(tagtype,this%pmcregs%surfs(i)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
         !LINs
         tama = (this%pmcregs%nLINS)
         do i = 1, tama
            gridPoint%XI = this%pmcregs%lins(i)%XI
            gridPoint%XE = this%pmcregs%lins(i)%XE
            gridPoint%YI = this%pmcregs%lins(i)%YI
            gridPoint%YE = this%pmcregs%lins(i)%YE
            gridPoint%ZI = this%pmcregs%lins(i)%ZI
            gridPoint%ZE = this%pmcregs%lins(i)%ZE
            orientationIndex = this%pmcregs%lins(i)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%pmcregs%lins(i)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
            !
         end do
         !end PMC regions
      end if
!!!!end changed 130220

      !NonMetalREgions
      !BODIES
      tama = (this%DielRegs%nvols)
      do i = 1, tama
         contamedia = contamedia + 1
         sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
         sgg%Med(contamedia)%Priority = prior_IB
         sgg%Med(contamedia)%Epr = this%DielRegs%vols(i)%eps / Eps0
         sgg%Med(contamedia)%Sigma = this%DielRegs%vols(i)%Sigma
         sgg%Med(contamedia)%Mur =    this%DielRegs%vols(i)%mu / Mu0
         sgg%Med(contamedia)%SigmaM = this%DielRegs%vols(i)%SigmaM
!!!!pmlbody
         if (this%DielRegs%vols(i)%PMLbody) then
            sgg%Med(contamedia)%Priority = prior_pmlbody !overwrites with a priority higher than that of thin wires and background !HOLD test 251019 coax
            sgg%Med(contamedia)%Is%PMLbody = .true.
           allocate(sgg%Med(contamedia)%PMLbody(1))
            sgg%Med(contamedia)%PMLbody(1)%orient    = this%DielRegs%vols(i)%orient
         end if
!!!!!
         tama2 = (this%DielRegs%vols(i)%n_c2P)
         do j = 1, tama2
            if ((J==1).and.(this%DielRegs%vols(i)%PMLbody)) sgg%Med(contamedia)%PMLbody(1)%orient = this%DielRegs%vols(i)%c2P(j)%OR !IT IS THE SAME FOR ALL
            gridPoint%XI = this%DielRegs%vols(i)%c2P(j)%XI
            gridPoint%XE = this%DielRegs%vols(i)%c2P(j)%XE
            gridPoint%YI = this%DielRegs%vols(i)%c2P(j)%YI
            gridPoint%YE = this%DielRegs%vols(i)%c2P(j)%YE
            gridPoint%ZI = this%DielRegs%vols(i)%c2P(j)%ZI
            gridPoint%ZE = this%DielRegs%vols(i)%c2P(j)%ZE
            numertag = searchtag(tagtype,this%DielRegs%vols(i)%c2P(j)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
         tama3 = (this%DielRegs%vols(i)%n_c1P)
         do j = 1, tama3
            if ((J==1).and.(this%DielRegs%vols(i)%PMLbody)) sgg%Med(contamedia)%PMLbody(1)%orient = this%DielRegs%vols(i)%c1P(j)%OR !IT IS THE SAME FOR ALL
            gridPoint%XI = this%DielRegs%vols(i)%c1P(j)%XI
            gridPoint%XE = this%DielRegs%vols(i)%c1P(j)%XI
            gridPoint%YI = this%DielRegs%vols(i)%c1P(j)%YI
            gridPoint%YE = this%DielRegs%vols(i)%c1P(j)%YI
            gridPoint%ZI = this%DielRegs%vols(i)%c1P(j)%ZI
            gridPoint%ZE = this%DielRegs%vols(i)%c1P(j)%ZI
            !
            numertag = searchtag(tagtype,this%DielRegs%vols(i)%c1P(j)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
      end do
      !SURFs
      tama = (this%DielRegs%nsurfs)
      do i = 1, tama
         contamedia = contamedia + 1
         sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
         sgg%Med(contamedia)%Priority = prior_IS
         sgg%Med(contamedia)%Epr = this%DielRegs%surfs(i)%eps / Eps0
         sgg%Med(contamedia)%Sigma = this%DielRegs%surfs(i)%Sigma
         sgg%Med(contamedia)%Mur = this%DielRegs%surfs(i)%mu / Mu0
         sgg%Med(contamedia)%SigmaM = this%DielRegs%surfs(i)%SigmaM
         tama2 = (this%DielRegs%surfs(i)%n_c2P)
         do j = 1, tama2
            gridPoint%XI = this%DielRegs%surfs(i)%c2P(j)%XI
            gridPoint%XE = this%DielRegs%surfs(i)%c2P(j)%XE
            gridPoint%YI = this%DielRegs%surfs(i)%c2P(j)%YI
            gridPoint%YE = this%DielRegs%surfs(i)%c2P(j)%YE
            gridPoint%ZI = this%DielRegs%surfs(i)%c2P(j)%ZI
            gridPoint%ZE = this%DielRegs%surfs(i)%c2P(j)%ZE
            orientationIndex = this%DielRegs%surfs(i)%c2P(j)%or
            numertag = searchtag(tagtype,this%DielRegs%surfs(i)%c2P(j)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
         tama3 = (this%DielRegs%surfs(i)%n_c1P)

         do j = 1, tama3
            gridPoint%XI = this%DielRegs%surfs(i)%c1P(j)%XI
            gridPoint%XE = this%DielRegs%surfs(i)%c1P(j)%XI
            gridPoint%YI = this%DielRegs%surfs(i)%c1P(j)%YI
            gridPoint%YE = this%DielRegs%surfs(i)%c1P(j)%YI
            gridPoint%ZI = this%DielRegs%surfs(i)%c1P(j)%ZI
            gridPoint%ZE = this%DielRegs%surfs(i)%c1P(j)%ZI
            orientationIndex = this%DielRegs%surfs(i)%c1P(j)%or
            numertag = searchtag(tagtype,this%DielRegs%surfs(i)%c1P(j)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
      end do
      !LINs
      tama = (this%DielRegs%nLINS)
      do i = 1, tama
         numberOfAssignments=0 !only lumped uses it, to throw it at the first one and set the rest to PEC
         contamedia = contamedia + 1
         sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
         sgg%Med(contamedia)%Priority = prior_IL
         sgg%Med(contamedia)%Epr = this%DielRegs%lins(i)%eps / Eps0
         sgg%Med(contamedia)%Sigma = this%DielRegs%lins(i)%Sigma
         sgg%Med(contamedia)%Mur = this%DielRegs%lins(i)%mu / Mu0
         sgg%Med(contamedia)%SigmaM = this%DielRegs%lins(i)%SigmaM
!!!!lumped
         if (this%DielRegs%lins(i)%resistor) then
            sgg%Med(contamedia)%Is%Lumped = .true.
            sgg%Med(contamedia)%Is%lossy = .true. !important that if it is lumped this is set to lossy so that thin-wires does the bonding correctly !bug agb 120123 test_GGGbugresis_wire_stoch_foragasconbug
           allocate(sgg%Med(contamedia)%lumped(1))
            sgg%Med(contamedia)%lumped(1)%resistor =.true.
            sgg%Med(contamedia)%lumped(1)%inductor =.false.
            sgg%Med(contamedia)%lumped(1)%capacitor=.false.
            sgg%Med(contamedia)%lumped(1)%diode    =.false.
            sgg%Med(contamedia)%lumped(1)%R = this%DielRegs%lins(i)%R
            sgg%Med(contamedia)%lumped(1)%L = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%C = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%R_devia = this%DielRegs%lins(i)%R_devia
            sgg%Med(contamedia)%lumped(1)%L_devia = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%C_devia = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%Rtime_on = this%DielRegs%lins(i)%Rtime_on
            sgg%Med(contamedia)%lumped(1)%Rtime_off = this%DielRegs%lins(i)%Rtime_off
            sgg%Med(contamedia)%lumped(1)%DiodB = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%DiodIsat = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%orient = this%DielRegs%lins(i)%diodeOrientation
         else if (this%DielRegs%lins(i)%inductor) then
            sgg%Med(contamedia)%Is%Lumped = .true.
            sgg%Med(contamedia)%Is%lossy = .true. !important that if it is lumped this is set to lossy so that thin-wires does the bonding correctly !bug agb 120123 test_GGGbugresis_wire_stoch_foragasconbug
           allocate(sgg%Med(contamedia)%lumped(1))
            sgg%Med(contamedia)%lumped(1)%resistor =.false.
            sgg%Med(contamedia)%lumped(1)%inductor =.true.
            sgg%Med(contamedia)%lumped(1)%capacitor=.false.
            sgg%Med(contamedia)%lumped(1)%diode    =.false.
            sgg%Med(contamedia)%lumped(1)%R = this%DielRegs%lins(i)%R
            sgg%Med(contamedia)%lumped(1)%L = this%DielRegs%lins(i)%L
            sgg%Med(contamedia)%lumped(1)%C = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%R_devia = this%DielRegs%lins(i)%R_devia
            sgg%Med(contamedia)%lumped(1)%L_devia = this%DielRegs%lins(i)%L_devia
            sgg%Med(contamedia)%lumped(1)%C_devia = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%Rtime_on = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%Rtime_off = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%DiodB = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%DiodIsat = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%orient = this%DielRegs%lins(i)%diodeOrientation
         else if (this%DielRegs%lins(i)%capacitor) then
            sgg%Med(contamedia)%Is%Lumped = .true.
            sgg%Med(contamedia)%Is%lossy = .true. !important that if it is lumped this is set to lossy so that thin-wires does the bonding correctly !bug agb 120123 test_GGGbugresis_wire_stoch_foragasconbug
           allocate(sgg%Med(contamedia)%lumped(1))
            sgg%Med(contamedia)%lumped(1)%resistor =.false.
            sgg%Med(contamedia)%lumped(1)%inductor =.false.
            sgg%Med(contamedia)%lumped(1)%capacitor=.true.
            sgg%Med(contamedia)%lumped(1)%diode    =.false.
            sgg%Med(contamedia)%lumped(1)%R = this%DielRegs%lins(i)%R
            sgg%Med(contamedia)%lumped(1)%L = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%C = this%DielRegs%lins(i)%C
            sgg%Med(contamedia)%lumped(1)%R_devia = this%DielRegs%lins(i)%R_devia
            sgg%Med(contamedia)%lumped(1)%L_devia = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%C_devia = this%DielRegs%lins(i)%C_devia
            sgg%Med(contamedia)%lumped(1)%Rtime_on = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%Rtime_off = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%DiodB = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%DiodIsat = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%orient = this%DielRegs%lins(i)%diodeOrientation
         else if (this%DielRegs%lins(i)%diode) then
!!!27/08/15 diodes not yet supported
            write(buff, '(a)')    'Lumped Diodes currently unsupported. .'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
!!!
            sgg%Med(contamedia)%Is%Lumped = .true.
            sgg%Med(contamedia)%Is%lossy = .true. !important that if it is lumped this is set to lossy so that thin-wires does the bonding correctly !bug agb 120123 test_GGGbugresis_wire_stoch_foragasconbug
           allocate(sgg%Med(contamedia)%lumped(1))
            sgg%Med(contamedia)%lumped(1)%resistor =.false.
            sgg%Med(contamedia)%lumped(1)%inductor =.false.
            sgg%Med(contamedia)%lumped(1)%capacitor=.false.
            sgg%Med(contamedia)%lumped(1)%diode    =.true.
            sgg%Med(contamedia)%lumped(1)%R = this%DielRegs%lins(i)%R
            sgg%Med(contamedia)%lumped(1)%Rtime_on = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%Rtime_off = 0.0 !irrelevant
            sgg%Med(contamedia)%lumped(1)%L = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%C = 0.0_RKIND
            sgg%Med(contamedia)%lumped(1)%DiodB = this%DielRegs%lins(i)%DiodB
            sgg%Med(contamedia)%lumped(1)%DiodIsat = this%DielRegs%lins(i)%DiodIsat
            sgg%Med(contamedia)%lumped(1)%orient = this%DielRegs%lins(i)%diodeOrientation
         else
            sgg%Med(contamedia)%Is%Lumped = .false.
            if (.not. this%DielRegs%lins(i)%plain) then
               write(buff, '(a)')    'Buggy error 1 in preprocess lumped. .'
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
         end if
!!!end lumped
         tama2 = (this%DielRegs%lins(i)%n_c2P)
         do j = 1, tama2
            gridPoint%XI = this%DielRegs%lins(i)%c2P(j)%XI
            gridPoint%XE = this%DielRegs%lins(i)%c2P(j)%XE
            gridPoint%YI = this%DielRegs%lins(i)%c2P(j)%YI
            gridPoint%YE = this%DielRegs%lins(i)%c2P(j)%YE
            gridPoint%ZI = this%DielRegs%lins(i)%c2P(j)%ZI
            gridPoint%ZE = this%DielRegs%lins(i)%c2P(j)%ZE
            orientationIndex = this%DielRegs%lins(i)%c2P(j)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%DielRegs%lins(i)%c2P(j)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
         end do
         tama3 = (this%DielRegs%lins(i)%n_c1P)
         do j = 1, tama3
            gridPoint%XI = this%DielRegs%lins(i)%c1P(j)%XI
            gridPoint%XE = this%DielRegs%lins(i)%c1P(j)%XI
            gridPoint%YI = this%DielRegs%lins(i)%c1P(j)%YI
            gridPoint%YE = this%DielRegs%lins(i)%c1P(j)%YI
            gridPoint%ZI = this%DielRegs%lins(i)%c1P(j)%ZI
            gridPoint%ZE = this%DielRegs%lins(i)%c1P(j)%ZI
            orientationIndex = this%DielRegs%lins(i)%c1P(j)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%DielRegs%lins(i)%c1P(j)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
         end do
      end do


      !Anisotropic materials
      !materialList
      !BODIES
      tama = (this%ANIMATS%nvols)
      do i = 1, tama
         contamedia = contamedia + 1
        allocate(sgg%Med(contamedia)%Anisotropic(1))
         sgg%Med(contamedia)%Is%Anisotropic = .TRUE.
         sgg%Med(contamedia)%Priority = prior_AB
         sgg%Med(contamedia)%Anisotropic(1)%Epr = this%ANIMATS%vols(i)%eps / Eps0
         sgg%Med(contamedia)%Anisotropic(1)%Sigma = this%ANIMATS%vols(i)%Sigma
         sgg%Med(contamedia)%Anisotropic(1)%Mur = this%ANIMATS%vols(i)%mu / Mu0
         sgg%Med(contamedia)%Anisotropic(1)%SigmaM = this%ANIMATS%vols(i)%SigmaM
         tama2 = (this%ANIMATS%vols(i)%n_c2P)
         do j = 1, tama2
            gridPoint%XI = this%ANIMATS%vols(i)%c2P(j)%XI
            gridPoint%XE = this%ANIMATS%vols(i)%c2P(j)%XE
            gridPoint%YI = this%ANIMATS%vols(i)%c2P(j)%YI
            gridPoint%YE = this%ANIMATS%vols(i)%c2P(j)%YE
            gridPoint%ZI = this%ANIMATS%vols(i)%c2P(j)%ZI
            gridPoint%ZE = this%ANIMATS%vols(i)%c2P(j)%ZE
            numertag = searchtag(tagtype,this%ANIMATS%vols(i)%c2P(j)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
         tama3 = (this%ANIMATS%vols(i)%n_c1P)
         do j = 1, tama3
            gridPoint%XI = this%ANIMATS%vols(i)%c1P(j)%XI
            gridPoint%XE = this%ANIMATS%vols(i)%c1P(j)%XI
            gridPoint%YI = this%ANIMATS%vols(i)%c1P(j)%YI
            gridPoint%YE = this%ANIMATS%vols(i)%c1P(j)%YI
            gridPoint%ZI = this%ANIMATS%vols(i)%c1P(j)%ZI
            gridPoint%ZE = this%ANIMATS%vols(i)%c1P(j)%ZI
            !
            numertag = searchtag(tagtype,this%ANIMATS%vols(i)%c1P(j)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
      end do
      !SURFs
      tama = (this%ANIMATS%nsurfs)
      do i = 1, tama
         contamedia = contamedia + 1
        allocate(sgg%Med(contamedia)%Anisotropic(1))
         sgg%Med(contamedia)%Is%Anisotropic = .TRUE.
         sgg%Med(contamedia)%Priority = prior_IS
         sgg%Med(contamedia)%Anisotropic(1)%Epr = this%ANIMATS%surfs(i)%eps / Eps0
         sgg%Med(contamedia)%Anisotropic(1)%Sigma = this%ANIMATS%surfs(i)%Sigma
         sgg%Med(contamedia)%Anisotropic(1)%Mur = this%ANIMATS%surfs(i)%mu / Mu0
         sgg%Med(contamedia)%Anisotropic(1)%SigmaM = this%ANIMATS%surfs(i)%SigmaM
         tama2 = (this%ANIMATS%surfs(i)%n_c2P)
         do j = 1, tama2
            gridPoint%XI = this%ANIMATS%surfs(i)%c2P(j)%XI
            gridPoint%XE = this%ANIMATS%surfs(i)%c2P(j)%XE
            gridPoint%YI = this%ANIMATS%surfs(i)%c2P(j)%YI
            gridPoint%YE = this%ANIMATS%surfs(i)%c2P(j)%YE
            gridPoint%ZI = this%ANIMATS%surfs(i)%c2P(j)%ZI
            gridPoint%ZE = this%ANIMATS%surfs(i)%c2P(j)%ZE
            orientationIndex = this%ANIMATS%surfs(i)%c2P(j)%or
            numertag = searchtag(tagtype,this%ANIMATS%surfs(i)%c2P(j)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
         tama3 = (this%ANIMATS%surfs(i)%n_c1P)
         do j = 1, tama3
            gridPoint%XI = this%ANIMATS%surfs(i)%c1P(j)%XI
            gridPoint%XE = this%ANIMATS%surfs(i)%c1P(j)%XI
            gridPoint%YI = this%ANIMATS%surfs(i)%c1P(j)%YI
            gridPoint%YE = this%ANIMATS%surfs(i)%c1P(j)%YI
            gridPoint%ZI = this%ANIMATS%surfs(i)%c1P(j)%ZI
            gridPoint%ZE = this%ANIMATS%surfs(i)%c1P(j)%ZI
            orientationIndex = this%ANIMATS%surfs(i)%c1P(j)%or
            numertag = searchtag(tagtype,this%ANIMATS%surfs(i)%c1P(j)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
      end do
      !LINs
      tama = (this%ANIMATS%nLINS)
      do i = 1, tama
         contamedia = contamedia + 1
        allocate(sgg%Med(contamedia)%Anisotropic(1))
         sgg%Med(contamedia)%Is%Anisotropic = .TRUE.
         sgg%Med(contamedia)%Priority = prior_IL
         sgg%Med(contamedia)%Anisotropic(1)%Epr = this%ANIMATS%lins(i)%eps / Eps0
         sgg%Med(contamedia)%Anisotropic(1)%Sigma = this%ANIMATS%lins(i)%Sigma
         sgg%Med(contamedia)%Anisotropic(1)%Mur = this%ANIMATS%lins(i)%mu / Mu0
         sgg%Med(contamedia)%Anisotropic(1)%SigmaM = this%ANIMATS%lins(i)%SigmaM
         tama2 = (this%ANIMATS%lins(i)%n_c2P)
         do j = 1, tama2
            gridPoint%XI = this%ANIMATS%lins(i)%c2P(j)%XI
            gridPoint%XE = this%ANIMATS%lins(i)%c2P(j)%XE
            gridPoint%YI = this%ANIMATS%lins(i)%c2P(j)%YI
            gridPoint%YE = this%ANIMATS%lins(i)%c2P(j)%YE
            gridPoint%ZI = this%ANIMATS%lins(i)%c2P(j)%ZI
            gridPoint%ZE = this%ANIMATS%lins(i)%c2P(j)%ZE
            orientationIndex = this%ANIMATS%lins(i)%c2P(j)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%ANIMATS%lins(i)%c2P(j)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
         end do
         tama3 = (this%ANIMATS%lins(i)%n_c1P)
         do j = 1, tama3
            gridPoint%XI = this%ANIMATS%lins(i)%c1P(j)%XI
            gridPoint%XE = this%ANIMATS%lins(i)%c1P(j)%XI
            gridPoint%YI = this%ANIMATS%lins(i)%c1P(j)%YI
            gridPoint%YE = this%ANIMATS%lins(i)%c1P(j)%YI
            gridPoint%ZI = this%ANIMATS%lins(i)%c1P(j)%ZI
            gridPoint%ZE = this%ANIMATS%lins(i)%c1P(j)%ZI
            orientationIndex = this%ANIMATS%lins(i)%c1P(j)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%ANIMATS%lins(i)%c1P(j)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
         end do
      end do
      !frequency dependent materials
      !bodies
      !
      tama = this%FRQDEPMATS%nvols
      do i = 1, tama
         contamedia = contamedia + 1
         nullify(fdgeom)
         fdgeom=>this%FRQDEPMATS%vols(i)
         call asignadisper(fdgeom)
         !geometry
         !!!!!!!!!

         tama2 = this%FRQDEPMATS%vols(i)%n_C
         do j = 1, tama2
            gridPoint%XI = this%FRQDEPMATS%vols(i)%C(j)%XI
            gridPoint%XE = this%FRQDEPMATS%vols(i)%C(j)%XE
            gridPoint%YI = this%FRQDEPMATS%vols(i)%C(j)%YI
            gridPoint%YE = this%FRQDEPMATS%vols(i)%C(j)%YE
            gridPoint%ZI = this%FRQDEPMATS%vols(i)%C(j)%ZI
            gridPoint%ZE = this%FRQDEPMATS%vols(i)%C(j)%ZE
            numertag = searchtag(tagtype,this%FRQDEPMATS%vols(i)%C(j)%tag)
            call CreateVolumeMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, contamedia)
         end do
      end do


      !SURFs
      tama = this%FRQDEPMATS%nsurfs
      do i = 1, tama
         contamedia = contamedia + 1
         nullify(fdgeom)
         fdgeom=>this%FRQDEPMATS%surfs(i)
         call asignadisper(fdgeom)

         tama2 = this%FRQDEPMATS%surfs(i)%n_C
         do j = 1, tama2
            gridPoint%XI = this%FRQDEPMATS%surfs(i)%C(j)%XI
            gridPoint%XE = this%FRQDEPMATS%surfs(i)%C(j)%XE
            gridPoint%YI = this%FRQDEPMATS%surfs(i)%C(j)%YI
            gridPoint%YE = this%FRQDEPMATS%surfs(i)%C(j)%YE
            gridPoint%ZI = this%FRQDEPMATS%surfs(i)%C(j)%ZI
            gridPoint%ZE = this%FRQDEPMATS%surfs(i)%C(j)%ZE
            orientationIndex = this%FRQDEPMATS%surfs(i)%C(j)%or
            numertag = searchtag(tagtype,this%FRQDEPMATS%surfs(i)%C(j)%tag)
            call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia)
         end do
      end do
      !LINs
      tama = this%FRQDEPMATS%nLINS
      do i = 1, tama
         contamedia = contamedia + 1
         nullify(fdgeom)
         fdgeom=>this%FRQDEPMATS%lins(i)
         call asignadisper(fdgeom)

         tama2 = this%FRQDEPMATS%lins(i)%n_C
         do j = 1, tama2
            gridPoint%XI = this%FRQDEPMATS%lins(i)%C(j)%XI
            gridPoint%XE = this%FRQDEPMATS%lins(i)%C(j)%XE
            gridPoint%YI = this%FRQDEPMATS%lins(i)%C(j)%YI
            gridPoint%YE = this%FRQDEPMATS%lins(i)%C(j)%YE
            gridPoint%ZI = this%FRQDEPMATS%lins(i)%C(j)%ZI
            gridPoint%ZE = this%FRQDEPMATS%lins(i)%C(j)%ZE
            orientationIndex = this%FRQDEPMATS%lins(i)%C(j)%or
            isathinwire = .FALSE.
            numertag = searchtag(tagtype,this%FRQDEPMATS%lins(i)%C(j)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
         end do
      end do
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !ISOTROPIC Multiports
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      inicontamedia = contamedia + 1
      maxcontamedia = contamedia
      tama = this%LossyThinSurfs%length
      do j = 1, tama
         !carbon Multiports definitely
         if (this%LossyThinSurfs%cs(j)%numLayers==0) then
            this%LossyThinSurfs%cs(j)%numLayers=1
            allocate(this%LossyThinSurfs%cs(j)%SigmaM(1))
            allocate(this%LossyThinSurfs%cs(j)%Sigma(1))
            allocate(this%LossyThinSurfs%cs(j)%EPS(1))
            allocate(this%LossyThinSurfs%cs(j)%MU(1))
            allocate(this%LossyThinSurfs%cs(j)%thk(1))

            !_for_devia 090519
            allocate(this%LossyThinSurfs%cs(j)%SigmaM_devia(1))
            allocate(this%LossyThinSurfs%cs(j)%Sigma_devia(1))
            allocate(this%LossyThinSurfs%cs(j)%EPS_devia(1))
            allocate(this%LossyThinSurfs%cs(j)%MU_devia(1))
            allocate(this%LossyThinSurfs%cs(j)%thk_devia(1))
            !!!

            this%LossyThinSurfs%cs(J)%SigmaM(1)=0.0_RKIND !TRICK SO THAT WHEN IT HAS NO LAYERS (READING FROM POLES/RESIDUES FILE) IT DOES NOT CRASH
            this%LossyThinSurfs%cs(J)%Sigma(1)=0.0_RKIND
            this%LossyThinSurfs%cs(J)%EPS(1)=EPS0
            this%LossyThinSurfs%cs(J)%MU(1)=MU0
            this%LossyThinSurfs%cs(J)%thk(1)=-1.0

            !_for_devia 090519
            this%LossyThinSurfs%cs(J)%SigmaM_devia(1)=0.0_RKIND
            this%LossyThinSurfs%cs(J)%Sigma_devia(1)=0.0_RKIND
            this%LossyThinSurfs%cs(J)%EPS_devia(1)=0.0_RKIND
            this%LossyThinSurfs%cs(J)%MU_devia(1)=0.0_RKIND
            this%LossyThinSurfs%cs(J)%thk_devia(1)=0.0_RKIND
            !!!
            !!!commented out on 120219 because it does not get along well with Semba !I do not understand the malonyedispersive comment now!!!120219
            !!!     write(buff, '(a)')    'pre1_Error:  SGBC materials must have at least one layyer even in dummy for malonyedispersive'
            !!!     call WarnErrReport (buff,.true.)
         end if


         if (abs(this%LossyThinSurfs%cs(j)%SigmaM(1)) <= 1.0e-2_RKIND) then  !!!careful 210319 it is nonsense that we still have to use the magnetic conductivity flag to call SGBC in 2015!!!
            this%LossyThinSurfs%cs(j)%SigmaM = 0.0_RKIND
            if (.not.mibc) then
               !if (this%LossyThinSurfs%cs(j)%numcapas >1) then
               !   write(buff, '(a)')    'pre1_Warning:  SGBC materials are just averaged for multilayered structures.'// &
               !   ' Use preferably -mibc instead.'
               !   call WarnErrReport (buff)
               !end if
               SGBC=.true. !if the conductivity is 0.0_RKIND (or nearly) use SGBC directly
               mibc=.false.
            end if
         end if
         if (this%LossyThinSurfs%cs(j)%SigmaM(1) >= 0.0_RKIND) then
            !SURFs (they are always surfs)
            !
            tama2 = this%LossyThinSurfs%cs(j)%nc
            mincontamedia = maxcontamedia + 1
            MultiportFile = trim (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z11.txt'
            do i = 1, tama2
               orientationIndex = this%LossyThinSurfs%cs(j)%C(i)%or
               gridPoint%XI = this%LossyThinSurfs%cs(j)%C(i)%XI
               gridPoint%XE = this%LossyThinSurfs%cs(j)%C(i)%XE
               gridPoint%YI = this%LossyThinSurfs%cs(j)%C(i)%YI
               gridPoint%YE = this%LossyThinSurfs%cs(j)%C(i)%YE
               gridPoint%ZI = this%LossyThinSurfs%cs(j)%C(i)%ZI
               gridPoint%ZE = this%LossyThinSurfs%cs(j)%C(i)%ZE
               existia = .FALSE.
               doexis: do k = inicontamedia, maxcontamedia
                  if (trim(adjustl(sgg%Med(k)%multiport(1)%multiportFileZ11)) == trim(adjustl(MultiportFile))) then
                     if (sgg%Med(k)%multiport(1)%Multiportdir == orientationIndex) then
                        contamedia = k
                        existia = .TRUE.
                        exit doexis
                     end if
                  end if
               end do doexis

               if (.NOT. existia) then
                  maxcontamedia = maxcontamedia + 1
                  contamedia = maxcontamedia
                 allocate(sgg%Med(contamedia)%multiport(1))
                  !
                  if ((this%LossyThinSurfs%cs(j)%numLayers >1).and.SGBCDispersive) then
                     write(buff, *)    'ERROR in SGBCs Number of layers >1 still unsupported for SGBCDispersive. '
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if
                  !
                  allocate(sgg%Med(contamedia)%Multiport(1)%epr(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%mur(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%sigma(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%sigmam(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%width(1:this%LossyThinSurfs%cs(j)%numLayers))
                  !_for_devia 090519
                  allocate(sgg%Med(contamedia)%Multiport(1)%epr_devia(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%mur_devia(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%sigma_devia(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%sigmaM_devia(1:this%LossyThinSurfs%cs(j)%numLayers), &
                     sgg%Med(contamedia)%Multiport(1)%width_devia(1:this%LossyThinSurfs%cs(j)%numLayers))
                  !!!
                  pointXI = Max (gridPoint%XI, Min(BoundingBox%XI, BoundingBox%XE))
                  pointYI = Max (gridPoint%YI, Min(BoundingBox%YI, BoundingBox%YE))
                  pointZI = Max (gridPoint%ZI, Min(BoundingBox%ZI, BoundingBox%ZE))

                  !!!!!!!!it was wrong before. bug summer 140815
                  if(.not.((pointXI>=sgg%allocDxI).and.(pointXI<=sgg%allocDxE))) then
                     pointXI= sgg%allocDxI
                     write(buff, *)    'precompo 2: Readjusting composite init point. Only ignore if parts of the geometry fall out of the the domain deliberately (only if manual clipping)',pointXI,pointYI,pointZI,sgg%allocDxI,sgg%allocDyI,sgg%allocDzI
                     call log_msg(LOG_ERROR, 'PREPROCESS', buff)
                  end if
                  if(.not.((pointYI>=sgg%allocDyI).and.(pointYI<=sgg%allocDyE))) then
                     pointYI= sgg%allocDyI
                     write(buff, *)    'precompo 2: Readjusting composite init point. Only ignore if parts of the geometry fall out of the the domain deliberately (only if manual clipping)',pointXI,pointYI,pointZI,sgg%allocDxI,sgg%allocDyI,sgg%allocDzI
                     call log_msg(LOG_ERROR, 'PREPROCESS', buff)
                  end if
                  if(.not.((pointZI>=sgg%allocDzI).and.(pointZI<=sgg%allocDzE))) then
                     pointZI= sgg%allocDzI
                     write(buff, *)    'precompo 2: Readjusting composite init point. Only ignore if parts of the geometry fall out of the the domain deliberately (only if manual clipping)',pointXI,pointYI,pointZI,sgg%allocDxI,sgg%allocDyI,sgg%allocDzI
                     call log_msg(LOG_ERROR, 'PREPROCESS', buff)
                  end if
                  isInside = (pointXI>=sgg%allocDxI).and.(pointXI<=sgg%allocDxE).and. &
                     (pointYI>=sgg%allocDyI).and.(pointYI<=sgg%allocDyE).and. &
                     (pointZI>=sgg%allocDzI).and.(pointZI<=sgg%allocDzE)
                  delta=-1.0_RKIND
                  if (isInside) then
                     select case (abs(this%LossyThinSurfs%cs(j)%C(i)%or))
                      case (IEX)
                        delta=(sgg%DX(pointXI)+sgg%DX(pointXI-1))/2.0_RKIND
                      case (IEY)
                        delta=(sgg%DY(pointYI)+sgg%Dy(pointYI-1))/2.0_RKIND
                      case (IEZ)
                        delta=(sgg%DZ(pointZI)+sgg%Dz(pointZI-1))/2.0_RKIND
                      case default
                        write(buff, '(a)')    'Buggy error 1 in preprocess composites. .'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end select
                  else
                     write(buff, '(a)')    'Buggy error 2 in preprocess composites. .'
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if
                  sgg%Med(contamedia)%Multiport(1)%numLayers = this%LossyThinSurfs%cs(j)%numLayers
                  !the specified one
                  sgg%Med(contamedia)%Multiport(1)%Multiportdir = this%LossyThinSurfs%cs(j)%C(i)%or
                  do I_=1,sgg%Med(contamedia)%Multiport(1)%numLayers
                     if (sgg%Med(contamedia)%Multiport(1)%Multiportdir>0) then
                        j_=i_
                     else
                        j_=sgg%Med(contamedia)%Multiport(1)%numLayers-i_+1 !flip it (non-symmetric media) !0121
                     end if
                     sgg%Med(contamedia)%Multiport(1)%epr         (j_) =  this%LossyThinSurfs%cs(j)%eps               (i_)    / Eps0
                     sgg%Med(contamedia)%Multiport(1)%mur         (j_) =  this%LossyThinSurfs%cs(j)%mu                (i_)    / mu0
                     sgg%Med(contamedia)%Multiport(1)%sigma       (j_) =  this%LossyThinSurfs%cs(j)%Sigma             (i_)
                     sgg%Med(contamedia)%Multiport(1)%sigmam      (j_) =  abs(this%LossyThinSurfs%cs(j)%Sigmam        (i_))
                     sgg%Med(contamedia)%Multiport(1)%width       (j_) =  this%LossyThinSurfs%cs(j)%thk               (i_)

                     !_for_devia 090519
                     sgg%Med(contamedia)%Multiport(1)%epr_devia   (j_) =  this%LossyThinSurfs%cs(j)%eps_devia         (i_)    / Eps0
                     sgg%Med(contamedia)%Multiport(1)%mur_devia   (j_) =  this%LossyThinSurfs%cs(j)%MU_devia          (i_)    / mu0
                     sgg%Med(contamedia)%Multiport(1)%sigma_devia (j_) =  this%LossyThinSurfs%cs(j)%Sigma_devia       (i_)
                     sgg%Med(contamedia)%Multiport(1)%sigmaM_devia(j_) =  abs(this%LossyThinSurfs%cs(j)%SigmaM_devia  (i_))
                     sgg%Med(contamedia)%Multiport(1)%width_devia (j_) =  this%LossyThinSurfs%cs(j)%thk_devia         (i_)
                  end do

                  rdummy=maxval(abs(this%LossyThinSurfs%cs(j)%MU_devia))+maxval(abs(this%LossyThinSurfs%cs(j)%SigmaM_devia))
                  if (rdummy>1.0e-15_RKIND) then
                     write(buff, '(a)')    'Non null deviations found in sigmam or mu in composites. Still unsupported.'
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if

                  !!!
                  sgg%Med(contamedia)%Priority = prior_CS
                  sgg%Med(contamedia)%Epr   = this%LossyThinSurfs%cs(j)%eps(1) / Eps0
                  sgg%Med(contamedia)%Sigma =this%LossyThinSurfs%cs(j)%Sigma(1)
                  sgg%Med(contamedia)%Mur = this%LossyThinSurfs%cs(j)%mu(1) / Mu0
                  sgg%Med(contamedia)%SigmaM = abs(this%LossyThinSurfs%cs(j)%SigmaM(1)) !may be negative
                  if (mibc) then
                     sgg%Med(contamedia)%Is%multiport = .TRUE.
                     sgg%Med(contamedia)%Is%Lossy = .true.
                  else if (SGBC) then
                     sgg%Med(contamedia)%Is%SGBC = .TRUE.
                     sgg%Med(contamedia)%Is%Lossy = .true.
                     if (SGBCDispersive)   sgg%Med(contamedia)%Is%SGBCDispersive = .TRUE.
                  else
                     write(buff, '(a)')    'Some -mibc -sgbc switch should be used for Composites.'
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if
                  sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.

                  sgg%Med(contamedia)%multiport(1)%multiportFileZ11 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z11.txt'
                  sgg%Med(contamedia)%multiport(1)%multiportFileZ22 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z22.txt'
                  sgg%Med(contamedia)%multiport(1)%multiportFileZ12 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z12.txt'
                  sgg%Med(contamedia)%multiport(1)%multiportFileZ21 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z12.txt'
                  !
                  if (mibc) then  
                     sgg%Med(contamedia)%Is%SGBC = .false.
                     sgg%Med(contamedia)%Is%SGBCDispersive = .false.
                     sgg%Med(contamedia)%Is%Lossy = .true.

                     errnofile1=.false.
                     errnofile2=.false.
                     errnofile3=.false.
                     errnofile4=.false.
                     pozi=index(sgg%Med(contamedia)%Multiport(1)%multiportFileZ11,'_z11.txt')
                     multiportfile2=trim(adjustl(sgg%Med(contamedia)%Multiport(1)%multiportFileZ11(1:pozi-1)))
                     inquire(file=trim(adjustl(multiportfile2)), EXIST=errnofile1)
                     inquire(file=trim(adjustl(sgg%Med(contamedia)%Multiport(1)%multiportFileZ11)), EXIST=errnofile2)
                     inquire(file=trim(adjustl(sgg%Med(contamedia)%Multiport(1)%multiportFileZ12)), EXIST=errnofile3)
                     inquire(file=trim(adjustl(sgg%Med(contamedia)%Multiport(1)%multiportFileZ22)), EXIST=errnofile4)

                     if (.not.(errnofile1.or.(errnofile2.and.errnofile3.and.errnofile4))) then
                        buff='Neither New nor Old style mibc FILE '//trim(adjustl(multiportfile2))//' EXISTS.'
                        call log_msg(LOG_ERROR, 'PREPROCESS', buff)
                     end if
                  end if
                  !
               end if
               !
               !
               numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
               call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
               & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
               & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
               & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
               & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
               & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
               & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
               & contamedia)
            end do
         end if
         !Multiports
      end do
      contamedia = maxcontamedia
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !end ISOTROPIC multiports
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !ANISOTROPIC Multiports
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      inicontamedia = contamedia + 1
      maxcontamedia = contamedia
      tama = this%LossyThinSurfs%length
      do j = 1, tama
         !carbon Multiports definitely
         if (this%LossyThinSurfs%cs(j)%SigmaM(1) < 0.0_RKIND) then
            !SURFs (they are always surfs)
            tama2 = this%LossyThinSurfs%cs(j)%nc
            mincontamedia = maxcontamedia + 1
            MultiportFile =  trim (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z11.txt'
            do i = 1, tama2
               orientationIndex = this%LossyThinSurfs%cs(j)%C(i)%or
               gridPoint%XI = this%LossyThinSurfs%cs(j)%C(i)%XI
               gridPoint%XE = this%LossyThinSurfs%cs(j)%C(i)%XE
               gridPoint%YI = this%LossyThinSurfs%cs(j)%C(i)%YI
               gridPoint%YE = this%LossyThinSurfs%cs(j)%C(i)%YE
               gridPoint%ZI = this%LossyThinSurfs%cs(j)%C(i)%ZI
               gridPoint%ZE = this%LossyThinSurfs%cs(j)%C(i)%ZE
               existia = .FALSE.
               doexis2: do k = inicontamedia, maxcontamedia
                  if (trim(adjustl(sgg%Med(k)%AnisMultiport(1)%multiportFileZ11)) == trim(adjustl(MultiportFile))) then
                     if (sgg%Med(k)%AnisMultiport(1)%Multiportdir == orientationIndex) then
                        contamedia = k
                        existia = .TRUE.
                        exit doexis2
                     end if
                  end if
               end do doexis2
               if (.NOT. existia) then
                  maxcontamedia = maxcontamedia + 1
                  contamedia = maxcontamedia
                 allocate(sgg%Med(contamedia)%AnisMultiport(1))
                  !
                  !

                  if (this%LossyThinSurfs%cs(j)%numLayers >1) then
                     write(buff, '(a)')    'Anisotropic multiport materials unsupported for multilayered structures.'
                     call log_msg(LOG_ERROR, 'PREPROCESS', buff)
                  end if
                  pointXI = Max (gridPoint%XI, Min(BoundingBox%XI, BoundingBox%XE)) !copied from healer
                  pointYI = Max (gridPoint%YI, Min(BoundingBox%YI, BoundingBox%YE))
                  pointZI = Max (gridPoint%ZI, Min(BoundingBox%ZI, BoundingBox%ZE))

                  if(.not.((pointXI>=sgg%allocDxI).and.(pointXI<=sgg%allocDxE))) pointXI= sgg%allocDxI
                  if(.not.((pointYI>=sgg%allocDyI).and.(pointYI<=sgg%allocDyE))) pointYI= sgg%allocDyI
                  if(.not.((pointZI>=sgg%allocDzI).and.(pointZI<=sgg%allocDzE))) pointZI= sgg%allocDzI
                  write(buff, '(a)')    'precompo 2: Readjusting composite init point. Only ignore if parts of the geometry fall out of the the domain deliberately (only if manual clipping)'
                  call log_msg(LOG_ERROR, 'PREPROCESS', buff)

                  isInside = (pointXI>=sgg%allocDxI).and.(pointXI<=sgg%allocDxE).and. &
                     (pointYI>=sgg%allocDyI).and.(pointYI<=sgg%allocDyE).and. &
                     (pointZI>=sgg%allocDzI).and.(pointZI<=sgg%allocDzE)
                  delta=-1.0_RKIND
                  if (isInside) then
                     select case (abs(this%LossyThinSurfs%cs(j)%C(i)%or))
                      case (IEX)
                        delta=(sgg%DX(pointXI)+sgg%DX(pointXI-1))/2.0_RKIND
                      case (IEY)
                        delta=(sgg%DY(pointYI)+sgg%Dy(pointYI-1))/2.0_RKIND
                      case (IEZ)
                        delta=(sgg%DZ(pointZI)+sgg%Dz(pointZI-1))/2.0_RKIND
                      case default
                        write(buff, '(a)')    'Buggy error 1 in preprocess composites. .'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end select
                  else
                     write(buff, '(a)')    'Buggy error 2 in preprocess composites. .'
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if
                  sgg%Med(contamedia)%AnisMultiport(1)%Multiportdir = this%LossyThinSurfs%cs(j)%C(i)%or
                  sgg%Med(contamedia)%AnisMultiport(1)%epr    = this%LossyThinSurfs%cs(j)%eps / Eps0
                  sgg%Med(contamedia)%AnisMultiport(1)%mur    =  this%LossyThinSurfs%cs(j)%mu / mu0
                  sgg%Med(contamedia)%AnisMultiport(1)%sigma  =  this%LossyThinSurfs%cs(j)%Sigma
                  sgg%Med(contamedia)%AnisMultiport(1)%sigmam =  abs(this%LossyThinSurfs%cs(j)%Sigmam)
                  sgg%Med(contamedia)%AnisMultiport(1)%width  =  this%LossyThinSurfs%cs(j)%thk
                  sgg%Med(contamedia)%Priority = prior_CS
                  sgg%Med(contamedia)%Epr    =this%LossyThinSurfs%cs(j)%eps(1) / Eps0
                  sgg%Med(contamedia)%Sigma =this%LossyThinSurfs%cs(j)%Sigma(1)
                  sgg%Med(contamedia)%Mur = this%LossyThinSurfs%cs(j)%mu(1) / Mu0
                  sgg%Med(contamedia)%SigmaM = abs(this%LossyThinSurfs%cs(j)%SigmaM(1)) !may be negative
                  !
                  if (mibc) then
                     sgg%Med(contamedia)%Is%Anismultiport = .TRUE.
                     sgg%Med(contamedia)%Is%Lossy = .TRUE.
                  else
                     write(buff, '(a)')    'Some -mibc -sgbc switch should be used for Anisotropic Composites.'
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if

                  sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.

                  sgg%Med(contamedia)%AnisMultiport(1)%multiportFileZ11 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z11.txt'
                  sgg%Med(contamedia)%AnisMultiport(1)%multiportFileZ22 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z22.txt'
                  sgg%Med(contamedia)%AnisMultiport(1)%multiportFileZ12 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z12.txt'
                  sgg%Med(contamedia)%AnisMultiport(1)%multiportFileZ21 =  trim &
                  & (adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z12.txt'
                  !
               end if
               !
               !
               !
               !
               numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
               call CreateSurfaceMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
               & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
               & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
               & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
               & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
               & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
               & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
               & contamedia)
            end do
         end if
         !Multiports
      end do
      contamedia = maxcontamedia
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !end ANISOTROPIC multiports
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !Multiports lossy padding
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if (abs(attfactor-1.0_RKIND) > 1.0e-12_RKIND) then
         tama = this%LossyThinSurfs%length
         do j = 1, tama
            tama2 = this%LossyThinSurfs%cs(j)%nc
            contamedia = contamedia + 1
            do i = 1, tama2
               orientationIndex = this%LossyThinSurfs%cs(j)%C(i)%or
               !IT IS A free-space multiportpadding WITH THE PRIORITY OF A MULTIPORT with magnetic conductivity that will later be unset
               sgg%Med(contamedia)%Priority = prior_CS
               sgg%Med(contamedia)%Is%multiport = .FALSE.
               sgg%Med(contamedia)%Is%ANISmultiport = .FALSE.
               sgg%Med(contamedia)%Is%MultiportPadding = .TRUE.
               sgg%Med(contamedia)%Is%Lossy = .TRUE.
               sgg%Med(contamedia)%Is%DIELECTRIC = .False.
               sgg%Med(contamedia)%Epr = 1.0_RKIND !this%LossyThinSurfs%cs(j)%eps / Eps0
               sgg%Med(contamedia)%Sigma = 0.0_RKIND !abs(this%LossyThinSurfs%cs(j)%Sigma) !may be negative
               sgg%Med(contamedia)%Mur = 1.0_RKIND !this%LossyThinSurfs%cs(j)%mu / Mu0
               sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
               !provisionally (it will later be adjusted with the correct sigmam)
               sgg%Med(contamedia)%SigmaM = 0.0_RKIND !abs(this%LossyThinSurfs%cs(j)%Sigma) !may be negative

               gridPoint%XI = this%LossyThinSurfs%cs(j)%C(i)%XI
               gridPoint%XE = this%LossyThinSurfs%cs(j)%C(i)%XE
               gridPoint%YI = this%LossyThinSurfs%cs(j)%C(i)%YI
               gridPoint%YE = this%LossyThinSurfs%cs(j)%C(i)%YE
               gridPoint%ZI = this%LossyThinSurfs%cs(j)%C(i)%ZI
               gridPoint%ZE = this%LossyThinSurfs%cs(j)%C(i)%ZE
               !!

               select case (Abs(orientationIndex))
                case (IEX)
                  gridPoint%XI = this%LossyThinSurfs%cs(j)%C(i)%XI
                  gridPoint%XE = this%LossyThinSurfs%cs(j)%C(i)%XI
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,   &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE,   &
                     Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE,   &
                     Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE,   &
                     Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE,   &
                     Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia,   &
                     sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
                  gridPoint%XI = this%LossyThinSurfs%cs(j)%C(i)%XI-1
                  gridPoint%XE = this%LossyThinSurfs%cs(j)%C(i)%XI-1
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,  &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI,   &
                     Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI,   &
                     Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI,   &
                     Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI,   &
                     Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared,   &
                     BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
                case (IEY)
                  gridPoint%YI = this%LossyThinSurfs%cs(j)%C(i)%YI
                  gridPoint%YE = this%LossyThinSurfs%cs(j)%C(i)%YI
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,   &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI,   &
                     Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI,   &
                     Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI,   &
                     Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI,   &
                     Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared,   &
                     BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
                  gridPoint%YI = this%LossyThinSurfs%cs(j)%C(i)%YI-1
                  gridPoint%YE = this%LossyThinSurfs%cs(j)%C(i)%YI-1
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,   &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI,   &
                     Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI,   &
                     Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI,   &
                     Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI,   &
                     Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared,   &
                     BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
                case (IEZ)
                  gridPoint%ZI = this%LossyThinSurfs%cs(j)%C(i)%ZI
                  gridPoint%ZE = this%LossyThinSurfs%cs(j)%C(i)%ZI
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,   &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI,   &
                     Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI,   &
                     Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI,   &
                     Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI,   &
                     Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared,   &
                     BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
                  gridPoint%ZI = this%LossyThinSurfs%cs(j)%C(i)%ZI-1
                  gridPoint%ZE = this%LossyThinSurfs%cs(j)%C(i)%ZI-1
                  numertag = searchtag(tagtype,this%LossyThinSurfs%cs(j)%C(i)%tag)
                  call CreateMagneticSurface (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy,   &
                     media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz,   &
                     Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI,   &
                     Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI,   &
                     Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI,   &
                     Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI,   &
                     Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared,   &
                     BoundingBox, gridPoint, orientationIndex, &
                  & contamedia)
               end select
            end do
         end do
      end if
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !wires
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      oldcontamedia = contamedIA
      tama = this%twires%n_tw
      do j = 1, tama
         contamedia = contamedia + 1
        allocate(sgg%Med(contamedia)%wire(1))
         sgg%Med(contamedia)%Priority = prior_TW

         !
         !background
         !
         sgg%Med(contamedia)%Epr = sgg%Med(1)%Epr
         sgg%Med(contamedia)%Sigma = sgg%Med(1)%Sigma
         sgg%Med(contamedia)%Mur = sgg%Med(1)%Mur
         sgg%Med(contamedia)%SigmaM = sgg%Med(1)%SigmaM
         sgg%Med(contamedia)%Is%ThinWire = .TRUE.
         sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.
         sgg%Med(contamedia)%wire(1)%radius = this%twires%TW(j)%RAD
         sgg%Med(contamedia)%wire(1)%radius_devia = this%twires%TW(j)%RAD_devia
         if (boundwireradius) then
            if (sgg%Med(contamedia)%wire(1)%radius > maxwireradius) sgg%Med(contamedia)%wire(1)%radius=maxwireradius
         end if
         sgg%Med(contamedia)%wire(1)%R = this%twires%TW(j)%RES
         sgg%Med(contamedia)%wire(1)%l = this%twires%TW(j)%IND
         sgg%Med(contamedia)%wire(1)%C = this%twires%TW(j)%CAP
         sgg%Med(contamedia)%wire(1)%P_R = this%twires%TW(j)%P_RES
         sgg%Med(contamedia)%wire(1)%P_l = this%twires%TW(j)%P_IND

         sgg%Med(contamedia)%wire(1)%P_C = this%twires%TW(j)%P_CAP
         if (this%twires%TW(j)%disp) then
            allocate (sgg%Med(contamedia)%wire(1)%disp(1))
            call asignawiredisper(sgg%Med(contamedia)%wire(1)%disp(1), &
               this%twires%TW(j)%dispfile)
         end if
         sgg%Med(contamedia)%wire(1)%LeftEnd = this%twires%TW(j)%LeftEnd
         sgg%Med(contamedia)%wire(1)%RightEnd = this%twires%TW(j)%RightEnd
         sgg%Med(contamedia)%wire(1)%VsourceExists = .FALSE.
         sgg%Med(contamedia)%wire(1)%IsourceExists = .FALSE.
         !
         sgg%Med(contamedia)%wire(1)%HasAbsorbing_RightEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%HasAbsorbing_LeftEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%HasParallel_RightEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%HasParallel_LeftEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%HasSeries_RightEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%HasSeries_LeftEnd = .FALSE.
         sgg%Med(contamedia)%wire(1)%Parallel_R_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_R_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_R_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_R_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_L_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_L_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_L_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_L_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_C_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_C_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_C_RightEnd = 2.0e7_RKIND !shorted 14/2/14
         sgg%Med(contamedia)%wire(1)%Series_C_LeftEnd = 2.0e7_RKIND !shorted 14/2/14
!stoch
         sgg%Med(contamedia)%wire(1)%R_devia = this%twires%TW(j)%RES_devia
         sgg%Med(contamedia)%wire(1)%l_devia = this%twires%TW(j)%IND_devia
         sgg%Med(contamedia)%wire(1)%C_devia = this%twires%TW(j)%CAP_devia

         sgg%Med(contamedia)%wire(1)%Parallel_R_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_R_LeftEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_L_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_L_LeftEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_C_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Parallel_C_LeftEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_R_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_R_LeftEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_L_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_L_LeftEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_C_RightEnd_devia = 0.0_RKIND
         sgg%Med(contamedia)%wire(1)%Series_C_LeftEnd_devia = 0.0_RKIND
!end stoch
         !
         if     (this%twires%TW(j)%TL ==MATERIAL_ABSORBING) then
            sgg%Med(contamedia)%wire(1)%HasAbsorbing_LeftEnd = .TRUE.
         else if (this%twires%TW(j)%TL == PARALLEL_CONS) then
            sgg%Med(contamedia)%wire(1)%HasParallel_LeftEnd = .TRUE.
            sgg%Med(contamedia)%wire(1)%Parallel_R_LeftEnd = this%twires%TW(j)%R_LeftEnd
            sgg%Med(contamedia)%wire(1)%Parallel_L_LeftEnd = this%twires%TW(j)%L_LeftEnd
            sgg%Med(contamedia)%wire(1)%Parallel_C_LeftEnd = this%twires%TW(j)%C_LeftEnd
!
            sgg%Med(contamedia)%wire(1)%Parallel_R_LeftEnd_devia = this%twires%TW(j)%R_LeftEnd_devia
            sgg%Med(contamedia)%wire(1)%Parallel_L_LeftEnd_devia = this%twires%TW(j)%L_LeftEnd_devia
            sgg%Med(contamedia)%wire(1)%Parallel_C_LeftEnd_devia = this%twires%TW(j)%C_LeftEnd_devia

         else if (this%twires%TW(j)%TL == SERIES_CONS) then
            sgg%Med(contamedia)%wire(1)%HasSeries_LeftEnd = .TRUE.
            sgg%Med(contamedia)%wire(1)%Series_R_LeftEnd = this%twires%TW(j)%R_LeftEnd
            sgg%Med(contamedia)%wire(1)%Series_L_LeftEnd = this%twires%TW(j)%L_LeftEnd
            sgg%Med(contamedia)%wire(1)%Series_C_LeftEnd = this%twires%TW(j)%C_LeftEnd
!
            sgg%Med(contamedia)%wire(1)%Series_R_LeftEnd_devia = this%twires%TW(j)%R_LeftEnd_devia
            sgg%Med(contamedia)%wire(1)%Series_L_LeftEnd_devia = this%twires%TW(j)%L_LeftEnd_devia
            sgg%Med(contamedia)%wire(1)%Series_C_LeftEnd_devia = this%twires%TW(j)%C_LeftEnd_devia
         else if (this%twires%TW(j)%TL == DISPERSIVE_CONS) then
            allocate (sgg%Med(contamedia)%wire(1)%disp_LeftEnd(1))
            call asignawiredisper(sgg%Med(contamedia)%wire(1)%disp_LeftEnd(1), &
               this%twires%TW(j)%dispfile_LeftEnd)
         end if
         !

         if     (this%twires%TW(j)%TR ==MATERIAL_ABSORBING) then
            sgg%Med(contamedia)%wire(1)%HasAbsorbing_RightEnd = .TRUE.
         else if (this%twires%TW(j)%TR == PARALLEL_CONS) then
            sgg%Med(contamedia)%wire(1)%HasParallel_RightEnd = .TRUE.
            sgg%Med(contamedia)%wire(1)%Parallel_R_RightEnd = this%twires%TW(j)%R_RightEnd
            sgg%Med(contamedia)%wire(1)%Parallel_L_RightEnd = this%twires%TW(j)%L_RightEnd
            sgg%Med(contamedia)%wire(1)%Parallel_C_RightEnd = this%twires%TW(j)%C_RightEnd
!
            sgg%Med(contamedia)%wire(1)%Parallel_R_RightEnd_devia = this%twires%TW(j)%R_RightEnd_devia
            sgg%Med(contamedia)%wire(1)%Parallel_L_RightEnd_devia = this%twires%TW(j)%L_RightEnd_devia
            sgg%Med(contamedia)%wire(1)%Parallel_C_RightEnd_devia = this%twires%TW(j)%C_RightEnd_devia
         else if (this%twires%TW(j)%TR == SERIES_CONS) then
            sgg%Med(contamedia)%wire(1)%HasSeries_RightEnd = .TRUE.
            sgg%Med(contamedia)%wire(1)%Series_R_RightEnd = this%twires%TW(j)%R_RightEnd
            sgg%Med(contamedia)%wire(1)%Series_L_RightEnd = this%twires%TW(j)%L_RightEnd
            sgg%Med(contamedia)%wire(1)%Series_C_RightEnd = this%twires%TW(j)%C_RightEnd
!
            sgg%Med(contamedia)%wire(1)%Series_R_RightEnd_devia = this%twires%TW(j)%R_RightEnd_devia
            sgg%Med(contamedia)%wire(1)%Series_L_RightEnd_devia = this%twires%TW(j)%L_RightEnd_devia
            sgg%Med(contamedia)%wire(1)%Series_C_RightEnd_devia = this%twires%TW(j)%C_RightEnd_devia

         else if (this%twires%TW(j)%TR == DISPERSIVE_CONS) then
            allocate (sgg%Med(contamedia)%wire(1)%disp_RightEnd(1))
            call asignawiredisper(sgg%Med(contamedia)%wire(1)%disp_RightEnd(1), &
               this%twires%TW(j)%dispfile_RightEnd)
         end if

!stoch
         rdummy=abs(sgg%Med(contamedia)%wire(1)%radius_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%l_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%C_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%Parallel_L_RightEnd_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%Parallel_L_LeftEnd_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%Parallel_C_RightEnd_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%Parallel_C_LeftEnd_devia) &
            +abs(sgg%Med(contamedia)%wire(1)%Series_L_RightEnd_devia)   &
            +abs(sgg%Med(contamedia)%wire(1)%Series_L_LeftEnd_devia)   &
            +abs(sgg%Med(contamedia)%wire(1)%Series_C_RightEnd_devia)   &
            +abs(sgg%Med(contamedia)%wire(1)%Series_C_LeftEnd_devia)
         if (rdummy>1.0e-15_RKIND) then
            write(buff, '(a)')    'Non null deviations found in L, C or radius in wires stoch. Still unsupported.'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
!end stoch
         !
         !this was supported since old versions (single-segment wires). It was accidentally uncommented in R2417 when working on strictnfde after returning from Madrid
         !I comment it out again because we do have the capability for single-segment wires
         !
         !        tama2 = this%twires%TW(j)%N_TWC
         !        if (tama2 == 1) then
         !           call stoponerror(layoutnumber,num_procs,'A WIRE must have at least two segments')
         !        end if
         !
         !this is no longer necessary because I compute it later in wires
         !!record the LeftEnd and RightEnd coordinates (first and last points)
         !!
         !        sgg%Med(contamedia)%wire(1)%LextremoI = this%twires%TW(j)%TWC(1)%i
         !        sgg%Med(contamedia)%wire(1)%LextremoJ = this%twires%TW(j)%TWC(1)%j
         !        sgg%Med(contamedia)%wire(1)%LextremoK = this%twires%TW(j)%TWC(1)%k
         !        orientacionL                          = this%twires%TW(j)%TWC(1)%D
         !        sgg%Med(contamedia)%wire(1)%RextremoI = this%twires%TW(j)%TWC(tama2)%i
         !        sgg%Med(contamedia)%wire(1)%RextremoJ = this%twires%TW(j)%TWC(tama2)%j
         !        sgg%Med(contamedia)%wire(1)%RextremoK = this%twires%TW(j)%TWC(tama2)%k
         !        orientacionR                          = this%twires%TW(j)%TWC(tama2)%D
         !        !
         !!correct each ending
         !        numminus=0
         !        do i = 2, tama2-1 !bug OLD 12/09/13 Model_unidos.nfde final segments duplicated internally
         !            punto%XI = this%twires%TW(j)%TWC(i)%i
         !            punto%YI = this%twires%TW(j)%TWC(i)%j
         !            punto%ZI = this%twires%TW(j)%TWC(i)%k
         !            orientacion = this%twires%TW(j)%TWC(i)%D
         !            select case (orientacion)
         !            case (iEx)
         !                if (                                      (punto%YI   == sgg%Med(contamedia)%wire(1)%LextremoJ).and.  &
         !                                                          (punto%ZI   == sgg%Med(contamedia)%wire(1)%LextremoK)) then
         !                    if ((orientacion /= orientacionL).and.(punto%XI   == sgg%Med(contamedia)%wire(1)%LextremoI)) numminus=numminus +1 !bug OLD 12/09/13 Model_unidos.nfde final segments duplicated internally
         !                    if                                    (punto%XI+1 == sgg%Med(contamedia)%wire(1)%LextremoI) numminus =numminus  +1
         !                end if
         !            case (iEy)
         !                if (                                      (punto%XI   == sgg%Med(contamedia)%wire(1)%LextremoI).and.  &
         !                                                          (punto%ZI   == sgg%Med(contamedia)%wire(1)%LextremoK)) then
         !                    if ((orientacion /= orientacionL).and.(punto%YI   == sgg%Med(contamedia)%wire(1)%LextremoJ)) numminus=numminus +1
         !                    if                                    (punto%YI+1 == sgg%Med(contamedia)%wire(1)%LextremoJ) numminus =numminus  +1
         !                end if
         !            case (iEz)
         !                if (                                      (punto%YI   == sgg%Med(contamedia)%wire(1)%LextremoJ).and.  &
         !                                                          (punto%XI   == sgg%Med(contamedia)%wire(1)%LextremoI)) then
         !                    if ((orientacion /= orientacionL).and.(punto%ZI   == sgg%Med(contamedia)%wire(1)%LextremoK)) numminus=numminus +1
         !                    if                                    (punto%ZI+1 == sgg%Med(contamedia)%wire(1)%LextremoK) numminus =numminus  +1
         !                end if
         !            end select
         !
         !        end do
         !        if (numminus >= 1) then !bug OLD 12/09/13 Model_unidos.nfde final segments duplicated internally
         !              select case (this%twires%TW(j)%TWC(1)%D)
         !              case (iEx) !if they are equal to 2 it is closed
         !                  sgg%Med(contamedia)%wire(1)%LextremoI = sgg%Med(contamedia)%wire(1)%LextremoI + 1
         !              case (iEy)
         !                  sgg%Med(contamedia)%wire(1)%LextremoJ = sgg%Med(contamedia)%wire(1)%LextremoJ + 1
         !              case (iEz)
         !                  sgg%Med(contamedia)%wire(1)%LextremoK = sgg%Med(contamedia)%wire(1)%LextremoK + 1
         !              end select
         !        end if
         !        !
         !!correct each ending
         !        numminus=0
         !        do i = 2, tama2-1 !bug OLD 12/09/13 Model_unidos.nfde final segments duplicated internally
         !            punto%XI = this%twires%TW(j)%TWC(i)%i
         !            punto%YI = this%twires%TW(j)%TWC(i)%j
         !            punto%ZI = this%twires%TW(j)%TWC(i)%k
         !            orientacion = this%twires%TW(j)%TWC(i)%D
         !            select case (orientacion)
         !            case (iEx)
         !                if (                                      (punto%YI   == sgg%Med(contamedia)%wire(1)%RextremoJ).and.  &
         !                                                          (punto%ZI   == sgg%Med(contamedia)%wire(1)%RextremoK)) then
         !                    if ((orientacion /= orientacionR).and.(punto%XI   == sgg%Med(contamedia)%wire(1)%RextremoI)) numminus=numminus +1
         !                    if                                    (punto%XI+1 == sgg%Med(contamedia)%wire(1)%RextremoI) numminus =numminus  +1
         !                end if
         !            case (iEy)
         !                if (                                      (punto%XI   == sgg%Med(contamedia)%wire(1)%RextremoI).and.  &
         !                                                          (punto%ZI   == sgg%Med(contamedia)%wire(1)%RextremoK)) then
         !                    if ((orientacion /= orientacionR).and.(punto%YI   == sgg%Med(contamedia)%wire(1)%RextremoJ)) numminus=numminus +1
         !                    if                                    (punto%YI+1 == sgg%Med(contamedia)%wire(1)%RextremoJ) numminus =numminus  +1
         !                end if
         !            case (iEz)
         !                if (                                      (punto%YI   == sgg%Med(contamedia)%wire(1)%RextremoJ).and.  &
         !                                                          (punto%XI   == sgg%Med(contamedia)%wire(1)%RextremoI)) then
         !                    if ((orientacion /= orientacionR).and.(punto%ZI   == sgg%Med(contamedia)%wire(1)%RextremoK)) numminus=numminus +1
         !                    if                                    (punto%ZI+1 == sgg%Med(contamedia)%wire(1)%RextremoK) numminus =numminus  +1
         !                end if
         !            end select
         !        end do
         !        if ((numminus >= 1).or.(tama2 == 1)) then  !bug ca295 !bug OLD 12/09/13 Model_unidos.nfde final segments duplicated internally
         !              select case (this%twires%TW(j)%TWC(tama2)%D)
         !              case (iEx)
         !                  sgg%Med(contamedia)%wire(1)%RextremoI = sgg%Med(contamedia)%wire(1)%RextremoI  + 1
         !!if they are equal to 2 it is closed
         !              case (iEy)
         !                  sgg%Med(contamedia)%wire(1)%RextremoJ = sgg%Med(contamedia)%wire(1)%RextremoJ  + 1
         !              case (iEz)
         !                  sgg%Med(contamedia)%wire(1)%RextremoK = sgg%Med(contamedia)%wire(1)%RextremoK  + 1
         !              end select
         !        end if
      end do !of the loop over tama



      !pre-analysis of wires embedded in materials before assigning them
      tama = this%twires%n_tw
      paraerrhilo=.false.
      do j1=1, tama
         tama2 = this%twires%TW(j1)%N_TWC
         do i1 = 1, tama2
            i=this%twires%TW(j1)%TWC(i1)%i
            j=this%twires%TW(j1)%TWC(i1)%j
            k=this%twires%TW(j1)%TWC(i1)%k
            orientationIndex = this%twires%TW(j1)%TWC(i1)%D
            OrigIndex=    this%twires%TW(j1)%TWC(i1)%nd
            if ((i >= BoundingBox%XI) .AND. (i < BoundingBox%XE) .AND. &
            &    (j >= BoundingBox%YI) .AND. (j < BoundingBox%YE) .AND. &
            &    (k >= BoundingBox%ZI) .AND. (k < BoundingBox%ZE)) then
               if (i > BoundingBox%XI) then
                  imenos1=i-1
               else
                  imenos1=i
               end if
               if (j > BoundingBox%YI) then
                  jmenos1=j-1
               else
                  jmenos1=j
               end if
               if (k > BoundingBox%ZI) then
                  kmenos1=k-1
               else
                  kmenos1=k
               end if
               select case (orientationIndex)
                case (IEX)
                  if ((media%sggMiEx(i,j,k) ==0).or.(sgg%med(media%sggMiEx(i,j,k))%is%PEC)) then
                     paraerrhilo=.true.
                     write(buff, '(a,i7,3i5,a)')    'x-WIRE at ',OrigIndex, i, j, k,' embedded within PEC'
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (media%sggMiEx(i,j,k) /= 1) then
                     islossy = (sgg%Med(media%sggMiEx(i,j,k))%Sigma /= 0.0_RKIND)
                     if (islossy) then
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i, j, k, &
                           ' embedded within LOSSY medium ', &
                           media%sggMiEx(i,j,k)
                     else
                        write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i, j, k,' embedded within medium ', &
                           media%sggMiEx(i,j,k)
                     end if
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
                  if ((((media%sggMiEy(i  ,j,k) ==0).or.(sgg%med(media%sggMiEy(i  ,j,k))%is%PEC)).or. &
                     ((media%sggMiEz(i  ,j,k) ==0).or.(sgg%med(media%sggMiEz(i  ,j,k))%is%PEC)).or. &
                     ((media%sggMiEy(i  ,jmenos1,k) ==0).or.(sgg%med(media%sggMiEy(i  ,jmenos1,k))%is%PEC)).or. &
                     ((media%sggMiEz(i  ,j,kmenos1) ==0).or.(sgg%med(media%sggMiEz(i  ,j,kmenos1))%is%PEC))).and. &
                  &     ((media%sggMiEx(i  ,j,k) /=0).and.(.not.(sgg%med(media%sggMiEx(i  ,j,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of x-WIRE at  ',OrigIndex, i, j, k, &
                           ' touching PEC'
                        if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i, j, k,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if ((((media%sggMiEy(i+1,j,k) ==0).or.(sgg%med(media%sggMiEy(i+1,j,k))%is%PEC)).or.&
                     ((media%sggMiEz(i+1,j,k) ==0).or.(sgg%med(media%sggMiEz(i+1,j,k))%is%PEC)).or. &
                     ((media%sggMiEy(i+1,jmenos1,k) ==0).or.(sgg%med(media%sggMiEy(i+1,jmenos1,k))%is%PEC)).or. &
                     ((media%sggMiEz(i+1,j,kmenos1) ==0).or.(sgg%med(media%sggMiEz(i+1,j,kmenos1))%is%PEC))).and. &
                  &         ((media%sggMiEx(i  ,j,k) /=0).and.(.not.(sgg%med(media%sggMiEx(i  ,j,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of x-WIRE at  ',OrigIndex, i+1, j, k, &
                           ' touching PEC'
                        if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i+1, j, k,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if (((media%sggMiEy(i  ,j,k) /= 1)).and. &
                     (media%sggMiEx(i  ,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEy(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEz(i  ,j,k) /= 1)).and. &
                     (media%sggMiEx(i  ,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEz(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEy(i+1,j,k) /= 1)).and. &
                     (media%sggMiEx(i  ,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i+1, j, k,' touching medium ', &
                     &                                  media%sggMiEy(i+1,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEz(i+1,j,k) /= 1)).and. &
                     (media%sggMiEx(i  ,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'x-WIRE at ',OrigIndex, i+1, j, k,' touching medium ', &
                     &                                  media%sggMiEz(i+1,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
                case (IEY)
                  if ((media%sggMiEy(i,j,k) ==0).or.(sgg%med(media%sggMiEy(i,j,k))%is%PEC)) then
                     paraerrhilo=.true.
                     write(buff, '(a,i7,3i5,a)')    'y-WIRE at ',OrigIndex, i, j, k,' embedded within PEC'
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (media%sggMiEy(i,j,k) /= 1) then
                     islossy = (sgg%Med(media%sggMiEy(i,j,k))%Sigma /= 0.0_RKIND)
                     if (islossy) then
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a,i5)') 'Y-WIRE at ',OrigIndex, i, j, k,' embedded within LOSSY medium ', &
                           media%sggMiEY(i,j,k)
                     else
                        write(buff, '(a,i7,3i5,a,i5)') 'y-WIRE at ',OrigIndex, i, j, k,' embedded within medium ', &
                           media%sggMiEy(i,j,k)
                     end if
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
                  if ((((media%sggMiEx(i,j  ,k) ==0).or.(sgg%med(media%sggMiEx(i,j  ,k))%is%PEC)).or. &
                     ((media%sggMiEz(i,j,k) ==0).or.(sgg%med(media%sggMiEz(i,j,k))%is%PEC)).or. &
                     ((media%sggMiEx(imenos1,j  ,k) ==0).or.(sgg%med(media%sggMiEx(imenos1,j  ,k))%is%PEC)).or. &
                     ((media%sggMiEz(i,j,kmenos1) ==0).or.(sgg%med(media%sggMiEz(i,j,kmenos1))%is%PEC))).and. &
                  &     ((media%sggMiEy(i,j  ,k) /=0).and.(.not.(sgg%med(media%sggMiEy(i,j  ,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of y-WIRE at ',OrigIndex, i, j, k, &
                           ' touching PEC'
                        if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i, j, k,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if ((((media%sggMiEx(i,j+1,k) ==0).or.(sgg%med(media%sggMiEx(i,j+1,k))%is%PEC)).or. &
                     ((media%sggMiEz(i,j+1,k) ==0).or.(sgg%med(media%sggMiEz(i,j+1,k))%is%PEC)).or. &
                     ((media%sggMiEx(imenos1,j+1,k) ==0).or.(sgg%med(media%sggMiEx(imenos1,j+1,k))%is%PEC)).or. &
                     ((media%sggMiEz(i,j+1,kmenos1) ==0).or.(sgg%med(media%sggMiEz(i,j+1,kmenos1))%is%PEC))).and. &
                  &         ((media%sggMiEy(i,j  ,k) /=0).and.(.not.(sgg%med(media%sggMiEy(i,j  ,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of y-WIRE at ',OrigIndex, i, j+1, k, &
                           ' touching PEC'
                        if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i, j+1, k,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if (((media%sggMiEx(i,j  ,k) /= 1)).and. &
                  &         (media%sggMiEy(i,j  ,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'y-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEx(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEz(i,j  ,k) /= 1)).and. &
                  &         (media%sggMiEy(i,j  ,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'y-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEz(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEx(i,j+1,k) /= 1)).and. &
                  &         (media%sggMiEy(i,j  ,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'y-WIRE at ',OrigIndex, i, j+1, k,' touching medium ', &
                     &                                  media%sggMiEx(i,j+1,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEz(i,j+1,k) /= 1)).and. &
                  &         (media%sggMiEy(i,j  ,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'y-WIRE at ',OrigIndex, i, j+1, k,' touching medium ', &
                     &                                  media%sggMiEz(i,j+1,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
                case (IEZ)
                  if ((media%sggMiEz(i,j,k) ==0).or.(sgg%med(media%sggMiEz(i,j,k))%is%PEC)) then
                     paraerrhilo=.true.
                     write(buff, '(a,i7,3i5,a)')    'z-WIRE at ',OrigIndex, i, j, k,' embedded within PEC'
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (media%sggMiEz(i,j,k) /= 1) then
                     islossy = (sgg%Med(media%sggMiEz(i,j,k))%Sigma /= 0.0_RKIND)
                     if (islossy) then
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a,i5)') 'Y-WIRE at ',OrigIndex, i, j, k, &
                           ' embedded within LOSSY medium ', &
                           media%sggMiEz(i,j,k)
                     else
                        write(buff, '(a,i7,3i5,a,i5)') 'z-WIRE at ',OrigIndex, i, j, k,' embedded within medium ', &
                           media%sggMiEz(i,j,k)
                     end if
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
                  if ((((media%sggMiEx(i,j,k) ==0).or.(sgg%med(media%sggMiEx(i,j,k))%is%PEC)).or. &
                     ((media%sggMiEy(i,j,k) ==0).or.(sgg%med(media%sggMiEy(i,j,k))%is%PEC)).or. &
                     ((media%sggMiEx(imenos1,j,k) ==0).or.(sgg%med(media%sggMiEx(imenos1,j,k))%is%PEC)).or. &
                     ((media%sggMiEy(i,jmenos1,k) ==0).or.(sgg%med(media%sggMiEy(i,jmenos1,k))%is%PEC))).and. &
                  &     ((media%sggMiEz(i,j,k) /=0).and.(.not.(sgg%med(media%sggMiEz(i,j,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of z-WIRE at ',OrigIndex, i, j, k, &
                           ' touching PEC'
                        if (verbose)  call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i, j, k,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if ((((media%sggMiEx(i,j  ,k+1) ==0).or.(sgg%med(media%sggMiEx(i,j  ,k+1))%is%PEC)).or. &
                     ((media%sggMiEy(i,j  ,k+1) ==0).or.(sgg%med(media%sggMiEy(i,j  ,k+1))%is%PEC)).or.   &
                  &         ((media%sggMiEx(imenos1,j,k+1) ==0).or.(sgg%med(media%sggMiEx(imenos1,j,k+1))%is%PEC)).or. &
                     ((media%sggMiEy(i,jmenos1,k+1) ==0).or.(sgg%med(media%sggMiEy(i,jmenos1,k+1))%is%PEC))).and. &
                  &         (((media%sggMiEz(i,j,k) /=0).and.(.not.(sgg%med(media%sggMiEz(i,j,k))%is%PEC))).or.(.not.(sgg%med(media%sggMiEz(i,j,k))%is%PEC)))) then
                     if ((i1 /= 1) .and. (i1 /= tama2)) then !only LeftEnd and RightEnd may touch
                        paraerrhilo=.true.
                        write(buff, '(a,i7,3i5,a)')    'intermediate node of z-WIRE at ',OrigIndex, i, j, k+1, &
                           ' touching PEC'
                        if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                     else
                        continue
                        !write(buff, '(a,i7,3i5,a)')    'A node of terminal x-WIRE at ',OrigIndex, i, j, k+1,' touching PEC'
                        !if (verbose) call WarnErrReport (buff)
                     end if
                  else if (((media%sggMiEx(i,j,k) /= 1)).and. &
                  &         (media%sggMiEz(i,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'z-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEx(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEy(i,j,k) /= 1)).and. &
                  &         (media%sggMiEz(i,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'z-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEy(i,j,k)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEy(i,j,k+1) /= 1)).and. &
                  &         (media%sggMiEz(i,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'z-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEy(i,j,k+1)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  else if (((media%sggMiEx(i,j,k+1) /= 1)).and. &
                  &         (media%sggMiEz(i,j,k) == 1)) then
                     write(buff, '(a,i7,3i5,a,i5)') 'z-WIRE at ',OrigIndex, i, j, k,' touching medium ', &
                     &                                  media%sggMiEx(i,j,k+1)
                     if (verbose) call log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
               end select
            end if
         end do
      end do
      !I let it continue !later wires will stop
      !if (paraerrhilo.and.(.not.groundwires)) then
      !    buff='Revise WIRE intersections!'
      !    call STOPONERROR(layoutnumber,num_procs,buff)
      !end if
      !end pre-analysis
      !perform the assignments
      bboxwirxi=  2**20
      bboxwirxe=-(2**20)
      bboxwirYi=  2**20
      bboxwirYe=-(2**20)
      bboxwirZi=  2**20
      bboxwirZe=-(2**20)
      contamedia = oldcontamedia
      tama = this%twires%n_tw
      do j = 1, tama
         contamedia = contamedia + 1
         tama2 = this%twires%TW(j)%N_TWC
         TAMA2BIS=0
         do i = 1, tama2
            gridPoint%XI = this%twires%TW(j)%TWC(i)%i
            gridPoint%XE = this%twires%TW(j)%TWC(i)%i
            gridPoint%YI = this%twires%TW(j)%TWC(i)%j
            gridPoint%YE = this%twires%TW(j)%TWC(i)%j
            gridPoint%ZI = this%twires%TW(j)%TWC(i)%k
            gridPoint%ZE = this%twires%TW(j)%TWC(i)%k
            !!!!!!!!!I clip them aggressively if launched with -CLIPREGION so they do not cause problems 06/07/15 (only useful for debugging and with -wiresflavor holland (old))
            if (((gridPoint%XI-2 >  SINPML_fullsize(IHX)%XI).and.(gridPoint%XI+2 < SINPML_fullsize(IHX)%XE).and. &
               (gridPoint%YI-2 >  SINPML_fullsize(IHY)%YI).and.(gridPoint%YI+2 < SINPML_fullsize(IHY)%YE).and. &
               (gridPoint%ZI-2 >  SINPML_fullsize(IHZ)%ZI).and.(gridPoint%zI+2 < SINPML_fullsize(IHZ)%ZE).and. &
               (gridPoint%XE-2 >  SINPML_fullsize(IHX)%XI).and.(gridPoint%Xe+2 < SINPML_fullsize(IHX)%XE).and. &
               (gridPoint%YE-2 >  SINPML_fullsize(IHY)%YI).and.(gridPoint%Ye+2 < SINPML_fullsize(IHY)%YE).and. &
               (gridPoint%ZE-2 >  SINPML_fullsize(IHZ)%ZI).and.(gridPoint%Ze+2 < SINPML_fullsize(IHZ)%ZE)).or.(.not.CLIPREGION)) TAMA2BIS=TAMA2bis+1
         end do
         !
        allocate(sgg%Med(contamedia)%wire(1)%segm(1:TAMA2BIS))
         sgg%Med(contamedia)%wire(1)%numsegmentos = TAMA2BIS
        allocate(sgg%Med(contamedia)%wire(1)%VSource(1:TAMA2BIS))
        allocate(sgg%Med(contamedia)%wire(1)%ISource(1:TAMA2BIS))
         CONTAVOLT=0
         CONTACURR=0

         TAMA2BIS=0
         hilosbarre: do i = 1, tama2
            gridPoint%XI = this%twires%TW(j)%TWC(i)%i
            gridPoint%XE = this%twires%TW(j)%TWC(i)%i
            gridPoint%YI = this%twires%TW(j)%TWC(i)%j
            gridPoint%YE = this%twires%TW(j)%TWC(i)%j
            gridPoint%ZI = this%twires%TW(j)%TWC(i)%k
            gridPoint%ZE = this%twires%TW(j)%TWC(i)%k
!!!sgg250418
!!!bug 2018
!!bug that appears in two-segment wires with both identical. What I do is clip it directly.
            if ((i==2).and.(tama2==2)) then
               if  (((this%twires%TW(j)%TWC(i)%i).eq.(this%twires%TW(j)%TWC(i-1)%i)).and. &
                  ((this%twires%TW(j)%TWC(i)%j).eq.(this%twires%TW(j)%TWC(i-1)%j)).and. &
                  ((this%twires%TW(j)%TWC(i)%k).eq.(this%twires%TW(j)%TWC(i-1)%k)).and. &
                  ((this%twires%TW(j)%TWC(i)%D).eq.(this%twires%TW(j)%TWC(i-1)%D))) then
                  sgg%Med(contamedia)%wire(1)%numsegmentos = 1
                  write(buff, '(a,1i7,a)')    'removing a repeteated segment from a 2-segment wire. Index= ',this%twires%TW(j)%TWC(i)%nd,'. Double check that no wire probes was attached to it'
                  call log_msg(LOG_WARN, 'PREPROCESS', buff)
                  exit hilosbarre
               end if
            end if
!!!end 250418

            !!!!!!!!!I clip them aggressively if launched with -CLIPREGION so they do not cause problems 06/07/15 (only useful for debugging and with -wiresflavor holland (old))
            if (.not. &
               (((gridPoint%XI-2 >  SINPML_fullsize(IHX)%XI).and.(gridPoint%XI+2 < SINPML_fullsize(IHX)%XE).and. &
               (gridPoint%YI-2 >  SINPML_fullsize(IHY)%YI).and.(gridPoint%YI+2 < SINPML_fullsize(IHY)%YE).and. &
               (gridPoint%ZI-2 >  SINPML_fullsize(IHZ)%ZI).and.(gridPoint%zI+2 < SINPML_fullsize(IHZ)%ZE).and. &
               (gridPoint%XE-2 >  SINPML_fullsize(IHX)%XI).and.(gridPoint%Xe+2 < SINPML_fullsize(IHX)%XE).and. &
               (gridPoint%YE-2 >  SINPML_fullsize(IHY)%YI).and.(gridPoint%Ye+2 < SINPML_fullsize(IHY)%YE).and. &
               (gridPoint%ZE-2 >  SINPML_fullsize(IHZ)%ZI).and.(gridPoint%Ze+2 < SINPML_fullsize(IHZ)%ZE)).or.(.not.CLIPREGION)) ) cycle hilosbarre

            TAMA2BIS=TAMA2BIS+1
            orientationIndex = this%twires%TW(j)%TWC(i)%D
            origindex=    this%twires%TW(j)%TWC(i)%nd
            !
            !
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%i = gridPoint%XI
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%j = gridPoint%YI
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%k = gridPoint%ZI

            !!!2014 for wire bbox information
            if (gridPoint%XI < bboxwirxi) bboxwirXI=gridPoint%XI
            if (gridPoint%XE > bboxwirxE) bboxwirXE=gridPoint%XE
            if (gridPoint%YI < bboxwirYi) bboxwirYI=gridPoint%YI
            if (gridPoint%YE > bboxwirYE) bboxwirYE=gridPoint%YE
            if (gridPoint%ZI < bboxwirZi) bboxwirZI=gridPoint%ZI
            if (gridPoint%ZE > bboxwirZE) bboxwirZE=gridPoint%ZE
            !!!!!!

            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%ori = orientationIndex
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%origindex = origindex
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%Is_LeftEnd = .false.
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%Is_RightEnd = .false.
            sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%repetido = .false. !later the wires preprocessor changes this
            if (i==1) sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%Is_LeftEnd = .true.
            if (i==tama2) sgg%Med(contamedia)%wire(1)%SEGM(TAMA2BIS)%Is_RightEnd = .true.
            !
            isathinwire = .TRUE.
            numertag = searchtag(tagtype,this%twires%TW(j)%TWC(i)%tag)
            call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
            & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
            & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
            & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
            & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
            & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
            & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
            & contamedia, isathinwire,verbose,numberOfAssignments)
            if ((trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE))   == F_SOURCE_VOLTAGE) .OR.   &
            &     (trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE)) == F_SOURCE_CURRENT)) then
               !!!!!!!!!!!!!
               if (trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE)) == F_SOURCE_VOLTAGE) then
                  CONTAVOLT=CONTAVOLT+1
                  sgg%Med(contamedia)%wire(1)%VsourceExists = .TRUE.
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%Multiplier = this%twires%TW(j)%TWC(i)%m
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%Resistance = 0.0_RKIND
                  !not provided by .nfde but supported by the simulation though untested
                  !
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%sourceFile%name = trim (adjustl(this%twires%TW(j)%TWC(i)%SRCFILE))
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%i = this%twires%TW(j)%TWC(i)%i
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%j = this%twires%TW(j)%TWC(i)%j
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%k = this%twires%TW(j)%TWC(i)%k
               else if ((trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE)) == F_SOURCE_CURRENT)) then
                  CONTAVOLT=CONTAVOLT+1
                  sgg%Med(contamedia)%wire(1)%VsourceExists = .TRUE.
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%Multiplier = 1.0e22_RKIND
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%Resistance = 1.0e22_RKIND
                  !not provided by .nfde but supported by the simulation though untested
                  !
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%sourceFile%name = trim (adjustl(this%twires%TW(j)%TWC(i)%SRCFILE))
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%i = this%twires%TW(j)%TWC(i)%i
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%j = this%twires%TW(j)%TWC(i)%j
                  sgg%Med(contamedia)%wire(1)%VSource(CONTAVOLT)%k = this%twires%TW(j)%TWC(i)%k
               end if
            else if (trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE)) /= 'None') then
               write(buff,*) 'WRONG type of wire source '//trim(adjustl(this%twires%TW(j)%TWC(i)%SRCTYPE))
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
         end do hilosbarre
         sgg%Med(contamedia)%wire(1)%NUMVOLTAGESOURCES=CONTAVOLT
         sgg%Med(contamedia)%wire(1)%NUMCURRENTSOURCES=CONTACURR
         !wires
      end do

!!!now slanted

      if (this%swires%n_sw /=0) then
         hay_slanted_wires=.true.
      else
         hay_slanted_wires=.false.
      end if

      !SLANTED WIRES
      do j = 1,this%swires%n_sw
         contamedia = contamedia + 1
        allocate(sgg%Med(contamedia)%SlantedWire(1))

         sgg%Med(contamedia)%Epr    = sgg%Med(1)%Epr
         sgg%Med(contamedia)%Sigma  = sgg%Med(1)%Sigma
         sgg%Med(contamedia)%Mur    = sgg%Med(1)%Mur
         sgg%Med(contamedia)%SigmaM = sgg%Med(1)%SigmaM
         sgg%Med(contamedia)%Is%SlantedWire = .TRUE.
         sgg%Med(contamedia)%Is%DIELECTRIC  = .FALSE.
         sgg%Med(contamedia)%SlantedWire(1)%radius = this%swires%SW(j)%RAD
         if (boundwireradius) then
            if (sgg%Med(contamedia)%SlantedWire(1)%radius > maxwireradius) sgg%Med(contamedia)%SlantedWire(1)%radius=maxwireradius
         end if
         sgg%Med(contamedia)%SlantedWire(1)%R = this%swires%SW(j)%res
         sgg%Med(contamedia)%SlantedWire(1)%L = this%swires%SW(j)%ind
         sgg%Med(contamedia)%SlantedWire(1)%C = this%swires%SW(j)%cap
         sgg%Med(contamedia)%SlantedWire(1)%P_R = this%swires%SW(j)%P_res
         sgg%Med(contamedia)%SlantedWire(1)%P_L = this%swires%SW(j)%P_ind
         sgg%Med(contamedia)%SlantedWire(1)%P_C = this%swires%SW(j)%P_cap

         if (this%swires%SW(j)%disp) then
            allocate (sgg%Med(contamedia)%SlantedWire(1)%disp(1))
            call asignawiredisper(sgg%Med(contamedia)%SlantedWire(1)%disp(1), &
               this%swires%SW(j)%dispfile)
         end if

         sgg%Med(contamedia)%SlantedWire(1)%LeftEnd = this%swires%SW(j)%LeftEnd
         sgg%Med(contamedia)%SlantedWire(1)%RightEnd = this%swires%SW(j)%RightEnd

         sgg%Med(contamedia)%SlantedWire(1)%HasParallel_LeftEnd = .FALSE.
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_R_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_L_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_C_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%HasParallel_RightEnd = .FALSE.
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_R_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_L_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Parallel_C_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%HasSeries_LeftEnd = .FALSE.
         sgg%Med(contamedia)%SlantedWire(1)%Series_R_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Series_L_LeftEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Series_C_LeftEnd = 2.0e7_RKIND !shorted 14/2/14
         sgg%Med(contamedia)%SlantedWire(1)%HasSeries_RightEnd = .FALSE.
         sgg%Med(contamedia)%SlantedWire(1)%Series_R_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Series_L_RightEnd = 0.0_RKIND
         sgg%Med(contamedia)%SlantedWire(1)%Series_C_RightEnd = 2.0e7_RKIND !shorted 14/2/14

         if (this%swires%sw(j)%TL == PARALLEL_CONS) then
            sgg%Med(contamedia)%SlantedWire(1)%HasParallel_LeftEnd = .TRUE.
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_R_LeftEnd = this%swires%sw(j)%R_LeftEnd
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_L_LeftEnd = this%swires%sw(j)%L_LeftEnd
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_C_LeftEnd = this%swires%sw(j)%C_LeftEnd
         else if (this%swires%sw(j)%TL == SERIES_CONS) then
            sgg%Med(contamedia)%SlantedWire(1)%HasSeries_LeftEnd = .TRUE.
            sgg%Med(contamedia)%SlantedWire(1)%Series_R_LeftEnd = this%swires%sw(j)%R_LeftEnd
            sgg%Med(contamedia)%SlantedWire(1)%Series_L_LeftEnd = this%swires%sw(j)%L_LeftEnd
            sgg%Med(contamedia)%SlantedWire(1)%Series_C_LeftEnd = this%swires%sw(j)%C_LeftEnd
         else if (this%swires%SW(j)%TL == DISPERSIVE_CONS) then
            allocate (sgg%Med(contamedia)%SlantedWire(1)%disp_LeftEnd(1))
            call asignawiredisper(sgg%Med(contamedia)%SlantedWire(1)%disp_LeftEnd(1), &
               this%swires%SW(j)%dispfile_LeftEnd)
         end if
         if (this%swires%sw(j)%TR == PARALLEL_CONS) then
            sgg%Med(contamedia)%SlantedWire(1)%HasParallel_RightEnd = .TRUE.
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_R_RightEnd = this%swires%sw(j)%R_RightEnd
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_L_RightEnd = this%swires%sw(j)%L_RightEnd
            sgg%Med(contamedia)%SlantedWire(1)%Parallel_C_RightEnd = this%swires%sw(j)%C_RightEnd
         else if (this%swires%sw(j)%TR == SERIES_CONS) then
            sgg%Med(contamedia)%SlantedWire(1)%HasSeries_RightEnd = .TRUE.
            sgg%Med(contamedia)%SlantedWire(1)%Series_R_RightEnd = this%swires%sw(j)%R_RightEnd
            sgg%Med(contamedia)%SlantedWire(1)%Series_L_RightEnd = this%swires%sw(j)%L_RightEnd
            sgg%Med(contamedia)%SlantedWire(1)%Series_C_RightEnd = this%swires%sw(j)%C_RightEnd
         else if (this%swires%SW(j)%TR == DISPERSIVE_CONS) then
            allocate (sgg%Med(contamedia)%SlantedWire(1)%disp_RightEnd(1))
            call asignawiredisper(sgg%Med(contamedia)%SlantedWire(1)%disp_RightEnd(1), &
               this%swires%SW(j)%dispfile_RightEnd)
         end if

         sgg%Med(contamedia)%SlantedWire(1)%numNodes = this%swires%SW(j)%n_swc
         allocate(sgg%Med(contamedia)%SlantedWire(1)%nodes(1:this%swires%SW(j)%n_swc))
         do i = 1,this%swires%SW(j)%n_swc
            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VsourceExists = .FALSE.
            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%IsourceExists = .FALSE.
            nullify(sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Vsource, &
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource)


            !!!2019 clip 2 cells earlier
            if (CLIPREGION) then
               if ((this%swires%SW(j)%swc(i)%x >= SINPML_Fullsize(IHX)%XE-2)) this%swires%SW(j)%swc(i)%x=SINPML_Fullsize(IHX)%XE-2
               if ((this%swires%SW(j)%swc(i)%x <= SINPML_Fullsize(IHX)%XI+2)) this%swires%SW(j)%swc(i)%x=SINPML_Fullsize(IHX)%XI+2
               if ((this%swires%SW(j)%swc(i)%y >= SINPML_Fullsize(IHY)%YE-2)) this%swires%SW(j)%swc(i)%y=SINPML_Fullsize(IHY)%YE-2
               if ((this%swires%SW(j)%swc(i)%y <= SINPML_Fullsize(IHY)%YI+2)) this%swires%SW(j)%swc(i)%y=SINPML_Fullsize(IHY)%YI+2
               if ((this%swires%SW(j)%swc(i)%z >= SINPML_Fullsize(IHZ)%ZE-2)) this%swires%SW(j)%swc(i)%z=SINPML_Fullsize(IHZ)%ZE-2
               if ((this%swires%SW(j)%swc(i)%z <= SINPML_Fullsize(IHZ)%ZI+2)) this%swires%SW(j)%swc(i)%z=SINPML_Fullsize(IHZ)%ZI+2
            end if

            !end clipping


            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%elementIndex = this%swires%SW(j)%swc(i)%nd
            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%x     = this%swires%SW(j)%swc(i)%x
            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%y     = this%swires%SW(j)%swc(i)%y
            sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%z     = this%swires%SW(j)%swc(i)%z
            numertag = searchtag(tagtype,this%swires%SW(j)%swc(i)%tag)


            !!!2019 for wire bbox information
            !!!!!!2020 adjusted
            if (int(this%swires%SW(j)%swc(i)%x)    < bboxwirxi) bboxwirXI=int(this%swires%SW(j)%swc(i)%x)
            if (int(this%swires%SW(j)%swc(i)%x)+1  > bboxwirxE) bboxwirXE=int(this%swires%SW(j)%swc(i)%x)+1
            if (int(this%swires%SW(j)%swc(i)%y)    < bboxwirYi) bboxwirYI=int(this%swires%SW(j)%swc(i)%y)
            if (int(this%swires%SW(j)%swc(i)%y)+1  > bboxwirYE) bboxwirYE=int(this%swires%SW(j)%swc(i)%y)+1
            if (int(this%swires%SW(j)%swc(i)%z)    < bboxwirZi) bboxwirZI=int(this%swires%SW(j)%swc(i)%z)
            if (int(this%swires%SW(j)%swc(i)%z)+1  > bboxwirZE) bboxwirZE=int(this%swires%SW(j)%swc(i)%z)+1
            !!!!!!


            if (trim(adjustl(this%swires%SW(j)%swc(i)%SRCTYPE)) == F_SOURCE_VOLTAGE) then
               allocate (sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Vsource)
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VsourceExists = .TRUE.
               ! sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VSource%SOFT=.TRUE.  !hard sources sgg 230323. default soft
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VSource%Multiplier = this%swires%SW(j)%swc(i)%m
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VSource%Resistance = 0.0_RKIND
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%VSource%sourceFile%name = trim (adjustl(this%swires%SW(j)%swc(i)%SRCFILE))
            else if (trim(adjustl(this%swires%SW(j)%swc(i)%SRCTYPE)) == F_SOURCE_CURRENT) then
               allocate (sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource)
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%IsourceExists = .TRUE.
               ! sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource%SOFT=.TRUE.
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource%Multiplier = this%swires%SW(j)%swc(i)%m
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource%Resistance = 0.0_RKIND
               sgg%Med(contamedia)%SlantedWire(1)%nodes(i)%Isource%sourceFile%name = trim (adjustl(this%swires%SW(j)%swc(i)%SRCFILE))
            else if (trim(adjustl(this%swires%SW(j)%swc(i)%SRCTYPE)) /= 'None') then
               write(buff,*) 'WRONG type of wire source '//trim(adjustl(this%swires%SW(j)%swc(i)%SRCTYPE))
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
         end do
      end do
      !END SLANTED WIRES

      do j = 1, ubound(conformal_volumes,1)
         call processConformalVolume(conformal_volumes(j), volume_side_maps(j))
      end do

      if (ubound(conformal_volumes, 1) > 0) then
         contamedia = contamedia + ubound(edge_ratios,1) + ubound(face_ratios,1)
         if (findloc(edge_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
         if (findloc(face_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
      end if

      do j = 1, ubound(conformal_surfaces,1)
         call addConformalMedia(sgg, media, conformal_surfaces(j), edge_ratios, face_ratios, contamedia, surface_side_maps(j), isSurface)
      end do

      if (ubound(conformal_surfaces, 1) > 0) then
         contamedia = contamedia + ubound(edge_ratios,1) + ubound(face_ratios,1)
         if (findloc(edge_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
         if (findloc(face_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
      end if

      if (ubound(conformal_sgbc_surfaces, 1) > 0) then
         allocate(sgg%ConformalSGBCProfiles(size(conformal_sgbc_surfaces)))
         do j = 1, size(conformal_sgbc_surfaces)
            sgg%ConformalSGBCProfiles(j) = conformal_sgbc_surfaces(j)%sgbc_profile
            call addConformalMedia(sgg, media, conformal_sgbc_surfaces(j), sgbc_edge_ratios, &
               sgbc_face_ratios, contamedia, sgbc_side_maps(j), isSurface, .true., j, sgbc_new_media)
         end do
         contamedia = contamedia + ubound(sgbc_edge_ratios,1) + ubound(sgbc_face_ratios,1)
         if (findloc(sgbc_edge_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
         contamedia = contamedia + size(sgbc_new_media)
         if (findloc(sgbc_face_ratios, 0.0,1 ) /= 0) contamedia = contamedia - 1
      else
         allocate(sgg%ConformalSGBCProfiles(0))
      end if

#ifdef CompileWithMTLN
      block
         class(cable_t), pointer :: ptr
         do j = 1, this%mtln%n_sh + this%mtln%n_unsh
            ptr => this%mtln%cables(j)%ptr
            select type(ptr)
            type is(unshielded_multiwire_t)
               contamedia = contamedia + 1
              allocate(sgg%Med(contamedia)%multiwire(1))
               sgg%Med(contamedia)%Priority = prior_TW

               sgg%Med(contamedia)%Epr = sgg%Med(1)%Epr
               sgg%Med(contamedia)%Sigma = sgg%Med(1)%Sigma
               sgg%Med(contamedia)%Mur = sgg%Med(1)%Mur
               sgg%Med(contamedia)%SigmaM = sgg%Med(1)%SigmaM
               sgg%Med(contamedia)%Is%Multiwire = .TRUE.

               isathinwire = .FALSE.
               numertag = searchtag(tagtype,this%mtln%cables(j)%ptr%tag)
               do k = 1, ptr%n_segments
                  gridPoint%xi = ptr%segments(k)%x
                  gridPoint%xe = ptr%segments(k)%x
                  gridPoint%yi = ptr%segments(k)%y
                  gridPoint%ye = ptr%segments(k)%y
                  gridPoint%zi = ptr%segments(k)%z
                  gridPoint%ze = ptr%segments(k)%z
                  orientationIndex = ptr%segments(k)%orientation
                  call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
                  & media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
                  & Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
                  & Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
                  & Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
                  & Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
                  & Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
                  & contamedia, isathinwire,verbose,numberOfAssignments)
               end do
            end select
         end do
      end block
#endif
      !reports the bounding box

#ifdef CompileWithMPI
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      call MPI_AllReduce(bboxwirXI, dummy_bboxwirXI, 1_4, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
      call MPI_AllReduce(bboxwirYI, dummy_bboxwirYI, 1_4, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
      call MPI_AllReduce(bboxwirZI, dummy_bboxwirzI, 1_4, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
      call MPI_AllReduce(bboxwirXE, dummy_bboxwirXE, 1_4, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
      call MPI_AllReduce(bboxwirYE, dummy_bboxwirYE, 1_4, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
      call MPI_AllReduce(bboxwirZE, dummy_bboxwirZE, 1_4, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      bboxwirXI=dummy_bboxwirXI
      bboxwirYI=dummy_bboxwirYI
      bboxwirzI=dummy_bboxwirzI
      bboxwirXE=dummy_bboxwirXE
      bboxwirYE=dummy_bboxwirYE
      bboxwirZE=dummy_bboxwirZE
#endif
      write(buff, '(a, 6I12)')    'Bounding Box for WIREs min_x,min_y,min_z, MAX_x,MAX_y,MAX_z',bboxwirXI,bboxwirYI,bboxwirZI,bboxwirXE,bboxwirYE,bboxwirZE
      if (((bboxwirXI<2**20).or.(bboxwirYI<2**20).or.(bboxwirZI<2**20).or.(bboxwirXE>-(2**20)).or.(bboxwirYE>-(2**20)).or.(bboxwirZE>-(2**20))).or.(VERBOSE)) then
         call log_msg(LOG_INFO, 'PREPROCESS', buff)
      end if
      !END WIRES

      ! Information derived during preprocessing for each thin-slot component
      ! (the PEC plane normal). Initialised to an invalid value; only the
      ! components processed below, within the PEC bounding box, get a normal.
      allocate (thinSlotData(this%tSlots%n_tg))
      do j = 1, this%tSlots%n_tg
         allocate (thinSlotData(j)%normal(this%tSlots%Tg(j)%N_tgc))
         thinSlotData(j)%normal = -1
      end do

      if (run_with_dmma) then
         !always at the end since the orientation is found from the PEC one
         !thin Slots
         !the embedding material properties are also if also needed
         tama = this%tSlots%n_tg
         !
         do j = 1, tama
            !
            !
            tama2 = this%tSlots%Tg(j)%N_tgc
            do i = 1, tama2
               !of the Slot
               direccion = this%tSlots%Tg(j)%TgC(i)%dir
               i1 = this%tSlots%Tg(j)%TgC(i)%i
               j1 = this%tSlots%Tg(j)%TgC(i)%j
               k1 = this%tSlots%Tg(j)%TgC(i)%k
               ORIX=.FALSE. ; ORIY=.FALSE. ; ORIZ=.FALSE. ;
               ORIX2=.FALSE. ; ORIY2=.FALSE. ; ORIZ2=.FALSE. ;
               ORIX3=.FALSE. ; ORIY3=.FALSE. ; ORIZ3=.FALSE. ;
               ORIX4=.FALSE. ; ORIY4=.FALSE. ; ORIZ4=.FALSE. ;
               !
               if ((i1 >= BoundingBox%XI) .AND. (i1 < BoundingBox%XE) .AND. &
               &    (j1 >= BoundingBox%YI) .AND. (j1 < BoundingBox%YE) .AND. &
               &    (k1 >= BoundingBox%ZI) .AND. (k1 < BoundingBox%ZE)) then
                  if (isSurfaceThinSlot(this%tSlots%Tg(j)%TgC(i))) then
                     ! The surface expansion validates the normal sign;
                     ! preprocessing only needs the unsigned plane axis.
                     orientationIndex = abs(this%tSlots%Tg(j)%TgC(i)%Or)
                  else
                  !find the orientation of the conductive plane containing the Slot
                  oriX = (direccion == IEY) .AND. isThinSlotHostMedium(media%sggMiHx(i1, j1, k1))
                  oriX4 = (direccion == IEZ) .AND. isThinSlotHostMedium(media%sggMiHx(i1, j1, k1))
                  oriY = (direccion == IEX) .AND. isThinSlotHostMedium(media%sggMiHy(i1, j1, k1))
                  oriY4 = (direccion == IEZ) .AND. isThinSlotHostMedium(media%sggMiHy(i1, j1, k1))
                  oriZ = (direccion == IEX) .AND. isThinSlotHostMedium(media%sggMiHz(i1, j1, k1))
                  oriZ4 = (direccion == IEY) .AND. isThinSlotHostMedium(media%sggMiHz(i1, j1, k1))

                  !find the orientation of the conductive plane containing the Slot (it considers the neighbors)
                  !bounds must be checked with nested if/else: Fortran .AND. does not short-circuit,
                  !so k1-1/j1-1/i1-1 could still be evaluated out-of-bounds otherwise (bug fix 2026)
                  if (k1 > BoundingBox%ZI) then
                     oriX2 = (direccion == IEY) .AND. isThinSlotHostMedium(media%sggMiHx(i1, j1, k1-1))
                     oriY2 = (direccion == IEX) .AND. isThinSlotHostMedium(media%sggMiHy(i1, j1, k1-1))
                  else
                     oriX2 = .FALSE.
                     oriY2 = .FALSE.
                  end if

                  if (j1 > BoundingBox%YI) then
                     oriX3 = (direccion == IEZ) .AND. isThinSlotHostMedium(media%sggMiHx(i1, j1-1, k1))
                     oriZ2 = (direccion == IEX) .AND. isThinSlotHostMedium(media%sggMiHz(i1, j1-1, k1))
                  else
                     oriX3 = .FALSE.
                     oriZ2 = .FALSE.
                  end if

                  if (i1 > BoundingBox%XI) then
                     oriY3 = (direccion == IEZ) .AND. isThinSlotHostMedium(media%sggMiHy(i1-1, j1, k1))
                     oriZ3 = (direccion == IEY) .AND. isThinSlotHostMedium(media%sggMiHz(i1-1, j1, k1))
                  else
                     oriY3 = .FALSE.
                     oriZ3 = .FALSE.
                  end if

                  if (oriX.or.oriX4) then
                     orientationIndex = IEX
                  else if (oriY.or.oriY4) then
                     orientationIndex = IEY
                  else if (oriZ.or.oriZ4) then
                     orientationIndex = IEZ
                     !neighbors
                  else if (oriX2) then
                     orientationIndex = IEX
                     k1 = k1-1
                  else if (oriY2) then
                     orientationIndex = IEY
                     k1 = k1-1
                  else if (oriZ2) then
                     orientationIndex = IEZ
                     j1 = j1-1
                     !neighbors
                  else if (oriX3) then
                     orientationIndex = IEX
                     j1 = j1-1
                  else if (oriY3) then
                     orientationIndex = IEY
                     i1 = i1-1
                  else if (oriZ3) then
                     orientationIndex = IEZ
                     i1 = i1-1
                  else
                     write(buff,*) 'Thin Slot must be defined over a conductive or surface-impedance material',i1, j1, k1, direccion
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     !careful, with nfde you cannot make staircase Slots because the orientation of the planes cannot be determined
                     !in the common sections. Therefore I could not test the anisotropic electric shared ones, only the magnetic ones
                  end if
                  end if

                  thinSlotData(j)%normal(i) = orientationIndex
                  if (isSurfaceThinSlot(this%tSlots%Tg(j)%TgC(i))) then
                     select case (Abs(orientationIndex))
                      case (IEX)
                        medium1 = media%sggMiHx(i1,j1,k1)
                      case (IEY)
                        medium1 = media%sggMiHy(i1,j1,k1)
                      case (IEZ)
                        medium1 = media%sggMiHz(i1,j1,k1)
                     end select
                     medium2 = medium1
                  else
                  medium2=-1
                  medium1=-1
                  select case (Abs(orientationIndex))
                   case (IEX)
                     medium1 = media%sggMiHx(i1,j1,k1) 
                     if (i1 > BoundingBox%XI) then
                        medium2 = media%sggMiHx(i1-1,j1,k1)
                     else
                        medium2=medium1
                     end if
                   case (IEY)
                     medium1 = media%sggMiHy(i1,j1,k1) 
                     if (j1 > BoundingBox%YI) then
                        medium2 = media%sggMiHy(i1,j1-1,k1)
                     else
                        medium2=medium1
                     end if
                   case (IEZ)
                     medium1 = media%sggMiHz(i1,j1,k1) !!!sggmcen (i1, j1, k1) !tinkered 03/07/15 to remove the media matrix stuff
                     if (k1 > BoundingBox%ZI) then
                        medium2 = media%sggMiHz(i1,j1,k1-1) !!! sggmcen (i1, j1, k1-1) !tinkered 03/07/15 to remove the media matrix stuff
                     else
                        medium2=medium1
                     end if
                  end select
                  end if

                  if ( (isThinSlotHostMedium(medium1).or.(sgg%Med(medium1)%Is%DIELECTRIC).or.(medium1 ==1 )).and. &
                     (isThinSlotHostMedium(medium2).or.(sgg%Med(medium2)%Is%DIELECTRIC).or.(medium2 ==1 )) ) then
                     !average adjacent media
                     !
                     epr1 = 0.5_RKIND  * (sgg%Med(medium1)%Epr+sgg%Med(medium2)%Epr)
                     mur1 = 0.5_RKIND  * (sgg%Med(medium1)%Mur+sgg%Med(medium2)%Mur)
                  else
                     write(buff,*) 'Media around the Slot are not plain media: ', medium1, medium2
                     call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                  end if
                  width = this%tSlots%Tg(j)%width
                  if (sgg%NumPlaneWaves == 1) then
                     !careful, I do not like it because it is not general
                     !assume the incident plane wave if there are planewaves
                     !
                     dir (1) = px
                     dir (2) = py
                     dir (3) = pz
                  else
                     !assume normal incidence
                     !
                     select case (Abs(orientationIndex))
                      case (IEX)
                        dir (1) = 1.0_RKIND
                        dir (2) = 0.0_RKIND
                        dir (3) = 0.0_RKIND
                      case (IEY)
                        dir (1) = 0.0_RKIND
                        dir (2) = 1.0_RKIND
                        dir (3) = 0.0_RKIND
                      case (IEZ)
                        dir (1) = 0.0_RKIND
                        dir (2) = 0.0_RKIND
                        dir (3) = 1.0_RKIND
                     end select
                  end if
                  call dmma_thin_Slot (sgg%dx(i1), sgg%dy(j1), sgg%dz(k1), dir,   &
                  &        orientationIndex, direccion, width, epr1, mur1, EprSlot, MurSlot,eps0,mu0)
                  ! and touch the precounting if so
                  !check that they are distinct to increment contamedia
                  !
                  mediumIndex = contamedia + 1
                  buscaiguales: do ii = 1, contamedia
                     if (sgg%Med(ii)%Is%ThinSlot) then
                        isEqual = .TRUE.
                        do j11 = 1, 3
                           do i11 = 1, 3
                              isEqual = isEqual .AND. (sgg%Med(ii)%Anisotropic(1)%Epr(i11, j11) == EprSlot(i11, j11)) .AND. &
                              & (sgg%Med(ii)%Anisotropic(1)%Mur(i11, j11) == MurSlot(i11, j11))
                           end do
                        end do
                        if (isEqual) then
                           mediumIndex = ii
                           exit buscaiguales
                        end if
                     end if
                  end do buscaiguales
                  if (mediumIndex == contamedia+1) then
                     contamedia = mediumIndex
                    allocate(sgg%Med(contamedia)%Anisotropic(1))
                     sgg%Med(contamedia)%Anisotropic(1)%Epr = EprSlot
                     sgg%Med(contamedia)%Anisotropic(1)%Mur = MurSlot
                     !lossless
                     sgg%Med(contamedia)%Anisotropic(1)%Sigma = 0.0_RKIND
                     sgg%Med(contamedia)%Anisotropic(1)%SigmaM = 0.0_RKIND
                     !
                     sgg%Med(contamedia)%Epr = epr1
                     sgg%Med(contamedia)%Mur = mur1
                     sgg%Med(contamedia)%Sigma = 0.0_RKIND
                     sgg%Med(contamedia)%SigmaM = 0.0_RKIND
                     sgg%Med(contamedia)%Is%Anisotropic = .TRUE.
                     !just for signaling
                     sgg%Med(contamedia)%Is%ThinSlot = .TRUE.
                     sgg%Med(contamedia)%Priority = prior_TG
                  end if
                  !
                  !
                  !record coordinates
                  !
                  gridPoint%XI = i1
                  gridPoint%XE = i1
                  gridPoint%YI = j1
                  gridPoint%YE = j1
                  gridPoint%ZI = k1
                  gridPoint%ZE = k1
                  numertag = searchtag(tagtype,this%tSlots%Tg(j)%TgC(i)%tag)
                  call CreateSurfaceSlotMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz,&
                     media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI,&
                     Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, &
                     Alloc_iEy_YI,&
                     Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, &
                     Alloc_iEz_ZI,&
                     Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, &
                     Alloc_iHy_XI,&
                     Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, &
                     Alloc_iHz_YI,&
                     Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, sgg%HShared, BoundingBox, &
                     gridPoint, orientationIndex, direccion, mediumIndex)
                  !of the if it is inside the bounding box
               end if
            end do
            !thin Slots
         end do
         call completeThinSlotTopology()
         !
      end if !of run_with_dmma

      !must go at the end to respect the medium type present IF IT WERE TREATED AS A MEDIUM
      !nodalsource
      !precounting
      tama = this%nodsrc%n_nodSrc
      !at most
     allocate(pointCount(tama*(this%nodsrc%n_C2p_max+this%nodsrc%n_C1p_max)))
      pointCount = 0
      conta1 = 0
      do i = 1, tama
         conta2 = 0
         tama2 = this%nodsrc%NodalSource(i)%n_c1P
         tama3 = this%nodsrc%NodalSource(i)%n_c2P
         do ii = 1, tama2
            pointArray%or = this%nodsrc%NodalSource(i)%c1P(ii)%or
            pointArray%XI = this%nodsrc%NodalSource(i)%c1P(ii)%XI
            pointArray%XE = this%nodsrc%NodalSource(i)%c1P(ii)%XE
            pointArray%YI = this%nodsrc%NodalSource(i)%c1P(ii)%YI
            pointArray%YE = this%nodsrc%NodalSource(i)%c1P(ii)%YE
            pointArray%ZI = this%nodsrc%NodalSource(i)%c1P(ii)%ZI
            pointArray%ZE = this%nodsrc%NodalSource(i)%c1P(ii)%ZE
            if ((pointArray%XI <= pointArray%XE) .AND. (pointArray%YI <= pointArray%YE) .AND. (pointArray%ZI <= pointArray%ZE)) then
               conta2 = conta2 + 1
            end if
         end do
         !
         !
         do ii = 1, tama3
            pointArray%or = this%nodsrc%NodalSource(i)%c2P(ii)%or
            pointArray%XI = this%nodsrc%NodalSource(i)%c2P(ii)%XI
            pointArray%XE = this%nodsrc%NodalSource(i)%c2P(ii)%XE
            pointArray%YI = this%nodsrc%NodalSource(i)%c2P(ii)%YI
            pointArray%YE = this%nodsrc%NodalSource(i)%c2P(ii)%YE
            pointArray%ZI = this%nodsrc%NodalSource(i)%c2P(ii)%ZI
            pointArray%ZE = this%nodsrc%NodalSource(i)%c2P(ii)%ZE
            if ((pointArray%XI <= pointArray%XE) .AND. (pointArray%YI <= pointArray%YE) .AND. (pointArray%ZI <= pointArray%ZE)) then
               conta2 = conta2 + 1
            end if
         end do
         if (conta2 /= 0) then
            conta1 = conta1 + 1
            pointCount (conta1) = conta2
         end if
      end do
      sgg%NumNodalSources = conta1
     allocate(sgg%NodalSource(conta1))
      if (sgg%NumNodalSources /=0) contamedia =contamedia+1
      !
      conta1 = 0
      do i = 1, tama
         if (pointCount(i) /= 0) then
            conta1 = conta1 + 1
            sgg%NodalSource(conta1)%numPoints = pointCount (conta1)
           allocate(sgg%NodalSource(conta1)%gridPoint(pointCount(conta1)))
            !initialization
            do ii=1,pointCount(conta1)
               sgg%NodalSource(conta1)%gridPoint(ii)%or = 0
               sgg%NodalSource(conta1)%gridPoint(ii)%xc = 0.0_RKIND
               sgg%NodalSource(conta1)%gridPoint(ii)%yc = 0.0_RKIND
               sgg%NodalSource(conta1)%gridPoint(ii)%zc = 0.0_RKIND
               sgg%NodalSource(conta1)%gridPoint(ii)%XI = -1
               sgg%NodalSource(conta1)%gridPoint(ii)%XE = -1
               sgg%NodalSource(conta1)%gridPoint(ii)%YI = -1
               sgg%NodalSource(conta1)%gridPoint(ii)%YE = -1
               sgg%NodalSource(conta1)%gridPoint(ii)%ZI = -1
               sgg%NodalSource(conta1)%gridPoint(ii)%ZE = -1
            end do
         end if
      end do
      !assignment
      conta1 = 0
      do i = 1, tama
         conta2 = 0
         if (pointCount(i) /= 0) then
            conta1 = conta1 + 1
            !
            sgg%NodalSource(conta1)%sourceFile%name = trim (adjustl(this%nodsrc%NodalSource(i)%nombre))
            sgg%NodalSource(conta1)%isElec = this%nodsrc%NodalSource(i)%isElec
            sgg%NodalSource(conta1)%IsHard = this%nodsrc%NodalSource(i)%isHard
            sgg%NodalSource(conta1)%IsInitialValue = this%nodsrc%NodalSource(i)%IsInitialValue
         end if
         !
         tama2 = this%nodsrc%NodalSource(i)%n_c1P
         tama3 = this%nodsrc%NodalSource(i)%n_c2P
         do ii = 1, tama2
            !!correct bounding box
            pointArray%or = this%nodsrc%NodalSource(i)%c1P(ii)%or
            pointArray%xc = this%nodsrc%NodalSource(i)%c1P(ii)%xc
            pointArray%yc = this%nodsrc%NodalSource(i)%c1P(ii)%yc
            pointArray%zc = this%nodsrc%NodalSource(i)%c1P(ii)%zc
            !
            pointArray%XI = Max (this%nodsrc%NodalSource(i)%c1P(ii)%XI, Min(BoundingBox%XI, BoundingBox%XE))
            pointArray%YI = Max (this%nodsrc%NodalSource(i)%c1P(ii)%YI, Min(BoundingBox%YI, BoundingBox%YE))
            pointArray%ZI = Max (this%nodsrc%NodalSource(i)%c1P(ii)%ZI, Min(BoundingBox%ZI, BoundingBox%ZE))
            !
            pointArray%XE = Min (this%nodsrc%NodalSource(i)%c1P(ii)%XE, Max(BoundingBox%XI, BoundingBox%XE))
            pointArray%YE = Min (this%nodsrc%NodalSource(i)%c1P(ii)%YE, Max(BoundingBox%YI, BoundingBox%YE))
            if ((pointArray%zc /= 0).and.(this%nodsrc%NodalSource(i)%isElec))  then !only in case of Ez
               pointArray%ZE = Min (this%nodsrc%NodalSource(i)%c1P(ii)%ZE, Max(BoundingBox%ZI, BoundingBox%ZE-1))
            else
               pointArray%ZE = Min (this%nodsrc%NodalSource(i)%c1P(ii)%ZE, Max(BoundingBox%ZI, BoundingBox%ZE))
            end if
            !
            !
            do k1 = pointArray%ZI, pointArray%ZE
               do j1 = pointArray%YI, pointArray%YE
                  do i1 = pointArray%XI, pointArray%XE
                     if (pointArray%xc /= 0) then
                        !bug OLD 181214 sl_4_20mm_gli.nfde. Electric nodal source embedded in PEC and magnetic nodal in PMC will be ignored whether hard or soft
                        medium = media%sggMiEx (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ex Nodal source on PEC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        ! COMMENTED OUT 250816 BECAUSE IT GIVES AN ERROR JUST WHEN THE SOURCE FALLS ON AN MPI CUT. THE CASE OF punto_s%ZE = Min (this%nodsrc%NodalSource(i)%c1P(ii)%ZE, Max(BoundingBox%ZI, BoundingBox%ZE  )) WOULD HAVE TO BE HANDLED BUT I DID NOT WANT TO DO IT
                        !!!MEDIO = sggmiHx (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hx Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                     !
                     !
                     if (pointArray%yc /= 0) then
                        medium = media%sggMiEy (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ey Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        !
                        !!!MEDIO = sggmiHy (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hy Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                     !
                     !
                     if (pointArray%zc /= 0) then
                        medium = media%sggMiEz (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ez Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        !
                        !!!MEDIO = sggmiHz (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hz Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                  end do
               end do
            end do
            !
            !
            if ((pointArray%XI <= pointArray%XE) .AND. (pointArray%YI <= pointArray%YE) .AND. (pointArray%ZI <= pointArray%ZE)) then
               conta2 = conta2 + 1
               sgg%NodalSource(conta1)%gridPoint(conta2)%or = pointArray%or
               sgg%NodalSource(conta1)%gridPoint(conta2)%xc = pointArray%xc
               sgg%NodalSource(conta1)%gridPoint(conta2)%yc = pointArray%yc
               sgg%NodalSource(conta1)%gridPoint(conta2)%zc = pointArray%zc
               sgg%NodalSource(conta1)%gridPoint(conta2)%XI = pointArray%XI
               sgg%NodalSource(conta1)%gridPoint(conta2)%XE = pointArray%XE
               sgg%NodalSource(conta1)%gridPoint(conta2)%YI = pointArray%YI
               sgg%NodalSource(conta1)%gridPoint(conta2)%YE = pointArray%YE
               sgg%NodalSource(conta1)%gridPoint(conta2)%ZI = pointArray%ZI
               sgg%NodalSource(conta1)%gridPoint(conta2)%ZE = pointArray%ZE
               !TO ACCOMMODATE NODAL SOURCE AS LINE MEDIA AND BE ABLE TO VISUALIZE PROBES 010824
               sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
               sgg%Med(contamedia)%Is%LINE = .TRUE.
               sgg%Med(contamedia)%Priority = prior_IL
               sgg%Med(contamedia)%Epr =  1.0
               sgg%Med(contamedia)%Sigma = 0.
               sgg%Med(contamedia)%Mur =  1.0
               sgg%Med(contamedia)%SigmaM = 0.
               gridPoint%XI = pointArray%XI
               gridPoint%XE = pointArray%XE
               gridPoint%YI = pointArray%YI
               gridPoint%YE = pointArray%YE
               gridPoint%ZI = pointArray%ZI
               gridPoint%ZE = pointArray%ZE
               orientationIndex = pointArray%or
               isathinwire = .FALSE.
               numertag = 37
               call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
                  media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
                  Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
                  Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
                  Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
                  Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
                  Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
                  contamedia, isathinwire,verbose,numberOfAssignments)
            end if
            sgg%NodalSource(conta1)%numPoints = conta2 !update with the correct value
         end do
         !
         !
         do ii = 1, tama3
            pointArray%or = this%nodsrc%NodalSource(i)%c2P(ii)%or
            pointArray%XI = this%nodsrc%NodalSource(i)%c2P(ii)%XI
            pointArray%XE = this%nodsrc%NodalSource(i)%c2P(ii)%XE
            pointArray%YI = this%nodsrc%NodalSource(i)%c2P(ii)%YI
            pointArray%YE = this%nodsrc%NodalSource(i)%c2P(ii)%YE
            pointArray%ZI = this%nodsrc%NodalSource(i)%c2P(ii)%ZI
            pointArray%ZE = this%nodsrc%NodalSource(i)%c2P(ii)%ZE
            pointArray%xc = this%nodsrc%NodalSource(i)%c2P(ii)%xc
            pointArray%yc = this%nodsrc%NodalSource(i)%c2P(ii)%yc
            pointArray%zc = this%nodsrc%NodalSource(i)%c2P(ii)%zc
            !!correct bounding box
            pointArray%XI = Max (this%nodsrc%NodalSource(i)%c2p(ii)%XI, Min(BoundingBox%XI, BoundingBox%XE))
            pointArray%YI = Max (this%nodsrc%NodalSource(i)%c2p(ii)%YI, Min(BoundingBox%YI, BoundingBox%YE))
            pointArray%ZI = Max (this%nodsrc%NodalSource(i)%c2p(ii)%ZI, Min(BoundingBox%ZI, BoundingBox%ZE))
            !
            pointArray%XE = Min (this%nodsrc%NodalSource(i)%c2p(ii)%XE, Max(BoundingBox%XI, BoundingBox%XE))
            pointArray%YE = Min (this%nodsrc%NodalSource(i)%c2p(ii)%YE, Max(BoundingBox%YI, BoundingBox%YE))
            if ((pointArray%zc /= 0).and.(this%nodsrc%NodalSource(i)%isElec))  then !only in case of Ez
               pointArray%ZE = Min (this%nodsrc%NodalSource(i)%c2p(ii)%ZE, Max(BoundingBox%ZI, BoundingBox%ZE-1))
            else
               pointArray%ZE = Min (this%nodsrc%NodalSource(i)%c2p(ii)%ZE, Max(BoundingBox%ZI, BoundingBox%ZE))
            end if
            !
            pointArray%or = this%nodsrc%NodalSource(i)%c2p(ii)%or
            pointArray%xc = this%nodsrc%NodalSource(i)%c2p(ii)%xc
            pointArray%yc = this%nodsrc%NodalSource(i)%c2p(ii)%yc
            pointArray%zc = this%nodsrc%NodalSource(i)%c2p(ii)%zc
            !
            !
            do k1 = pointArray%ZI, pointArray%ZE
               do j1 = pointArray%YI, pointArray%YE
                  do i1 = pointArray%XI, pointArray%XE
                     if (pointArray%xc /= 0) then
                        medium = media%sggMiEx (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ex Nodal source on PEC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        !
                        !
                        !!!MEDIO = sggmiHx (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hx Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                     !
                     !
                     if (pointArray%yc /= 0) then
                        medium = media%sggMiEy (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ey Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        !
                        !!!MEDIO = sggmiHy (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hy Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                     !
                     !
                     if (pointArray%zc /= 0) then
                        medium = media%sggMiEz (i1, j1, k1)
                        isValid=.true.
                        !if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        ! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !ELSE
                        !  VALIDO = .TRUE.
                        !end if
                        if (this%nodsrc%NodalSource(i)%isElec) then
                           isValid = isValid .AND. ( .NOT. sgg%Med(medium)%Is%PEC)
                        end if
                        write (buff,*) 'Ez Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        if (.NOT. isValid) call  log_msg(LOG_WARN, 'PREPROCESS', buff)
                        !
                        !
                        !!!MEDIO = sggmiHz (i1, j1, k1)
                        !!!valido=.true.
                        !!!!if ( .NOT. this%nodsrc%NodalSource(i)%isHard) then
                        !!!!  VALIDO = (sgg%Med(MEDIO)%Is%Dielectric) .OR. (sgg%Med(MEDIO)%Is%EDispersive) .OR. &
                        !!!! & (sgg%Med(MEDIO)%Is%MDispersive)
                        !!!!ELSE
                        !!!!  VALIDO = .TRUE.
                        !!!!end if
                        !!!if ( .NOT. this%nodsrc%NodalSource(i)%isElec) then
                        !!!   VALIDO = VALIDO .AND. ( .NOT. sgg%Med(MEDIO)%Is%PMC)
                        !!!end if
                        !!!write (buff,*) 'WARNING: Hz Nodal source on PMC media will be ignored (', i1, j1, k1,')'
                        !!!if ( .NOT. VALIDO) call  WarnErrReport (buff)
                     end if
                  end do
               end do
            end do
            !
            !
            if ((pointArray%XI <= pointArray%XE) .AND. (pointArray%YI <= pointArray%YE) .AND. (pointArray%ZI <= pointArray%ZE)) then
               conta2 = conta2 + 1
               sgg%NodalSource(conta1)%gridPoint(conta2)%or = pointArray%or
               sgg%NodalSource(conta1)%gridPoint(conta2)%xc = pointArray%xc
               sgg%NodalSource(conta1)%gridPoint(conta2)%yc = pointArray%yc
               sgg%NodalSource(conta1)%gridPoint(conta2)%zc = pointArray%zc
               sgg%NodalSource(conta1)%gridPoint(conta2)%XI = pointArray%XI
               sgg%NodalSource(conta1)%gridPoint(conta2)%XE = pointArray%XE
               sgg%NodalSource(conta1)%gridPoint(conta2)%YI = pointArray%YI
               sgg%NodalSource(conta1)%gridPoint(conta2)%YE = pointArray%YE
               sgg%NodalSource(conta1)%gridPoint(conta2)%ZI = pointArray%ZI
               sgg%NodalSource(conta1)%gridPoint(conta2)%ZE = pointArray%ZE
               !TO ACCOMMODATE NODAL SOURCE AS LINE MEDIA AND BE ABLE TO VISUALIZE PROBES 010824
               sgg%Med(contamedia)%Is%DIELECTRIC = .TRUE.
               sgg%Med(contamedia)%Is%LINE = .TRUE.
               sgg%Med(contamedia)%Priority = prior_IL
               sgg%Med(contamedia)%Epr =  1.0
               sgg%Med(contamedia)%Sigma = 0.
               sgg%Med(contamedia)%Mur =  1.0
               sgg%Med(contamedia)%SigmaM = 0.
               gridPoint%XI = pointArray%XI
               gridPoint%XE = pointArray%XE
               gridPoint%YI = pointArray%YI
               gridPoint%YE = pointArray%YE
               gridPoint%ZI = pointArray%ZI
               gridPoint%ZE = pointArray%ZE
               orientationIndex = pointArray%or
               isathinwire = .FALSE.
               numertag = 37
               call CreateLineMM (layoutnumber, media%sggMtag, tag_numbers, numertag, media%sggMiEx, media%sggMiEy, media%sggMiEz, &
                  media%sggMiHx, media%sggMiHy, media%sggMiHz, Alloc_iEx_XI, &
                  Alloc_iEx_XE, Alloc_iEx_YI, Alloc_iEx_YE, Alloc_iEx_ZI, Alloc_iEx_ZE, Alloc_iEy_XI, Alloc_iEy_XE, Alloc_iEy_YI, &
                  Alloc_iEy_YE, Alloc_iEy_ZI, Alloc_iEy_ZE, Alloc_iEz_XI, Alloc_iEz_XE, Alloc_iEz_YI, Alloc_iEz_YE, Alloc_iEz_ZI, &
                  Alloc_iEz_ZE, Alloc_iHx_XI, Alloc_iHx_XE, Alloc_iHx_YI, Alloc_iHx_YE, Alloc_iHx_ZI, Alloc_iHx_ZE, Alloc_iHy_XI, &
                  Alloc_iHy_XE, Alloc_iHy_YI, Alloc_iHy_YE, Alloc_iHy_ZI, Alloc_iHy_ZE, Alloc_iHz_XI, Alloc_iHz_XE, Alloc_iHz_YI, &
                  Alloc_iHz_YE, Alloc_iHz_ZI, Alloc_iHz_ZE, sgg%Med, sgg%NumMedia, sgg%EShared, BoundingBox, gridPoint, orientationIndex, &
                  contamedia, isathinwire,verbose,numberOfAssignments)
            end if
            sgg%NodalSource(conta1)%numPoints = conta2 !update with the correct value
         end do
      end do
      !
      if (allocated(pointCount)) deallocate(pointCount)

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!PROBES
      !!!!!!!!!!!!!!!!!!!!!PROBES
      !!!!!!!!!!!!!!!!!!!!!PROBES
      !!!!!!!!!!!!!!!!!!!!!PROBES
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!FIRST I COUNT THEM
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!MasSondas     fields
      !
      tamaScrPrb = this%VolPrb%length
      if (createmapvtk) tamaScrPrb=tamaScrPrb+1
      tamaScrPrb = (tamaScrPrb)*3 !!!210618 I allocate triple in case the volumic ones are mixed tifr type
      tamaSonda = this%Sonda%length
      tamaoldSONDA = this%oldSONDA%n_probes
      tamaBloquePrb = this%BloquePRB%N_BP
      !total probes
      sgg%NumberRequest = (tamaSonda) + (tamaoldSONDA) + (tamaBloquePrb) + (tamaScrPrb)
     allocate(sgg%observation(1:sgg%NumberRequest))
      !initialization
      sgg%observation(1:sgg%NumberRequest)%nP            =-1
      sgg%observation(1:sgg%NumberRequest)%InitialTime   =-1
      sgg%observation(1:sgg%NumberRequest)%FinalTime     =-1
      sgg%observation(1:sgg%NumberRequest)%TimeStep      =-1
      sgg%observation(1:sgg%NumberRequest)%InitialFreq   =-1.0_RKIND
      sgg%observation(1:sgg%NumberRequest)%FinalFreq     =-1.0_RKIND
      sgg%observation(1:sgg%NumberRequest)%FreqStep      =-1.0_RKIND
      sgg%observation(1:sgg%NumberRequest)%outputrequest =' '
      sgg%observation(1:sgg%NumberRequest)%FileNormalize =' '
      sgg%observation(1:sgg%NumberRequest)%FreqDomain    =.false.
      sgg%observation(1:sgg%NumberRequest)%TimeDomain    =.false.
      sgg%observation(1:sgg%NumberRequest)%Saveall       =.false.
      sgg%observation(1:sgg%NumberRequest)%transferFlag      =.false.
      sgg%observation(1:sgg%NumberRequest)%Volumic       =.false.

      !
      !now I count them by blocks
      !
      do i = 1, tamaSonda
         ii = i
         sgg%observation(ii)%nP = 0
         tama2 = (this%Sonda%collection(i)%len_cor)
         do j = 1, tama2
            tempType = this%Sonda%collection(i)%cordinates(j)%or
            gridPoint%XI = this%Sonda%collection(i)%cordinates(j)%XI
            gridPoint%YI = this%Sonda%collection(i)%cordinates(j)%YI
            gridPoint%ZI = this%Sonda%collection(i)%cordinates(j)%ZI
            if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND.   &
            &    (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE) .AND.   &
            &   ((tempType == NP_COR_EX) .OR. (tempType == NP_COR_EY) .OR. (tempType == NP_COR_EZ) .OR.   &
            &     (tempType == NP_COR_HX) .OR. (tempType ==  NP_COR_HY) .OR. (tempType == NP_COR_HZ))) then
               sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
            else if (tempType == NP_COR_WIRECURRENT .or. tempType == NP_COR_CHARGE) then
               trappedNode=.false.
               loop_busqueda1: do j1 = 1, this%twires%n_tw
                  do i1 = 1, this%twires%TW(j1)%N_TWC
                     !node caught
                     if (this%twires%TW(j1)%TWC(i1)%nd == this%Sonda%collection(i)%cordinates(j)%XI) then
                        gridPoint%XI = this%twires%TW(j1)%TWC(i1)%i
                        gridPoint%YI = this%twires%TW(j1)%TWC(i1)%j
                        gridPoint%ZI = this%twires%TW(j1)%TWC(i1)%k
                        trappedNode=.true.
                        !
                        if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE).AND.(gridPoint%YI >= BoundingBox%YI) .AND. &
                        & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                           !
                           select case (this%twires%TW(j1)%TWC(i1)%D)
                            case (IEX, IEY, IEZ)
                              sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                           end select
                           exit loop_busqueda1
                        end if
                     end if
                  end do
               end do loop_busqueda1
               !if it has not been caught... we try SLANTED
               if (.not.trappedNode) then
                  loop_busqueda2: do j1 = 1, this%swires%n_sw
                     do i1 = 1, this%swires%SW(j1)%N_SWC
                        !node caught
                        if (this%swires%SW(j1)%SWC(i1)%nd == this%Sonda%collection(i)%cordinates(j)%XI) then
                           gridPoint%XI = floor(this%swires%SW(j1)%SWC(i1)%x)
                           gridPoint%YI = floor(this%swires%SW(j1)%SWC(i1)%y)
                           gridPoint%ZI = floor(this%swires%SW(j1)%SWC(i1)%z)
                           trappedNode=.true.
                           !
                           if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE).AND.(gridPoint%YI >= BoundingBox%YI) .AND. &
                           & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                              sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                              !
                              exit loop_busqueda2
                           end if
                        end if
                     end do
                  end do loop_busqueda2
               end if
               !if it has not been caught
               if (.not.trappedNode) then
                  write(buff,'(a,i9)') 'Current probe not found in WIRE segment ',this%Sonda%collection(i)%cordinates(j)%XI
                  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
            else if (abs(tempType) == NP_COR_LINE) then
               sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
            end if
         end do
      end do

      !Probes
      !
      do i = 1, tamaoldSONDA
         !accumulator
         ii = i + tamaSonda
         !far fields (it is not time domain but a special form of it)
         tama2 = (this%oldSONDA%probes(i)%n_FarField)
         if (tama2 > 1) then
            buff='Only one Far Field probe allowed'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         if (tama2 > 0) sgg%observation(ii)%nP = 1 !one point for the whole farfield (it is symbolic)
         !electric FIELDS
         tama2 = (this%oldSONDA%probes(i)%n_Electric)
         do j = 1, tama2
            tama3 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
            tama4 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
            tama5 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
            tama6 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
            buff='TAMANIOS DE PROBES EH RAROS'
            if ((tama3 /= tama4) .OR. (tama3 /= tama5) .OR. (tama3 /= tama6)) &
            &                call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            do k = 1, tama3
               gridPoint%XI = this%oldSONDA%probes(i)%Electric(j)%probe%i(k)
               gridPoint%YI = this%oldSONDA%probes(i)%Electric(j)%probe%j(k)
               gridPoint%ZI = this%oldSONDA%probes(i)%Electric(j)%probe%k(k)
               if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
               & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 3
               end if
            end do
         end do
         !MAGNETIC FIELDS
         tama2 = (this%oldSONDA%probes(i)%n_Magnetic)
         do j = 1, tama2
            tama3 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
            tama4 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
            tama5 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
            tama6 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
            buff='TAMANIOS DE PROBES EH RAROS'
            if ((tama3 /= tama4) .OR. (tama3 /= tama5) .OR. (tama3 /= tama6)) &
            &           call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            do k = 1, tama3
               gridPoint%XI = this%oldSONDA%probes(i)%Magnetic(j)%probe%i(k)
               gridPoint%YI = this%oldSONDA%probes(i)%Magnetic(j)%probe%j(k)
               gridPoint%ZI = this%oldSONDA%probes(i)%Magnetic(j)%probe%k(k)
               if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
               & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 3
               end if
            end do
         end do
      end do
      !Block Current Probes
      !
      do i = 1, tamaBloquePrb
         ii = i + tamaSonda + tamaoldSONDA
         sgg%observation(ii)%nP = 0
         gridPoint%XI = this%BloquePRB%BP(i)%i1
         gridPoint%YI = this%BloquePRB%BP(i)%j1
         gridPoint%ZI = this%BloquePRB%BP(i)%k1
         gridPoint%XE = this%BloquePRB%BP(i)%I2
         gridPoint%YE = this%BloquePRB%BP(i)%J2
         gridPoint%ZE = this%BloquePRB%BP(i)%K2
         !!!
         if (((gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. ((gridPoint%YI >= BoundingBox%YI).OR. (gridPoint%YI <= BoundingBox%YE)) .AND. &
            ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND. ((gridPoint%XE >= BoundingBox%XI).OR. (gridPoint%XE <= BoundingBox%XE)) .AND. &
            ((gridPoint%YE >= BoundingBox%YI) .OR. (gridPoint%YE <= BoundingBox%YE)) .AND. ((gridPoint%ZE >= BoundingBox%ZI).OR. (gridPoint%ZE <= BoundingBox%ZE))) then
            select case (this%BloquePRB%BP(i)%NML)
             case (IEX)
               do k = this%BloquePRB%BP(i)%i1, this%BloquePRB%BP(i)%I2, this%BloquePRB%BP(i)%skip
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               end do
             case (IEY)
               do k = this%BloquePRB%BP(i)%j1, this%BloquePRB%BP(i)%J2, this%BloquePRB%BP(i)%skip
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               end do
             case (IEZ)
               do k = this%BloquePRB%BP(i)%k1, this%BloquePRB%BP(i)%K2, this%BloquePRB%BP(i)%skip
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               end do
            end select
         end if
         !SIZE OF THE Bloque CURRENT PROBES
      end do

      !Volumic probes (similar to MasSondas BUT WITH FINAL POINTS LIKE THE Bloque PROBES)
      !now I count them by blocks
      do i = 1, tamaScrPrb/3  !!!210618 actually there is a third
         ii = i + tamaSonda + tamaoldSONDA + tamaBloquePrb
         sgg%observation(ii)%nP = 0
         ! create an empty vtk probe with initial time 0 for map purposes
         if (createmapvtk.and.(i==tamaScrPrb/3)) then !!!210618 actually there is a third
            tama2=1
            do j = 1, tama2
               tempType = MAPVTK
               gridPoint%XI = SINPML_fullsize(IHX)%XI !!! +1   !beware, if this is changed here also change it below !I subtract 1 so that with PEC conditions it does not draw them !the drawing of the conditions should be handled separately
               gridPoint%YI = SINPML_fullsize(IHY)%YI !!! +1
               gridPoint%ZI = SINPML_fullsize(IHZ)%ZI !!! +1
               gridPoint%XE = SINPML_fullsize(IHX)%XE !!! -1
               gridPoint%YE = SINPML_fullsize(IHY)%YE !!! -1
               gridPoint%ZE = SINPML_fullsize(IHZ)%ZE !!! -1
!!!               print *,layoutnumber,punto%XI,punto%YI,punto%ZI,punto%XE,punto%YE,punto%ZE
               if (((gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. &
               &   ((gridPoint%YI >= BoundingBox%YI) .OR. (gridPoint%YI <= BoundingBox%YE)) .AND. &
               &   ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND. &
               &   ((gridPoint%XE >= BoundingBox%XI) .OR. (gridPoint%XE <= BoundingBox%XE)) .AND. &
               &   ((gridPoint%YE >= BoundingBox%YI) .OR. (gridPoint%YE <= BoundingBox%YE)) .AND. &
               &   ((gridPoint%ZE >= BoundingBox%ZI) .OR. (gridPoint%ZE <= BoundingBox%ZE))) then
!!!                   print *,'----Dentro->',layoutnumber,punto%XI,punto%YI,punto%ZI,punto%XE,punto%YE,punto%ZE
                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               end if
            end do
         else
            tama2 = (this%VolPrb%collection(i)%len_cor)
            do j = 1, tama2
               tempType = this%VolPrb%collection(i)%cordinates(j)%or
               gridPoint%XI = this%VolPrb%collection(i)%cordinates(j)%XI
               gridPoint%YI = this%VolPrb%collection(i)%cordinates(j)%YI
               gridPoint%ZI = this%VolPrb%collection(i)%cordinates(j)%ZI
               gridPoint%XE = this%VolPrb%collection(i)%cordinates(j)%XE
               gridPoint%YE = this%VolPrb%collection(i)%cordinates(j)%YE
               gridPoint%ZE = this%VolPrb%collection(i)%cordinates(j)%ZE

               if (((gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. ((gridPoint%YI >= BoundingBox%YI) .OR.  &
               &     (gridPoint%YI <= BoundingBox%YE)) .AND. ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND.  &
               &    ((gridPoint%XE >= BoundingBox%XI) .OR. (gridPoint%XE <= BoundingBox%XE)) .AND. ((gridPoint%YE >= BoundingBox%YI) .OR.   &
               &     (gridPoint%YE <= BoundingBox%YE)) .AND. ((gridPoint%ZE >= BoundingBox%ZI) .OR. (gridPoint%ZE <= BoundingBox%ZE))) then

                  sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               end if
            end do
         end if
      end do
      ! if launched with -mapvtk a slice probe is created to see the structure

      !Now I create the observation points
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      sondas = 0
      do ii = 1, sgg%NumberRequest
         sondas = sondas + sgg%observation(ii)%nP
      end do
      !
      if (sondas > MAXPROBES) then
         write(buff,*) 'Too many probes= ', sondas, 'Either  or reduce the number of probes below ', &
         & MAXPROBES
         call log_msg(LOG_FATAL, 'PREPROCESS', buff)
      end if
      if (sondas > 1024) then
         write(buff,*) 'Number of probes ', &
         &   ' is over 1024. UNIX limit is typically 1024'// &
            ' Check! It will crash if ulimit -n is not set > ', sondas
         call log_msg(LOG_WARN, 'PREPROCESS', buff)
      end if

      !later I check the probe memory in case they run out in observation.f90
      !      if (sondas*BuffObse*4 > MaxMemoryProbes) then
      !        write(buff,*) 'Too much memory for the probes= ', sondas * BuffObse * 4, 'Probes= ', sondas,   &
      !         &     'Either reduce the number o&
      !       &f probes or recompile decreasing BuffObse ', BuffObse, 'or increasing ', MaxMemoryProbes
      !        call STOPONERROR(layoutnumber,num_procs,buff)
      !      end if
      !
      if (sgg%NumberRequest /= 0) then
         !allocate
         do ii = 1, sgg%NumberRequest
           allocate(sgg%observation(ii)%P(1:sgg%observation(ii)%nP))
            sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=NOTHING !dangerous bug 2012
            sgg%observation(ii)%TimeDomain = .false.
            sgg%observation(ii)%FreqDomain = .FALSE.
            sgg%observation(ii)%transferFlag = .FALSE.
            sgg%observation(ii)%Volumic = .FALSE.
            sgg%observation(ii)%FileNormalize=' '
            !strides
            sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Xtrancos = 1 !default
            sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ytrancos = 1 !default
            sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ztrancos = 1 !default
            !end strides
            !at the end it must remain the same
            !I reset it because I reuse it as a counter
            sgg%observation(ii)%nP=0 !reset it
            !
         end do
         do i = 1, tamaSonda
            ii = i
            tama2 = (this%Sonda%collection(i)%len_cor)
            !
            select case (this%Sonda%collection(i)%type2)
             case (NP_T2_time)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .FALSE.
               sgg%observation(ii)%transferFlag = .FALSE.
             case (NP_T2_FREQ)
               !I will output everything in time and transform it later
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .FALSE.
               !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
             case (NP_T2_TRANSFER)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .TRUE.
               buff='Transfer function only in Frequency Domain'
               !!           call STOPONERROR(layoutnumber,num_procs,buff)
             case (NP_T2_TIMEFREQ)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .FALSE.
               !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
             case (NP_T2_TIMETRANSF)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .TRUE.
               !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
             case (NP_T2_FREQTRANSF)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .TRUE.
               !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
             case (NP_T2_TIMEFRECTRANSF)
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .TRUE.
               sgg%observation(ii)%transferFlag = .TRUE.
            end select
            !repair info
            !
            if (sgg%observation(ii)%FreqDomain) then
               !save everything for later transform
               sgg%observation(ii)%Saveall = .TRUE.
            end if
            if ((this%Sonda%collection(i)%type1 == NP_T1_AMBOS)) then
               sgg%observation(ii)%Saveall = .TRUE.
               sgg%observation(ii)%TimeDomain = .TRUE.
            else
               continue
            end if
            !
            write(probenumber, '(i7)') ii
            !        sgg%observation(ii)%outputrequest=trim(adjustl(probenumber))//'_'// &
            !                                          trim(adjustl(this%Sonda%collection(i)%outputrequest))
            sgg%observation(ii)%outputrequest = trim (adjustl(this%Sonda%collection(i)%outputrequest))
            sgg%observation(ii)%InitialTime = this%Sonda%collection(i)%tstart
            sgg%observation(ii)%FinalTime = this%Sonda%collection(i)%tstop
            sgg%observation(ii)%TimeStep = this%Sonda%collection(i)%tstep
            if ((sgg%observation(ii)%FinalTime<TINY(1.0_RKIND)).OR.(sgg%observation(ii)%TimeStep<TINY(1.0_RKIND))) sgg%observation(ii)%Saveall = .TRUE.
            sgg%observation(ii)%InitialFreq = this%Sonda%collection(i)%fstart
            sgg%observation(ii)%FinalFreq = this%Sonda%collection(i)%fstop
            sgg%observation(ii)%FreqStep = this%Sonda%collection(i)%fstep
            sgg%observation(ii)%FileNormalize = trim (adjustl(this%Sonda%collection(i)%filename))
            !!!
            if ((sgg%observation(ii)%InitialFreq < 0.).or. &
                (sgg%observation(ii)%FinalFreq <= 1e-9).or. &
                (sgg%observation(ii)%FreqStep < 0.0_RKIND)) then
                  write(buff,*) 'Some incorrect frequency domain parameters (initial,final,step) ',sgg%observation(ii)%InitialFreq,sgg%observation(ii)%FinalFreq,sgg%observation(ii)%FreqStep
                  if (sgg%observation(ii)%FreqDomain) call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
            !!!
            do j = 1, tama2
               gridPoint%XI = this%Sonda%collection(i)%cordinates(j)%XI
               gridPoint%YI = this%Sonda%collection(i)%cordinates(j)%YI
               gridPoint%ZI = this%Sonda%collection(i)%cordinates(j)%ZI
               if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_EX) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEX
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_EY) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEY
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_EZ) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEZ
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_HX) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHX
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_HY) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHY
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_HZ) then
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHZ
                  end if
               else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_WIRECURRENT .or. &
                        this%Sonda%collection(i)%cordinates(j)%or == NP_COR_CHARGE) then
                  trappedNode=.false.
                  do_loop_busqueda: do j1 = 1, this%twires%n_tw
                     do i1 = 1, this%twires%TW(j1)%N_TWC
                        !node caught
                        if (this%twires%TW(j1)%TWC(i1)%nd == this%Sonda%collection(i)%cordinates(j)%XI) then
                           trappedNode=.true.
                           gridPoint%XI = this%twires%TW(j1)%TWC(i1)%i
                           gridPoint%YI = this%twires%TW(j1)%TWC(i1)%j
                           gridPoint%ZI = this%twires%TW(j1)%TWC(i1)%k
                           if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND.   &
                           &    (gridPoint%YI >= BoundingBox%YI) .AND. &
                           &    (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                              select case (this%twires%TW(j1)%TWC(i1)%D)
                               case (IEX)
                                 sgg%observation(i)%nP = sgg%observation(i)%nP + 1
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%node = this%twires%TW(j1)%TWC(i1)%nd
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%XI = gridPoint%XI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%YI = gridPoint%YI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%ZI = gridPoint%ZI
                                 if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_WIRECURRENT) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IJX
                                 else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_CHARGE) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IQX
                                 end if

                                 !it is noted with a different index
                                 !
                               case (IEY)
                                 sgg%observation(i)%nP = sgg%observation(i)%nP + 1
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%node = this%twires%TW(j1)%TWC(i1)%nd
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%XI = gridPoint%XI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%YI = gridPoint%YI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%ZI = gridPoint%ZI
                                 if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_WIRECURRENT) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IJY
                                 else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_CHARGE) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IQY
                                 end if
                               case (IEZ)
                                 sgg%observation(i)%nP = sgg%observation(i)%nP + 1
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%node = this%twires%TW(j1)%TWC(i1)%nd
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%XI = gridPoint%XI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%YI = gridPoint%YI
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%ZI = gridPoint%ZI
                                 if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_WIRECURRENT) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IJZ
                                 else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_CHARGE) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IQZ
                                 end if
                              end select
                              exit do_loop_busqueda
                           end if
                        end if
                     end do
                  end do do_loop_busqueda
                  if (.not.trappedNode) then
                     do_loop_busqueda3: do j1 = 1, this%swires%n_sw
                        do i1 = 1, this%swires%SW(j1)%N_SWC
                           if (this%swires%SW(j1)%SWC(i1)%nd == this%Sonda%collection(i)%cordinates(j)%XI) then
                              trappedNode=.true.
                              gridPoint%XI = floor(this%swires%SW(j1)%SWC(i1)%x)
                              gridPoint%YI = floor(this%swires%SW(j1)%SWC(i1)%y)
                              gridPoint%ZI = floor(this%swires%SW(j1)%SWC(i1)%z)
                              if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND.  &
                              &    (gridPoint%YI >= BoundingBox%YI) .AND. &
                              &    (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                                 sgg%observation(i)%nP = sgg%observation(i)%nP + 1
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%node = this%swires%SW(j1)%SWC(i1)%nd
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%XI = floor(this%swires%SW(j1)%SWC(i1)%x)
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%YI = floor(this%swires%SW(j1)%SWC(i1)%y)
                                 sgg%observation(i)%P(sgg%observation(i)%nP)%ZI = floor(this%swires%SW(j1)%SWC(i1)%z)
                                 if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_WIRECURRENT) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IJX
                                 else if (this%Sonda%collection(i)%cordinates(j)%or == NP_COR_CHARGE) then
                                    sgg%observation(i)%P(sgg%observation(i)%nP)%What = IQX
                                 end if
                                 exit do_loop_busqueda3
                              end if
                           end if
                        end do
                     end do do_loop_busqueda3
                  end if
               else if (abs(this%Sonda%collection(i)%cordinates(j)%or) == NP_COR_LINE) then
                  block
                     integer(kind=4) :: line_size, obs_size, idx
                     !intrinsic num_procs function coopted by num_procs global variable...
                     line_size = ubound(this%Sonda%collection(i)%cordinates,1)-lbound(this%Sonda%collection(i)%cordinates,1)+1
                     sgg%observation(i)%nP = sgg%observation(i)%nP + 1
                     obs_size =  sgg%observation(i)%nP
                     allocate(sgg%observation(i)%P(obs_size)%line(line_size))
                     sgg%observation(i)%P(obs_size)%What = LINEINTEGRAL
                     do idx = 1, line_size
                        sgg%observation(i)%P(obs_size)%line(idx)%x = this%Sonda%collection(i)%cordinates(idx)%Xi
                        sgg%observation(i)%P(obs_size)%line(idx)%y = this%Sonda%collection(i)%cordinates(idx)%Yi
                        sgg%observation(i)%P(obs_size)%line(idx)%z = this%Sonda%collection(i)%cordinates(idx)%Zi
                        if (this%Sonda%collection(i)%cordinates(idx)%Xe /= -1) then
                           sgg%observation(i)%P(obs_size)%line(idx)%orientation = sign(1, this%Sonda%collection(i)%cordinates(idx)%or)
                        else if (this%Sonda%collection(i)%cordinates(idx)%Ye /= -1) then
                           sgg%observation(i)%P(obs_size)%line(idx)%orientation = sign(2, this%Sonda%collection(i)%cordinates(idx)%or)
                        else if (this%Sonda%collection(i)%cordinates(idx)%Ze /= -1) then
                           sgg%observation(i)%P(obs_size)%line(idx)%orientation = sign(3, this%Sonda%collection(i)%cordinates(idx)%or)
                        end if
                     end do
                     sgg%observation(i)%P(obs_size)%XI = sgg%observation(i)%P(obs_size)%line(1)%x
                     sgg%observation(i)%P(obs_size)%YI = sgg%observation(i)%P(obs_size)%line(1)%y
                     sgg%observation(i)%P(obs_size)%ZI = sgg%observation(i)%P(obs_size)%line(1)%z
                  end block
               end if
            end do
         end do
         !
         !Probes themselves
         !
         do i = 1, tamaoldSONDA
            ii = i + tamaSonda
            sgg%observation(ii)%TimeDomain = .FALSE.
            sgg%observation(ii)%FreqDomain = .TRUE.
            sgg%observation(ii)%transferFlag = .FALSE.
            !farfields (it is not time domain but a special form of it)
            tama2 = (this%oldSONDA%probes(i)%n_FarField)
            write(buff,*) 'More than 1 Far Field box unsupported'
            if (tama2 > 1) call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            !
            do j = 1, tama2
               tama3 = (this%oldSONDA%probes(i)%FarField(j)%probe%n_cord)
               buff='FAR FIELD PROBE REQUIRES TWO COORDINATES FOR THE BOX'
               if (tama3 /= 2)  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               !
               sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
               gridPoint%XI = this%oldSONDA%probes(i)%FarField(j)%probe%i(1)
               gridPoint%YI = this%oldSONDA%probes(i)%FarField(j)%probe%j(1)
               gridPoint%ZI = this%oldSONDA%probes(i)%FarField(j)%probe%k(1)
               gridPoint%XE = this%oldSONDA%probes(i)%FarField(j)%probe%i(2)
               gridPoint%YE = this%oldSONDA%probes(i)%FarField(j)%probe%j(2)
               gridPoint%ZE = this%oldSONDA%probes(i)%FarField(j)%probe%k(2)
               !
               sgg%observation(ii)%P(1)%XI = gridPoint%XI
               sgg%observation(ii)%P(1)%YI = gridPoint%YI
               sgg%observation(ii)%P(1)%ZI = gridPoint%ZI
               sgg%observation(ii)%P(1)%XE = gridPoint%XE
               sgg%observation(ii)%P(1)%YE = gridPoint%YE
               sgg%observation(ii)%P(1)%ZE = gridPoint%ZE
               sgg%observation(ii)%P(1)%what = farfield
               !
               !it is not clipped because they are handled as plane waves
               !
               sgg%observation(ii)%InitialFreq   =this%oldSONDA%probes(i)%FarField(j)%probe%fstart
               sgg%observation(ii)%FinalFreq     =this%oldSONDA%probes(i)%FarField(j)%probe%fstop
               sgg%observation(ii)%FreqStep      =this%oldSONDA%probes(i)%FarField(j)%probe%fstep
               !
               sgg%observation(ii)%thetaStart    =this%oldSONDA%probes(i)%FarField(j)%probe%thetaStart
               sgg%observation(ii)%thetaStop     =this%oldSONDA%probes(i)%FarField(j)%probe%thetaStop
               sgg%observation(ii)%thetaStep     =this%oldSONDA%probes(i)%FarField(j)%probe%thetaStep
               !
               sgg%observation(ii)%phiStart   =this%oldSONDA%probes(i)%FarField(j)%probe%phiStart
               sgg%observation(ii)%phiStop    =this%oldSONDA%probes(i)%FarField(j)%probe%phiStop
               sgg%observation(ii)%phiStep    =this%oldSONDA%probes(i)%FarField(j)%probe%phiStep
               sgg%observation(ii)%FileNormalize    =this%oldSONDA%probes(i)%FarField(j)%probe%FileNormalize

               sgg%observation(ii)%outputrequest=trim(adjustl(this%oldSONDA%probes(i)%FarField(j)%probe%outputrequest))

               if ((sgg%observation(ii)%InitialFreq < 0.).or. &
                  (sgg%observation(ii)%FinalFreq <= 1e-9).or. &
                  (sgg%observation(ii)%FreqStep < 0.0_RKIND)) then
                  write(buff,*) 'Some incorrect frequency domain parameters (initial,final,step) ',sgg%observation(ii)%InitialFreq,sgg%observation(ii)%FinalFreq,sgg%observation(ii)%FreqStep
                  if (sgg%observation(ii)%FreqDomain) call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               !

            end do
            !electric FIELDS
            tama2 = (this%oldSONDA%probes(i)%n_Electric)
            do j = 1, tama2
               tama3 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
               tama4 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
               tama5 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
               tama6 = (this%oldSONDA%probes(i)%Electric(j)%probe%n_cord)
               buff='TAMANIOS DE PROBES EH RAROS'
               if ((tama3 /= tama4) .OR. (tama3 /= tama5) .OR. (tama3 /= tama6))  &
               &                call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               write(probenumber, '(i7)') ii
               do k = 1, tama3
                  gridPoint%XI = this%oldSONDA%probes(i)%Electric(j)%probe%i(k)
                  gridPoint%YI = this%oldSONDA%probes(i)%Electric(j)%probe%j(k)
                  gridPoint%ZI = this%oldSONDA%probes(i)%Electric(j)%probe%k(k)
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEX
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEY
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IEZ
                     !
                     !
                     sgg%observation(ii)%InitialTime = this%oldSONDA%probes(i)%Electric(j)%probe%tstart
                     sgg%observation(ii)%FinalTime = this%oldSONDA%probes(i)%Electric(j)%probe%tstop
                     sgg%observation(ii)%TimeStep = this%oldSONDA%probes(i)%Electric(j)%probe%tstep
                     if ((sgg%observation(ii)%FinalTime<TINY(1.0_RKIND)).OR.(sgg%observation(ii)%TimeStep<TINY(1.0_RKIND))) sgg%observation(ii)%Saveall = .TRUE.
                     sgg%observation(ii)%outputrequest = trim (adjustl(this%oldSONDA%probes(i)%Electric(j)%probe%outputrequest))
                     !
                  end if
               end do
            end do
            !MAGNETIC FIELDS
            tama2 = (this%oldSONDA%probes(i)%n_Magnetic)
            do j = 1, tama2
               tama3 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
               tama4 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
               tama5 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
               tama6 = (this%oldSONDA%probes(i)%Magnetic(j)%probe%n_cord)
               buff='TAMANIOS DE PROBES EH RAROS'
               if ((tama3 /= tama4) .OR. (tama3 /= tama5) .OR. (tama3 /= tama6))  &
               &                call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               do k = 1, tama3
                  gridPoint%XI = this%oldSONDA%probes(i)%Magnetic(j)%probe%i(k)
                  gridPoint%YI = this%oldSONDA%probes(i)%Magnetic(j)%probe%j(k)
                  gridPoint%ZI = this%oldSONDA%probes(i)%Magnetic(j)%probe%k(k)
                  if ((gridPoint%XI >= BoundingBox%XI) .AND. (gridPoint%XI <= BoundingBox%XE) .AND. (gridPoint%YI >= BoundingBox%YI) .AND. &
                  & (gridPoint%YI <= BoundingBox%YE) .AND. (gridPoint%ZI >= BoundingBox%ZI) .AND. (gridPoint%ZI <= BoundingBox%ZE)) then
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHX
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHY
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IHZ
                     !
                     !
                     sgg%observation(ii)%InitialTime = this%oldSONDA%probes(i)%Magnetic(j)%probe%tstart
                     sgg%observation(ii)%FinalTime = this%oldSONDA%probes(i)%Magnetic(j)%probe%tstop
                     sgg%observation(ii)%TimeStep = this%oldSONDA%probes(i)%Magnetic(j)%probe%tstep

                     if ((sgg%observation(ii)%FinalTime<TINY(1.0_RKIND)).OR.(sgg%observation(ii)%TimeStep<TINY(1.0_RKIND))) sgg%observation(ii)%Saveall = .TRUE.
                     sgg%observation(ii)%outputrequest = trim (adjustl(this%oldSONDA%probes(i)%Magnetic(j)%probe%outputrequest))
                  end if
               end do
            end do
            !careful, still to be implemented
            !traditional probes
         end do
         !Block current probes
         !
         do i = 1, tamaBloquePrb
            ii = i + tamaSonda + tamaoldSONDA
            gridPoint%XI = this%BloquePRB%BP(i)%i1
            gridPoint%YI = this%BloquePRB%BP(i)%j1
            gridPoint%ZI = this%BloquePRB%BP(i)%k1
            gridPoint%XE = this%BloquePRB%BP(i)%I2
            gridPoint%YE = this%BloquePRB%BP(i)%J2
            gridPoint%ZE = this%BloquePRB%BP(i)%K2
            if (((gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. ((gridPoint%YI >= BoundingBox%YI) .OR.   &
            &     (gridPoint%YI <= BoundingBox%YE)) .AND. ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND.   &
            &     ((gridPoint%XE >= BoundingBox%XI) .OR. (gridPoint%XE <= BoundingBox%XE)) .AND. ((gridPoint%YE >= BoundingBox%YI) .OR.   &
            &     (gridPoint%YE <= BoundingBox%YE)) .AND. ((gridPoint%ZE >= BoundingBox%ZI) .OR. (gridPoint%ZE <= BoundingBox%ZE))) then
               !
               !!!ADDED 15/07/15 FOR COMPATIBILITY WITH NEW PROBE IN FREQUENCY
               select case (this%BloquePRB%BP(i)%type2)
                case (NP_T2_time)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .FALSE.
                  sgg%observation(ii)%transferFlag = .FALSE.
                case (NP_T2_FREQ)
                  !I will output everything in time and transform it later
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .FALSE.
                  !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
                case (NP_T2_TRANSFER)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .TRUE.
                  buff='Transfer function only in Frequency Domain'
                  !!           call STOPONERROR(layoutnumber,num_procs,buff)
                case (NP_T2_TIMEFREQ)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .FALSE.
                  !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
                case (NP_T2_TIMETRANSF)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .TRUE.
                  !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
                case (NP_T2_FREQTRANSF)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .TRUE.
                  !                call STOPONERROR(layoutnumber,num_procs,'ONLY TIME DOMAIN DATA IN NEW PROBE')
                case (NP_T2_TIMEFRECTRANSF)
                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .TRUE.
                  sgg%observation(ii)%transferFlag = .TRUE.
               end select
               !repair info
               !
               if (sgg%observation(ii)%FreqDomain) then
                  !save everything for later transform
                  sgg%observation(ii)%Saveall = .TRUE.
               end if
               !!!          end if
               !
               write(probenumber, '(i7)') ii
               !        sgg%observation(ii)%outputrequest=trim(adjustl(probenumber))//'_'// &
               !                                          trim(adjustl(this%BloquePRB%BP(i)%outputrequest))
               sgg%observation(ii)%outputrequest = trim (adjustl(this%BloquePRB%BP(i)%outputrequest))
               sgg%observation(ii)%InitialTime = this%BloquePRB%BP(i)%tstart
               sgg%observation(ii)%FinalTime = this%BloquePRB%BP(i)%tstop
               sgg%observation(ii)%TimeStep = this%BloquePRB%BP(i)%tstep
               if ((sgg%observation(ii)%FinalTime<TINY(1.0_RKIND)).OR.(sgg%observation(ii)%TimeStep<TINY(1.0_RKIND))) sgg%observation(ii)%Saveall = .TRUE.
               sgg%observation(ii)%InitialFreq = this%BloquePRB%BP(i)%fstart
               sgg%observation(ii)%FinalFreq = this%BloquePRB%BP(i)%fstop
               sgg%observation(ii)%FreqStep = this%BloquePRB%BP(i)%fstep
               sgg%observation(ii)%FileNormalize = trim (adjustl(this%BloquePRB%BP(i)%FileNormalize))

               if ((sgg%observation(ii)%InitialFreq < 0.).or. &
                  (sgg%observation(ii)%FinalFreq <= 1e-9).or. &
                  (sgg%observation(ii)%FreqStep < 0.0_RKIND) ) then
                  write(buff,*) 'Some incorrect frequency domain parameters (initial,final,step) ',sgg%observation(ii)%InitialFreq,sgg%observation(ii)%FinalFreq,sgg%observation(ii)%FreqStep
                  if (sgg%observation(ii)%FreqDomain) call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               !END COMPATIBILITY 15/07/15
               select case (this%BloquePRB%BP(i)%NML)
                case (IEX)
                  do k = this%BloquePRB%BP(i)%i1, this%BloquePRB%BP(i)%I2, this%BloquePRB%BP(i)%skip
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = k
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XE = k
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YE = gridPoint%YE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZE = gridPoint%ZE
                     if (this%BloquePRB%BP(i)%t) then
                        !electric type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEJX
                     else
                        !MAGNETIC type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEMX
                     end if
                  end do
                case (IEY)
                  do k = this%BloquePRB%BP(i)%j1, this%BloquePRB%BP(i)%J2, this%BloquePRB%BP(i)%skip
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = k
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XE = gridPoint%XE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YE = k
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZE = gridPoint%ZE
                     if (this%BloquePRB%BP(i)%t) then
                        !electric type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEJY
                     else
                        !MAGNETIC type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEMY
                     end if
                  end do
                case (IEZ)
                  do k = this%BloquePRB%BP(i)%k1, this%BloquePRB%BP(i)%K2, this%BloquePRB%BP(i)%skip
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = k
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XE = gridPoint%XE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YE = gridPoint%YE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZE = k
                     if (this%BloquePRB%BP(i)%t) then
                        !electric type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEJZ
                     else
                        !MAGNETIC type
                        sgg%observation(ii)%P(sgg%observation(ii)%nP)%What = IBLOQUEMZ
                     end if
                  end do
               end select
            end if
            !SIZE OF THE Bloque CURRENT PROBES
         end do

         !Volumic probes (similar to MasSondas BUT WITH FINAL POINTS LIKE THE Bloque PROBES)
         !now I count them by blocks
         !
         memo=0
!!!210618
         do i = 1, tamaScrPrb/3 !!!210618 actually there is a third
            ii = i + tamaSonda + tamaoldSONDA + tamaBloquePrb
            !create vtk probe at the end of mapping
            if (createmapvtk.and.(i==tamaScrPrb/3)) then !!!210618 actually there is a third
               sgg%observation(ii)%TimeDomain = .TRUE.
               sgg%observation(ii)%FreqDomain = .FALSE.
               sgg%observation(ii)%transferFlag = .FALSE.
               sgg%observation(ii)%saveall = .FALSE.
               sgg%observation(ii)%nP = 0
               sgg%observation(ii)%Volumic = .true.
               sgg%observation(ii)%InitialTime =     sgg%dt
               sgg%observation(ii)%FinalTime =        sgg%dt+sgg%dt/300.0_RKIND
               sgg%observation(ii)%TimeStep =         sgg%dt !OUTPUTS ONLY ONE
               sgg%observation(ii)%outputrequest = ' '
               sgg%observation(ii)%InitialFreq = 0.0_RKIND
               sgg%observation(ii)%FinalFreq =  0.0_RKIND
               sgg%observation(ii)%FreqStep =  0.0_RKIND
               sgg%observation(ii)%FileNormalize = ''
               tama2 = 1
               if (tama2 >1) then
                  write(buff,*) 'Only 1 Volumic probe allown per section'
                  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               do j = 1, tama2
                  !I clip these probes to allow out-of-the box snapshot probes !beware, if this is changed here also change it above
                  tempType = MAPVTK
                  gridPoint%XI = SINPML_fullsize(IHX)%XI   !!! +1
                  gridPoint%YI = SINPML_fullsize(IHY)%YI   !!! +1
                  gridPoint%ZI = SINPML_fullsize(IHZ)%ZI   !!! +1
                  gridPoint%XE = SINPML_fullsize(IHX)%XE   !!! -1
                  gridPoint%YE = SINPML_fullsize(IHY)%YE   !!! -1
                  gridPoint%ZE = SINPML_fullsize(IHZ)%ZE   !!! -1

                  memo=memo+(gridPoint%XE-gridPoint%XI+1)*(gridPoint%YE-gridPoint%YI+1)*(gridPoint%ZE-gridPoint%ZI+1)

                  if (( (gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. &
                  &    ((gridPoint%YI >= BoundingBox%YI) .OR. (gridPoint%YI <= BoundingBox%YE)) .AND. &
                  &    ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND. &
                  &    ((gridPoint%XE >= BoundingBox%XI) .OR. (gridPoint%XE <= BoundingBox%XE)) .AND. &
                  &    ((gridPoint%YE >= BoundingBox%YI) .OR. (gridPoint%YE <= BoundingBox%YE)) .AND. &
                  &    ((gridPoint%ZE >= BoundingBox%ZI) .OR. (gridPoint%ZE <= BoundingBox%ZE))) then

                     !
                     write(probenumber, '(i7)') ii
                     !            sgg%observation(ii)%outputrequest=trim(adjustl(probenumber))//'_'// &
                     !                                              trim(adjustl(this%BloquePrb%BP(i)%outputrequest))
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XE = gridPoint%XE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YE = gridPoint%YE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZE = gridPoint%ZE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%what = tempType
                  end if
               end do
!!!!210618 dummy extras are also created for the vtk
               sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
               sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .false.
               sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
               if (associated(this%VolPrb%collection).and.(tamaScrPrb/=0).and.(i<=this%VolPrb%length)) then !280618 & 220319
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
               else
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=' ' !it is an unnamed mapvtk dummy 280618
               end if
               sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
              allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = NOTHING
!
               sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
               sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .false.
               sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .false.
               if (associated(this%VolPrb%collection).and.(tamaScrPrb/=0).and.(i<=this%VolPrb%length)) then !280618 & 220319
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
               else
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=' ' !it is an unnamed mapvtk dummy 280618
               end if
               sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
              allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = NOTHING

!!!210618 triples frequency probe info
               sgg%observation(tamaScrPrb/3+ii)%Volumic                                            =  sgg%observation(ii)%Volumic
               sgg%observation(tamaScrPrb/3+ii)%InitialTime                                        =  sgg%observation(ii)%InitialTime
               sgg%observation(tamaScrPrb/3+ii)%FinalTime                                          =  sgg%observation(ii)%FinalTime
               sgg%observation(tamaScrPrb/3+ii)%TimeStep                                           =  sgg%observation(ii)%TimeStep
               sgg%observation(tamaScrPrb/3+ii)%InitialFreq                                        =  sgg%observation(ii)%InitialFreq
               sgg%observation(tamaScrPrb/3+ii)%FinalFreq                                          =  sgg%observation(ii)%FinalFreq
               sgg%observation(tamaScrPrb/3+ii)%FreqStep                                           =  sgg%observation(ii)%FreqStep
               sgg%observation(tamaScrPrb/3+ii)%FileNormalize                                      =  sgg%observation(ii)%FileNormalize
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%XI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%YI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%ZI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%XE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XE
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%YE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YE
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%ZE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZE
               !
               !strides
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Xtrancos = 1 !default
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Ytrancos = 1 !default
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Ztrancos = 1 !default
               !end strides

               !!!!!!!!!!!!!!!!!!
               sgg%observation(2*tamaScrPrb/3+ii)%Volumic                                          =  sgg%observation(ii)%Volumic
               sgg%observation(2*tamaScrPrb/3+ii)%InitialTime                                      =  sgg%observation(ii)%InitialTime
               sgg%observation(2*tamaScrPrb/3+ii)%FinalTime                                        =  sgg%observation(ii)%FinalTime
               sgg%observation(2*tamaScrPrb/3+ii)%TimeStep                                         =  sgg%observation(ii)%TimeStep
               sgg%observation(2*tamaScrPrb/3+ii)%InitialFreq                                      =  sgg%observation(ii)%InitialFreq
               sgg%observation(2*tamaScrPrb/3+ii)%FinalFreq                                        =  sgg%observation(ii)%FinalFreq
               sgg%observation(2*tamaScrPrb/3+ii)%FreqStep                                         =  sgg%observation(ii)%FreqStep
               sgg%observation(2*tamaScrPrb/3+ii)%FileNormalize                                    =  sgg%observation(ii)%FileNormalize
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%XI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%YI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%ZI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%XE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XE
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%YE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YE
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%ZE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZE
               !
               !strides
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Xtrancos = 1 !default
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Ytrancos = 1 !default
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Ztrancos = 1 !default
               !end strides

            else !of the mapvtk
!!!210618
               sgg%observation(ii)%Volumic = .true.
               sgg%observation(ii)%InitialTime =      this%VolPrb%collection(i)%tstart
               sgg%observation(ii)%FinalTime =        this%VolPrb%collection(i)%tstop
               sgg%observation(ii)%TimeStep =         this%VolPrb%collection(i)%tstep
               sgg%observation(ii)%outputrequest = trim (adjustl(this%VolPrb%collection(i)%outputrequest))
               sgg%observation(ii)%InitialFreq =      this%VolPrb%collection(i)%fstart
               sgg%observation(ii)%FinalFreq =        this%VolPrb%collection(i)%fstop
               sgg%observation(ii)%FreqStep =         this%VolPrb%collection(i)%fstep
               sgg%observation(ii)%FileNormalize = trim (adjustl(this%VolPrb%collection(i)%filename))
               sgg%observation(ii)%nP = 0
               tama2 = (this%VolPrb%collection(i)%len_cor)
               if (tama2 >1) then
                  write(buff,*) 'Only 1 Volumic probe allown per section'
                  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               do j = 1, tama2
                  !I clip these probes to allow out-of-the box snapshot probes
                  tempType = this%VolPrb%collection(i)%cordinates(j)%or
                  gridPoint%XI = max(this%VolPrb%collection(i)%cordinates(j)%XI,SINPML_fullsize(IEX)%XI)
                  gridPoint%YI = max(this%VolPrb%collection(i)%cordinates(j)%YI,SINPML_fullsize(IEY)%YI)
                  gridPoint%ZI = max(this%VolPrb%collection(i)%cordinates(j)%ZI,SINPML_fullsize(IEZ)%ZI)
                  gridPoint%XE = min(this%VolPrb%collection(i)%cordinates(j)%XE,SINPML_fullsize(IEX)%XE)
                  gridPoint%YE = min(this%VolPrb%collection(i)%cordinates(j)%YE,SINPML_fullsize(IEY)%YE)
                  gridPoint%ZE = min(this%VolPrb%collection(i)%cordinates(j)%ZE,SINPML_fullsize(IEZ)%ZE)
                  memo=memo+(gridPoint%XE-gridPoint%XI+1)*(gridPoint%YE-gridPoint%YI+1)*(gridPoint%ZE-gridPoint%ZI+1)

                  if (((gridPoint%XI >= BoundingBox%XI) .OR. (gridPoint%XI <= BoundingBox%XE)) .AND. &
                  &    ((gridPoint%YI >= BoundingBox%YI) .OR. (gridPoint%YI <= BoundingBox%YE)) .AND. &
                  &    ((gridPoint%ZI >= BoundingBox%ZI) .OR. (gridPoint%ZI <= BoundingBox%ZE)) .AND. &
                  &    ((gridPoint%XE >= BoundingBox%XI) .OR. (gridPoint%XE <= BoundingBox%XE)) .AND. &
                  &    ((gridPoint%YE >= BoundingBox%YI) .OR. (gridPoint%YE <= BoundingBox%YE)) .AND. &
                  &    ((gridPoint%ZE >= BoundingBox%ZI) .OR. (gridPoint%ZE <= BoundingBox%ZE))) then

                     !
                     write(probenumber, '(i7)') ii
                     !            sgg%observation(ii)%outputrequest=trim(adjustl(probenumber))//'_'// &
                     !                                              trim(adjustl(this%BloquePrb%BP(i)%outputrequest))
                     !
                     sgg%observation(ii)%nP = sgg%observation(ii)%nP + 1
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XI = gridPoint%XI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YI = gridPoint%YI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZI = gridPoint%ZI
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%XE = gridPoint%XE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%YE = gridPoint%YE
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%ZE = gridPoint%ZE
                     !strides
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%Xtrancos = this%VolPrb%collection(i)%cordinates(sgg%observation(ii)%nP)%Xtrancos
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%Ytrancos = this%VolPrb%collection(i)%cordinates(sgg%observation(ii)%nP)%Ytrancos
                     sgg%observation(ii)%P(sgg%observation(ii)%nP)%Ztrancos = this%VolPrb%collection(i)%cordinates(sgg%observation(ii)%nP)%Ztrancos
                     !end strides

                  end if
               end do
!
               select case (this%VolPrb%collection(i)%type2)
                case (NP_T2_time)

                  sgg%observation(ii)%TimeDomain = .TRUE.
                  sgg%observation(ii)%FreqDomain = .FALSE.
                  sgg%observation(ii)%transferFlag = .FALSE.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=tempType
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = NOTHING
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = NOTHING
!
                case (NP_T2_FREQ)
                  !I will TRANSFORM ON THE FLY
                  sgg%observation(ii)%TimeDomain = .false.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=NOTHING  !nothing must prevail
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .TRUE.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = tempType
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = NOTHING
!
                case (NP_T2_TRANSFER)
                  !I will TRANSFORM ON THE FLY
                  sgg%observation(ii)%TimeDomain = .false.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=NOTHING   !nothing prevails over the previous true ones
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = NOTHING
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = tempType
                case (NP_T2_TIMEFREQ)
                  sgg%observation(ii)%TimeDomain = .true.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=tempType   !nothing prevails over the previous true ones
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .TRUE.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = tempType
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = NOTHING
                case (NP_T2_TIMETRANSF)
                  sgg%observation(ii)%TimeDomain = .true.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=tempType   !nothing prevails over the previous true ones
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = NOTHING
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = tempType
                case (NP_T2_FREQTRANSF)
                  sgg%observation(ii)%TimeDomain = .false.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=NOTHING
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .TRUE.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = tempType
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = tempType
!
                case (NP_T2_TIMEFRECTRANSF)
                  sgg%observation(ii)%TimeDomain = .true.
                  sgg%observation(ii)%FreqDomain = .false.
                  sgg%observation(ii)%transferFlag = .false.
                  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%what=tempType
!
                  sgg%observation(tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(tamaScrPrb/3+ii)%FreqDomain = .TRUE.
                  sgg%observation(tamaScrPrb/3+ii)%transferFlag =   .false.
                  sgg%observation(tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_df_'
                  sgg%observation(tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP))
                  sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%what = tempType
!
                  sgg%observation(2*tamaScrPrb/3+ii)%TimeDomain = .false.
                  sgg%observation(2*tamaScrPrb/3+ii)%FreqDomain = .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%transferFlag =   .true.
                  sgg%observation(2*tamaScrPrb/3+ii)%outputrequest=trim (adjustl(this%VolPrb%collection(i)%outputrequest))//'_tr_'
                  sgg%observation(2*tamaScrPrb/3+ii)%nP= sgg%observation(ii)%np
                 allocate(sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP))
                  sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%what = tempType
!
               end select
!!!210618 triples frequency probe info
               sgg%observation(tamaScrPrb/3+ii)%Volumic                                            =  sgg%observation(ii)%Volumic
               sgg%observation(tamaScrPrb/3+ii)%InitialTime                                        =  sgg%observation(ii)%InitialTime
               sgg%observation(tamaScrPrb/3+ii)%FinalTime                                          =  sgg%observation(ii)%FinalTime
               sgg%observation(tamaScrPrb/3+ii)%TimeStep                                           =  sgg%observation(ii)%TimeStep
               sgg%observation(tamaScrPrb/3+ii)%InitialFreq                                        =  sgg%observation(ii)%InitialFreq
               sgg%observation(tamaScrPrb/3+ii)%FinalFreq                                          =  sgg%observation(ii)%FinalFreq
               sgg%observation(tamaScrPrb/3+ii)%FreqStep                                           =  sgg%observation(ii)%FreqStep
               sgg%observation(tamaScrPrb/3+ii)%FileNormalize                                      =  sgg%observation(ii)%FileNormalize
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%XI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%YI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%ZI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZI
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%XE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XE
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%YE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YE
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%ZE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZE
               !strides
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Xtrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Xtrancos
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Ytrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ytrancos
               sgg%observation(tamaScrPrb/3+ii)%P(1:sgg%observation(tamaScrPrb/3+ii)%nP)%Ztrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ztrancos
               !end strides
               !!!!!!!!!!!!!!!!!!
               sgg%observation(2*tamaScrPrb/3+ii)%Volumic                                          =  sgg%observation(ii)%Volumic
               sgg%observation(2*tamaScrPrb/3+ii)%InitialTime                                      =  sgg%observation(ii)%InitialTime
               sgg%observation(2*tamaScrPrb/3+ii)%FinalTime                                        =  sgg%observation(ii)%FinalTime
               sgg%observation(2*tamaScrPrb/3+ii)%TimeStep                                         =  sgg%observation(ii)%TimeStep
               sgg%observation(2*tamaScrPrb/3+ii)%InitialFreq                                      =  sgg%observation(ii)%InitialFreq
               sgg%observation(2*tamaScrPrb/3+ii)%FinalFreq                                        =  sgg%observation(ii)%FinalFreq
               sgg%observation(2*tamaScrPrb/3+ii)%FreqStep                                         =  sgg%observation(ii)%FreqStep
               sgg%observation(2*tamaScrPrb/3+ii)%FileNormalize                                    =  sgg%observation(ii)%FileNormalize
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%XI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%YI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%ZI    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZI
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%XE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%XE
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%YE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%YE
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%ZE    =  sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%ZE
               !strides
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Xtrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Xtrancos
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Ytrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ytrancos
               sgg%observation(2*tamaScrPrb/3+ii)%P(1:sgg%observation(2*tamaScrPrb/3+ii)%nP)%Ztrancos =sgg%observation(ii)%P(1:sgg%observation(ii)%nP)%Ztrancos
               !end strides

!!!210618
!!!find 210618
            end if
            !OF THE VolumicPROBLES
         end do
!!!210618
         do i = tamaScrPrb/3+1,tamaScrPrb
            ii = i + tamaSonda + tamaoldSONDA + tamaBloquePrb !Bug 040718
            if (sgg%observation(ii)%nP /=1) then
!for 040718
               write(buff,*) '----> Volumic probe ii. np=',sgg%observation(ii)%nP
               call print11 (layoutnumber, buff)
               write(buff,*) '----> Volumic probe ii. outputrequest=',trim(adjustl(sgg%observation(ii)%outputrequest))
               call print11 (layoutnumber, buff)
!end for debugging
               write(buff,*) 'Buggy error in Volumic probes. np/=1. , np=',sgg%observation(ii)%nP
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
         end do
!!!find 210618

         !later I check the probes in case they run out of memory in observation.f90
         !        if ((memo+sondas)*BuffObse*4 > MaxMemoryProbes) then
         !          write(buff,*) 'Too much memory for the probes= ', (memo+sondas)*BuffObse*4, 'Probes= ', (memo+sondas), &
         !         & 'Either reduce the number of probes or recompile decreasing BuffObse ', BuffObse, 'or increasing ', MaxMemoryProbes
         !          call STOPONERROR(layoutnumber,num_procs,buff)
         !        end if

         !of the if sgg%numberrequest
      end if
      !the following goto 8 lines I comment out on 27/10/14 because I "think" the shared information needs updating
      !this bug appears in bug_OLD221014_a400m_skindepth in Modelo.nfde
      !!!goto 8 !!!!?
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !Update the number of the shared fields
      if (updateshared) then !!a lot of time is lost here; added -noshared flag to avoid it 040717
         write(buff,*) 'INIT UPDATING SHARED INFO. This process may take time!'
         call print11 (layoutnumber, buff)
         write(buff,*) 'Launch with -noshared to skip this process (just relevant for structured NIBC CFCs and Anisot.)'
         call print11 (layoutnumber, buff)
         do i1 = 1, sgg%EShared%conta
            do j1 = i1 + 1, sgg%EShared%conta
               if ((sgg%Med(sgg%EShared%elem(i1)%SharedMed)%Priority == sgg%Med(sgg%EShared%elem(j1)%SharedMed)%Priority) .AND. &
               & (sgg%EShared%elem(i1)%field == sgg%EShared%elem(j1)%field) .AND. (sgg%EShared%elem(i1)%i == sgg%EShared%elem(j1)%i) &
               & .AND. (sgg%EShared%elem(i1)%j == sgg%EShared%elem(j1)%j) .AND. (sgg%EShared%elem(i1)%k == sgg%EShared%elem(j1)%k)) &
               & then
                  sgg%EShared%elem(i1)%times = sgg%EShared%elem(i1)%times + 1
                  sgg%EShared%elem(j1)%times = sgg%EShared%elem(j1)%times + 1
                  !!!!!!!!   write (17,*) i1,j1,sgg%EShared%elem(j1)%times,sgg%Med(sgg%EShared%elem(j1)%SharedMed)%Priority
                  if (sgg%EShared%elem(j1)%times > 4) then
                     write(buff,'(a,4i5)') 'More than 4 media try to occupy ', sgg%EShared%elem(j1)%field,sgg%EShared%elem(j1)%i,   &
                        sgg%EShared%elem(j1)%j, sgg%EShared%elem(j1)%k
                     if ( ((.not.sgg%Med(sgg%EShared%elem(i1)%SharedMed)%is%thinwire).and.(.not.sgg%Med(sgg%EShared%elem(j1)%SharedMed)%is%thinwire)).and. &
                        ((.not.sgg%Med(sgg%EShared%elem(i1)%SharedMed)%is%SlantedWire).and.(.not.sgg%Med(sgg%EShared%elem(j1)%SharedMed)%is%SlantedWire)).or.verbose) call  log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
               end if
            end do
         end do
         !Update the number of the shared fields
         do i1 = 1, sgg%HShared%conta
            do j1 = i1 + 1, sgg%HShared%conta
               if ((sgg%Med(sgg%HShared%elem(i1)%SharedMed)%Priority == sgg%Med(sgg%HShared%elem(j1)%SharedMed)%Priority) .AND. &
               & (sgg%HShared%elem(i1)%field == sgg%HShared%elem(j1)%field) .AND. (sgg%HShared%elem(i1)%i == sgg%HShared%elem(j1)%i) &
               & .AND. (sgg%HShared%elem(i1)%j == sgg%HShared%elem(j1)%j) .AND. (sgg%HShared%elem(i1)%k == sgg%HShared%elem(j1)%k)) &
               & then
                  sgg%HShared%elem(i1)%times = sgg%HShared%elem(i1)%times + 1
                  sgg%HShared%elem(j1)%times = sgg%HShared%elem(j1)%times + 1
                  if (sgg%HShared%elem(j1)%times > 4) then
                     write(buff,'(a,4i5)') 'More than 4 media try to occupy ', sgg%hShared%elem(j1)%field,sgg%HShared%elem(j1)%i,  &
                        sgg%HShared%elem(j1)%j, sgg%HShared%elem(j1)%k
                     if ( ((.not.sgg%Med(sgg%EShared%elem(i1)%SharedMed)%is%thinwire).and.(.not.sgg%Med(sgg%EShared%elem(j1)%SharedMed)%is%thinwire)).and. &
                        ((.not.sgg%Med(sgg%EShared%elem(i1)%SharedMed)%is%SlantedWire).and.(.not.sgg%Med(sgg%EShared%elem(j1)%SharedMed)%is%SlantedWire)).or.verbose) call  log_msg(LOG_INFO, 'PREPROCESS', buff)
                  end if
               end if
            end do
         end do
         !end shared
8        continue
         write(buff,*) '[OK] END UPDATING SHARED INFO'
         call print11 (layoutnumber, buff)
      end if !of updateshared

      !FOR THE EXTRA LAYER 2013
      if (extraMedium%exists) then
         CONTAMEDIA = CONTAMEDIA+1
         if  (extraMedium%elementIndex /= contamedia) then !should be already done earlier
            call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in media count. ')
         end if
         extraMedium%elementIndex=CONTAMEDIA
      end if
      !!!!!!!!!!!!!
      sgg%NumMedia = contamedia
      !medium 0 does not need compression


      if ((CLIPREGION)) then !ALLOW four AIR CELLS TO CLIP LARGE PROBLEMS WITH NO PROBLEMS WITH BOUNDARIES only without MPI
         do field=1,6
            do K= sgg%Alloc(field)%ZI   , sgg%Alloc(field)%ZE
               do J= sgg%Alloc(field)%YI   , sgg%Alloc(field)%YE
                  do I= sgg%Alloc(field)%XI   , sgg%Alloc(field)%XE
                     if ( (i>=sinpml_FULLSIZE(field)%XI)  .AND.(i<=sinpml_FULLSIZE(field)%XI+4).OR. &
                        (i>=sinpml_FULLSIZE(field)%XE-4).AND.(i<=sinpml_FULLSIZE(field)%XE  ).OR. &
                        (J>=sinpml_FULLSIZE(field)%YI)  .AND.(j<=sinpml_FULLSIZE(field)%YI+4).OR. &
                        (J>=sinpml_FULLSIZE(field)%YE-4).AND.(j<=sinpml_FULLSIZE(field)%YE  ).OR. &
                        (K>=sinpml_FULLSIZE(field)%ZI)  .AND.(K<=sinpml_FULLSIZE(field)%ZI+4).OR. &
                        (K>=sinpml_FULLSIZE(field)%ZE-4).AND.(K<=sinpml_FULLSIZE(field)%ZE  )) then
                        select case (field)
                         case (IEX)
                           media%sggMIEX(I,J,K)=1
                         case (IEY)
                           media%sggMIEY(I,J,K)=1
                         case (IEZ)
                           media%sggMIEZ(I,J,K)=1
                         case (IHX)
                           media%sggMiHX(I,J,K)=1
                         case (IHY)
                           media%sggMiHY(I,J,K)=1
                         case (IHZ)
                           media%sggMiHZ(I,J,K)=1
                        end select
                     end if
                  end do
               end do
            end do
         end do !of field
      end if !of CLIPREGION

      !!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!end clipping
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!
      call CreatePMLmatrix (layoutnumber, num_procs,sgg,media%sggMiEx,media%sggMiEy,media%sggMiEz,media%sggMiHx,media%sggMiHy,media%sggMiHz, SINPML_fullsize, fullsize, BoundingBox, sgg%Med, sgg%NumMedia, sgg%Border,extraMedium)
      sgg%EndPMLMedia = sgg%NumMedia

      !
#ifdef CompileWithInt1
      if (sgg%NumMedia > 127) then
         close (14)
         if (sgg%NumMedia > 32767) then
            buff='Number of media>32767. Recompile with #define CompileWithInt4'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         else
            buff='Number of media>127. Recompile with #define CompileWithInt2'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
      end if
#endif
#ifdef CompileWithInt2
      if (sgg%NumMedia > 32767) then
         close (14)
         buff='Number of media>32767. Recompile with #define CompileWithInt4'
         call log_msg(LOG_FATAL, 'PREPROCESS', buff)
      end if
#endif
#ifdef CompileWithInt4
      if (sgg%NumMedia > 2.0e9) then
         close (14)
         buff='Number of media>2^31-1. Cannot continue. '
         call log_msg(LOG_FATAL, 'PREPROCESS', buff)
      end if
#endif
      !read the source files
      !
      call read_TIMEFRECTRANSFsourcefiles(simu_devia)
      !
      do ii = 1, tamaSonda
         !Read the time normalization file
         !
         if (sgg%observation(ii)%transferFlag) then
            errnofile = .FALSE.
            inquire(file=trim(adjustl(sgg%observation(ii)%FileNormalize)), EXIST=errnofile)
            if (.NOT. errnofile) then
               buff=trim(adjustl(sgg%observation(ii)%FileNormalize))//' DOES NOT EXIST'
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
         end if
         !
      end do
!!!!adjust the lossy flag of the media (261115) !although it is already done above, I redo it here
!!!!beware that the user always sets conductivity in !!compo so that this does not blow up
!!!mamma mia. commented out the following on 120123 so that setting a lossy thin wire connected with a resistor is correct. bug test_GGGbugresis_wire_stoch_foragasconbug
      !!!do i = 1, sgg%NumMedia
      !!!      if ( (.not.(sgg%med(i)%is%PEC)).and.(sgg%med(i)%sigma >= 1e-4) ) then
      !!!         sgg%med(i)%is%lossy = .true.
      !!!      else
      !!!         sgg%med(i)%is%lossy = .false.
      !!!      end if
      !!!end do
      !!!end 120123
!!!!!!
      !!!!!!!!!!do a final check if magnetic media are present
      !sgg jun'12 leave it always .true. because it is the safest
      !sgg%thereAreMagneticMedia=.false.
      !sgg%thereArePMLMagneticMedia=.false.
      !medioespecial = .false.
      !do ii=1,sgg%NumMedia
      !    buff='PEC media can only have index 0'
      !    if (sgg%Med(ii)%Is%PEC.or.sgg%Med(ii)%Is%Lumped) call STOPONERROR(layoutnumber,num_procs,buff)
      !    medioespecial =medioespecial .or. &
      !                   sgg%Med(ii)%Is%EDispersive   .or. &
      !                   sgg%Med(ii)%Is%multiport     .or. &
      !                   sgg%Med(ii)%Is%AnisMultiport .or. &
      !                   sgg%Med(ii)%Is%Anisotropic   .or. &
      !                   sgg%Med(ii)%Is%ThinSlot      .or. &
      !                   sgg%Med(ii)%Is%MDispersive
      !end do
      !if (.not.medioespecial) then
      !    do ii=1,sgg%NumMedia
      !        if ((SGG%Med(ii)%mur >1.001).or.(SGG%Med(ii)%mur <0.999).or. &
      !            (abs(SGG%Med(ii)%sigmam) >1.0e-3_RKIND0)) then
      !            if (.not. sgg%Med(ii)%Is%PML ) then
      !                sgg%thereAreMagneticMedia=.true.
      !            else
      !                sgg%thereArePMLMagneticMedia=.true.
      !            end if
      !        end if
      !    end do
      !else
      sgg%thereAreMagneticMedia=.true.
      sgg%thereArePMLMagneticMedia=.true.
      !end if
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      return

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! The normal per-cell stamping represents an embedded straight linel with
      ! one E edge and one H face. A terminal-to-terminal corner needs its
      ! outer H face. At every directed turn, the E edges around the local
      ! H-face L are derived from face-to-face adjacency.
      subroutine completeThinSlotTopology()
         integer(kind=4) :: slot

         do slot = 1, this%tSlots%n_tg
            call rejectThinSlotOnSheetPerimeter(slot)
            call completeThinSlotTerminalFaces(slot)
            call completeThinSlotTurns(slot)
            call completeThinSlotPerimeterTerminals(slot)
         end do
      end subroutine

      ! Only the components inside this rank's bounding box get a plane
      ! normal. The others keep the invalid value (-1): under MPI their media
      ! live on another rank and must not be read here.
      logical function hasThinSlotNormal(slot, component)
         integer(kind=4), intent(in) :: slot, component

         hasThinSlotNormal = thinSlotData(slot)%normal(component) > 0
      end function

      ! A thin slot embedded in a conductive sheet must not run along the
      ! sheet boundary. Legacy NFDE files describe sheets as many single-cell
      ! (!!!1PNT) entries, so the test is done on the assembled conductor in
      ! the media matrices instead of on the input region rectangles. The slot
      ! stamping writes its perpendicular E edges and its H face, but never its
      ! own parallel E line: if that line is conductive and the conductor only
      ! continues on one of its two sides, the slot lies on the sheet edge.
      subroutine rejectThinSlotOnSheetPerimeter(slot)
         integer(kind=4), intent(in) :: slot
         integer(kind=4) :: a
         integer(kind=INTEGERSIZEOFMEDIAMATRICES) :: ownMedium, minusMedium, plusMedium

         do a = 1, this%tSlots%Tg(slot)%n_tgc
            ! Surface-defined slots are validated by the embedded mesher, which
            ! already enforces the sheet-perimeter rule before export.
            if (isSurfaceThinSlot(this%tSlots%Tg(slot)%TgC(a))) cycle
            if (.not. hasThinSlotNormal(slot, a)) cycle
            if (.not. getThinSlotParallelLines(this%tSlots%Tg(slot)%TgC(a), &
                                               thinSlotData(slot)%normal(a), &
                                               ownMedium, minusMedium, plusMedium)) cycle
            if (.not. isThinSlotHostMedium(ownMedium)) cycle
            if (isThinSlotHostMedium(minusMedium) .neqv. isThinSlotHostMedium(plusMedium)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Thin Slot cannot run along the perimeter of its conductive sheet')
            end if
         end do
      end subroutine

      logical function getThinSlotParallelLines(component, normal, ownMedium, minusMedium, plusMedium)
         type(ThinSlotComp_t), intent(in) :: component
         integer(kind=4), intent(in) :: normal
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), intent(out) :: ownMedium, minusMedium, plusMedium
         integer(kind=4) :: i, j, k

         i = component%i
         j = component%j
         k = component%k
         ownMedium = -1
         minusMedium = -1
         plusMedium = -1
         getThinSlotParallelLines = .true.
         select case (abs(normal))
         case (IEX)
            select case (component%dir)
            case (IEY)
               if (inEyBounds(i, j, k)) ownMedium = media%sggMiEy(i, j, k)
               if (inEyBounds(i, j, k - 1)) minusMedium = media%sggMiEy(i, j, k - 1)
               if (inEyBounds(i, j, k + 1)) plusMedium = media%sggMiEy(i, j, k + 1)
            case (IEZ)
               if (inEzBounds(i, j, k)) ownMedium = media%sggMiEz(i, j, k)
               if (inEzBounds(i, j - 1, k)) minusMedium = media%sggMiEz(i, j - 1, k)
               if (inEzBounds(i, j + 1, k)) plusMedium = media%sggMiEz(i, j + 1, k)
            case default
               getThinSlotParallelLines = .false.
            end select
         case (IEY)
            select case (component%dir)
            case (IEX)
               if (inExBounds(i, j, k)) ownMedium = media%sggMiEx(i, j, k)
               if (inExBounds(i, j, k - 1)) minusMedium = media%sggMiEx(i, j, k - 1)
               if (inExBounds(i, j, k + 1)) plusMedium = media%sggMiEx(i, j, k + 1)
            case (IEZ)
               if (inEzBounds(i, j, k)) ownMedium = media%sggMiEz(i, j, k)
               if (inEzBounds(i - 1, j, k)) minusMedium = media%sggMiEz(i - 1, j, k)
               if (inEzBounds(i + 1, j, k)) plusMedium = media%sggMiEz(i + 1, j, k)
            case default
               getThinSlotParallelLines = .false.
            end select
         case (IEZ)
            select case (component%dir)
            case (IEX)
               if (inExBounds(i, j, k)) ownMedium = media%sggMiEx(i, j, k)
               if (inExBounds(i, j - 1, k)) minusMedium = media%sggMiEx(i, j - 1, k)
               if (inExBounds(i, j + 1, k)) plusMedium = media%sggMiEx(i, j + 1, k)
            case (IEY)
               if (inEyBounds(i, j, k)) ownMedium = media%sggMiEy(i, j, k)
               if (inEyBounds(i - 1, j, k)) minusMedium = media%sggMiEy(i - 1, j, k)
               if (inEyBounds(i + 1, j, k)) plusMedium = media%sggMiEy(i + 1, j, k)
            case default
               getThinSlotParallelLines = .false.
            end select
         case default
            getThinSlotParallelLines = .false.
         end select
      end function

      ! A medium can act as the conductive sheet (host) of a thin slot when it
      ! is PEC, another thin slot, a surface with non-zero electric
      ! conductivity, or a surface-impedance material (SGBC/MIBC). Bulk media
      ! only qualify when applied as a surface: a thin slot is a gap between
      ! surfaces, so conductive volumes are rejected.
      logical function isThinSlotHostMedium(medium)
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), intent(in) :: medium

         isThinSlotHostMedium = .false.
         if (medium < 0 .or. medium > sgg%NumMedia) return
         isThinSlotHostMedium = sgg%Med(medium)%Is%PEC .or. &
            sgg%Med(medium)%Is%ThinSlot .or. &
            sgg%Med(medium)%Is%SGBC .or. &
            sgg%Med(medium)%Is%Multiport .or. &
            sgg%Med(medium)%Is%AnisMultiport .or. &
            (sgg%Med(medium)%Is%Surface .and. sgg%Med(medium)%Sigma /= 0.0_RKIND)
      end function

      ! Two perpendicular linels of the same slot that meet at a vertex with no
      ! other incident linel form a simple turn. The completion is driven by the
      ! shared vertex and the H-face adjacency, not by the signed orientation
      ! kept by the parser, so every corner orientation gets the same treatment:
      ! the edges of the corner H face shared with a neighbouring slot face are
      ! the internal thin-slot E edges, and the remaining external edges are
      ! cleared to PEC.
      subroutine completeThinSlotTurns(slot)
         integer(kind=4), intent(in) :: slot
         integer(kind=4) :: firstIndex, secondIndex, vx, vy, vz
         type(ThinSlotComp_t) :: first, second

         do firstIndex = 1, this%tSlots%Tg(slot)%n_tgc - 1
            if (.not. hasThinSlotNormal(slot, firstIndex)) cycle
            first = this%tSlots%Tg(slot)%TgC(firstIndex)
            do secondIndex = firstIndex + 1, this%tSlots%Tg(slot)%n_tgc
               if (.not. hasThinSlotNormal(slot, secondIndex)) cycle
               if (abs(thinSlotData(slot)%normal(firstIndex)) /= &
                   abs(thinSlotData(slot)%normal(secondIndex))) cycle
               second = this%tSlots%Tg(slot)%TgC(secondIndex)
               if (first%dir == second%dir) cycle
               if (.not. componentsShareVertex(first, second, vx, vy, vz)) cycle
               if (thinSlotVertexDegree(slot, vx, vy, vz, thinSlotData(slot)%normal(firstIndex)) /= 2) cycle
               call reconcileThinSlotTurnFaces(slot, thinSlotData(slot)%normal(firstIndex), vx, vy, vz)
            end do
         end do
      end subroutine

      ! Returns the end point shared by two slot linels, comparing their end
      ! points as a set so the stored signed orientation does not matter.
      logical function componentsShareVertex(first, second, vx, vy, vz)
         type(ThinSlotComp_t), intent(in) :: first, second
         integer(kind=4), intent(out) :: vx, vy, vz
         integer(kind=4) :: fx, fy, fz, sx, sy, sz

         call componentTerminal(first, fx, fy, fz)
         call componentTerminal(second, sx, sy, sz)
         componentsShareVertex = .true.
         if (first%i == second%i .and. first%j == second%j .and. first%k == second%k) then
            vx = first%i; vy = first%j; vz = first%k
         else if (first%i == sx .and. first%j == sy .and. first%k == sz) then
            vx = first%i; vy = first%j; vz = first%k
         else if (fx == second%i .and. fy == second%j .and. fz == second%k) then
            vx = fx; vy = fy; vz = fz
         else if (fx == sx .and. fy == sy .and. fz == sz) then
            vx = fx; vy = fy; vz = fz
         else
            componentsShareVertex = .false.
         end if
      end function

      subroutine completeThinSlotTerminalFaces(slot)
         integer(kind=4), intent(in) :: slot
         integer(kind=4) :: a, b, ax, ay, az, bx, by, bz
         integer(kind=4) :: sourceMedium
         integer(kind=IKINDMTAG) :: sourceTag
         type(ThinSlotComp_t) :: first, second

         do a = 1, this%tSlots%Tg(slot)%n_tgc - 1
            if (.not. hasThinSlotNormal(slot, a)) cycle
            first = this%tSlots%Tg(slot)%TgC(a)
            call componentTerminal(first, ax, ay, az)
            do b = a + 1, this%tSlots%Tg(slot)%n_tgc
               if (.not. hasThinSlotNormal(slot, b)) cycle
               second = this%tSlots%Tg(slot)%TgC(b)
               if (abs(thinSlotData(slot)%normal(a)) /= abs(thinSlotData(slot)%normal(b)) .or. &
                   first%dir == second%dir) cycle
               call componentTerminal(second, bx, by, bz)
               if (ax /= bx .or. ay /= by .or. az /= bz) cycle
               if (.not. perpendicularSurfaceDirections(thinSlotData(slot)%normal(a), first%dir, second%dir)) cycle
               call getThinSlotMedium(first, thinSlotData(slot)%normal(a), sourceMedium, sourceTag)
               if (sourceMedium < 0) cycle

               select case (abs(thinSlotData(slot)%normal(a)))
               case (IEX)
                  call stampHx(ax, ay, az, sourceMedium, sourceTag)
               case (IEY)
                  call stampHy(ax, ay, az, sourceMedium, sourceTag)
               case (IEZ)
                  call stampHz(ax, ay, az, sourceMedium, sourceTag)
               end select
            end do
         end do
      end subroutine

      subroutine reconcileThinSlotTurnFaces(slot, normal, vx, vy, vz)
         integer(kind=4), intent(in) :: slot, normal, vx, vy, vz
         integer(kind=4) :: ii, jj, kk

         select case (abs(normal))
         case (IEX)
            do kk = vz - 1, vz + 1
               do jj = vy - 1, vy + 1
                  if (faceCellDistance(jj, vy) + faceCellDistance(kk, vz) > 1) cycle
                  call reconcileHxFaceEdges(slot, vx, jj, kk)
               end do
            end do
         case (IEY)
            do kk = vz - 1, vz + 1
               do ii = vx - 1, vx + 1
                  if (faceCellDistance(ii, vx) + faceCellDistance(kk, vz) > 1) cycle
                  call reconcileHyFaceEdges(slot, ii, vy, kk)
               end do
            end do
         case (IEZ)
            do jj = vy - 1, vy + 1
               do ii = vx - 1, vx + 1
                  if (faceCellDistance(ii, vx) + faceCellDistance(jj, vy) > 1) cycle
                  call reconcileHzFaceEdges(slot, ii, jj, vz)
               end do
            end do
         end select
      end subroutine

      integer(kind=4) function faceCellDistance(cellIndex, vertexIndex)
         integer(kind=4), intent(in) :: cellIndex, vertexIndex

         faceCellDistance = 0
         if (cellIndex > vertexIndex) faceCellDistance = cellIndex - vertexIndex
         if (cellIndex + 1 < vertexIndex) faceCellDistance = vertexIndex - cellIndex - 1
      end function

      subroutine reconcileHxFaceEdges(slot, ii, jj, kk)
         integer(kind=4), intent(in) :: slot, ii, jj, kk
         integer(kind=4) :: sourceMedium
         integer(kind=IKINDMTAG) :: sourceTag

         if (.not. isThinSlotFaceOfSlot(slot, IEX, ii, jj, kk)) return
         sourceMedium = media%sggMiHx(ii,jj,kk); sourceTag = tag_numbers%face%x(ii,jj,kk)
         if (isThinSlotFaceOfSlot(slot, IEX, ii, jj, kk - 1)) then
            call stampEy(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearEyThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEX, ii, jj, kk + 1)) then
            call stampEy(ii, jj, kk + 1, sourceMedium, sourceTag)
         else
            call clearEyThinSlot(ii, jj, kk + 1, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEX, ii, jj - 1, kk)) then
            call stampEz(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearEzThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEX, ii, jj + 1, kk)) then
            call stampEz(ii, jj + 1, kk, sourceMedium, sourceTag)
         else
            call clearEzThinSlot(ii, jj + 1, kk, slot)
         end if
      end subroutine

      subroutine reconcileHyFaceEdges(slot, ii, jj, kk)
         integer(kind=4), intent(in) :: slot, ii, jj, kk
         integer(kind=4) :: sourceMedium
         integer(kind=IKINDMTAG) :: sourceTag

         if (.not. isThinSlotFaceOfSlot(slot, IEY, ii, jj, kk)) return
         sourceMedium = media%sggMiHy(ii,jj,kk); sourceTag = tag_numbers%face%y(ii,jj,kk)
         if (isThinSlotFaceOfSlot(slot, IEY, ii, jj, kk - 1)) then
            call stampEx(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearExThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEY, ii, jj, kk + 1)) then
            call stampEx(ii, jj, kk + 1, sourceMedium, sourceTag)
         else
            call clearExThinSlot(ii, jj, kk + 1, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEY, ii - 1, jj, kk)) then
            call stampEz(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearEzThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEY, ii + 1, jj, kk)) then
            call stampEz(ii + 1, jj, kk, sourceMedium, sourceTag)
         else
            call clearEzThinSlot(ii + 1, jj, kk, slot)
         end if
      end subroutine

      subroutine reconcileHzFaceEdges(slot, ii, jj, kk)
         integer(kind=4), intent(in) :: slot, ii, jj, kk
         integer(kind=4) :: sourceMedium
         integer(kind=IKINDMTAG) :: sourceTag

         if (.not. isThinSlotFaceOfSlot(slot, IEZ, ii, jj, kk)) return
         sourceMedium = media%sggMiHz(ii,jj,kk); sourceTag = tag_numbers%face%z(ii,jj,kk)
         if (isThinSlotFaceOfSlot(slot, IEZ, ii, jj - 1, kk)) then
            call stampEx(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearExThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEZ, ii, jj + 1, kk)) then
            call stampEx(ii, jj + 1, kk, sourceMedium, sourceTag)
         else
            call clearExThinSlot(ii, jj + 1, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEZ, ii - 1, jj, kk)) then
            call stampEy(ii, jj, kk, sourceMedium, sourceTag)
         else
            call clearEyThinSlot(ii, jj, kk, slot)
         end if
         if (isThinSlotFaceOfSlot(slot, IEZ, ii + 1, jj, kk)) then
            call stampEy(ii + 1, jj, kk, sourceMedium, sourceTag)
         else
            call clearEyThinSlot(ii + 1, jj, kk, slot)
         end if
      end subroutine

      logical function perpendicularSurfaceDirections(normal, firstDirection, secondDirection)
         integer(kind=4), intent(in) :: normal, firstDirection, secondDirection

         perpendicularSurfaceDirections = firstDirection /= secondDirection .and. &
            firstDirection /= abs(normal) .and. secondDirection /= abs(normal)
      end function

      logical function isThinSlotEdgeOfSlot(slot, medium, edgeTag)
         integer(kind=4), intent(in) :: slot
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), intent(in) :: medium
         integer(kind=IKINDMTAG), intent(in) :: edgeTag
         integer(kind=4) :: a

         isThinSlotEdgeOfSlot = .false.
         if (medium < 0 .or. medium > sgg%NumMedia) return
         if (.not. sgg%Med(medium)%Is%ThinSlot) return
         do a = 1, this%tSlots%Tg(slot)%n_tgc
            if (edgeTag == 64 * searchtag(tagtype, this%tSlots%Tg(slot)%TgC(a)%tag)) then
               isThinSlotEdgeOfSlot = .true.
               return
            end if
         end do
      end function

      logical function isThinSlotFaceOfSlot(slot, normal, ii, jj, kk)
         integer(kind=4), intent(in) :: slot, normal, ii, jj, kk

         isThinSlotFaceOfSlot = .false.
         select case (abs(normal))
         case (IEX)
            if (.not. inHxBounds(ii,jj,kk)) return
            isThinSlotFaceOfSlot = isThinSlotEdgeOfSlot(slot, media%sggMiHx(ii,jj,kk), tag_numbers%face%x(ii,jj,kk))
         case (IEY)
            if (.not. inHyBounds(ii,jj,kk)) return
            isThinSlotFaceOfSlot = isThinSlotEdgeOfSlot(slot, media%sggMiHy(ii,jj,kk), tag_numbers%face%y(ii,jj,kk))
         case (IEZ)
            if (.not. inHzBounds(ii,jj,kk)) return
            isThinSlotFaceOfSlot = isThinSlotEdgeOfSlot(slot, media%sggMiHz(ii,jj,kk), tag_numbers%face%z(ii,jj,kk))
         end select
      end function

      ! A slot terminal lying on the boundary of its conductive sheet gets the
      ! transverse in-plane E edge stamped so the slot closes against the sheet
      ! border. The sheet can be PEC, a conductive surface or a
      ! surface-impedance material.
      subroutine completeThinSlotPerimeterTerminals(slot)
         integer(kind=4), intent(in) :: slot
         integer(kind=4) :: a, vx, vy, vz
         type(ThinSlotComp_t) :: component

         do a = 1, this%tSlots%Tg(slot)%n_tgc
            if (.not. hasThinSlotNormal(slot, a)) cycle
            component = this%tSlots%Tg(slot)%TgC(a)
            call componentTerminal(component, vx, vy, vz)
            if (thinSlotVertexDegree(slot, vx, vy, vz, thinSlotData(slot)%normal(a)) /= 1) cycle
            if (.not. terminalOnHostSheetPerimeter(thinSlotData(slot)%normal(a), vx, vy, vz)) cycle
            call stampThinSlotTerminalEdge(component, thinSlotData(slot)%normal(a), vx, vy, vz)
         end do
      end subroutine

      logical function terminalOnHostSheetPerimeter(normal, vx, vy, vz)
         integer(kind=4), intent(in) :: normal, vx, vy, vz
         integer(kind=4) :: i, j

         terminalOnHostSheetPerimeter = .true.
         do i = 1, this%pecregs%nSurfs
            if (vertexOnSurfacePerimeter(normal, vx, vy, vz, this%pecregs%Surfs(i))) return
         end do
         do i = 1, this%DielRegs%nsurfs
            if (this%DielRegs%surfs(i)%sigma == 0.0_RKIND) cycle
            do j = 1, this%DielRegs%surfs(i)%n_c2P
               if (vertexOnSurfacePerimeter(normal, vx, vy, vz, this%DielRegs%surfs(i)%c2P(j))) return
            end do
            do j = 1, this%DielRegs%surfs(i)%n_c1P
               if (vertexOnSurfacePerimeter(normal, vx, vy, vz, this%DielRegs%surfs(i)%c1P(j))) return
            end do
         end do
         do i = 1, this%LossyThinSurfs%length
            do j = 1, this%LossyThinSurfs%cs(i)%nc
               if (vertexOnSurfacePerimeter(normal, vx, vy, vz, this%LossyThinSurfs%cs(i)%c(j))) return
            end do
         end do
         terminalOnHostSheetPerimeter = .false.
      end function

      subroutine stampThinSlotTerminalEdge(component, normal, vx, vy, vz)
         type(ThinSlotComp_t), intent(in) :: component
         integer(kind=4), intent(in) :: normal, vx, vy, vz
         integer(kind=4) :: sourceMedium
         integer(kind=IKINDMTAG) :: sourceTag

         call getThinSlotMedium(component, normal, sourceMedium, sourceTag)
         if (sourceMedium < 0) return
         select case (abs(normal))
         case (IEX)
            if (component%dir == IEY) call stampEz(vx, vy, vz, sourceMedium, sourceTag)
            if (component%dir == IEZ) call stampEy(vx, vy, vz, sourceMedium, sourceTag)
         case (IEY)
            if (component%dir == IEX) call stampEz(vx, vy, vz, sourceMedium, sourceTag)
            if (component%dir == IEZ) call stampEx(vx, vy, vz, sourceMedium, sourceTag)
         case (IEZ)
            if (component%dir == IEX) call stampEy(vx, vy, vz, sourceMedium, sourceTag)
            if (component%dir == IEY) call stampEx(vx, vy, vz, sourceMedium, sourceTag)
         end select
      end subroutine

      subroutine componentTerminal(component, vx, vy, vz)
         type(ThinSlotComp_t), intent(in) :: component
         integer(kind=4), intent(out) :: vx, vy, vz

         vx = component%i; vy = component%j; vz = component%k
         select case (component%dir)
         case (IEX)
            vx = vx + 1
         case (IEY)
            vy = vy + 1
         case (IEZ)
            vz = vz + 1
         end select
      end subroutine

      integer(kind=4) function thinSlotVertexDegree(slot, vx, vy, vz, normal)
         integer(kind=4), intent(in) :: slot, vx, vy, vz, normal
         integer(kind=4) :: a, ex, ey, ez

         thinSlotVertexDegree = 0
         do a = 1, this%tSlots%Tg(slot)%n_tgc
            if (hasThinSlotNormal(slot, a)) then
               if (abs(thinSlotData(slot)%normal(a)) /= abs(normal)) cycle
            else
               ! A component outside this rank has no normal. If it touches
               ! the vertex and runs perpendicular to the normal, it lies in
               ! the same plane, so the degree matches the serial run.
               if (this%tSlots%Tg(slot)%TgC(a)%dir == abs(normal)) cycle
            end if
            if (this%tSlots%Tg(slot)%TgC(a)%i == vx .and. this%tSlots%Tg(slot)%TgC(a)%j == vy .and. &
               this%tSlots%Tg(slot)%TgC(a)%k == vz) thinSlotVertexDegree = thinSlotVertexDegree + 1
            call componentTerminal(this%tSlots%Tg(slot)%TgC(a), ex, ey, ez)
            if (ex == vx .and. ey == vy .and. ez == vz) thinSlotVertexDegree = thinSlotVertexDegree + 1
         end do
      end function

      logical function vertexOnSurfacePerimeter(normal, vx, vy, vz, surface)
         integer(kind=4), intent(in) :: normal, vx, vy, vz
         type(coords_t), intent(in) :: surface

         vertexOnSurfacePerimeter = .false.
         if (abs(normal) /= abs(surface%or)) return
         select case (abs(normal))
         case (IEX)
            vertexOnSurfacePerimeter = vx == min(surface%xi, surface%xe) .and. &
               vy >= min(surface%yi, surface%ye) .and. vy <= max(surface%yi, surface%ye) + 1 .and. &
               vz >= min(surface%zi, surface%ze) .and. vz <= max(surface%zi, surface%ze) + 1 .and. &
               (vy == min(surface%yi, surface%ye) .or. vy == max(surface%yi, surface%ye) + 1 .or. &
                vz == min(surface%zi, surface%ze) .or. vz == max(surface%zi, surface%ze) + 1)
         case (IEY)
            vertexOnSurfacePerimeter = vy == min(surface%yi, surface%ye) .and. &
               vx >= min(surface%xi, surface%xe) .and. vx <= max(surface%xi, surface%xe) + 1 .and. &
               vz >= min(surface%zi, surface%ze) .and. vz <= max(surface%zi, surface%ze) + 1 .and. &
               (vx == min(surface%xi, surface%xe) .or. vx == max(surface%xi, surface%xe) + 1 .or. &
                vz == min(surface%zi, surface%ze) .or. vz == max(surface%zi, surface%ze) + 1)
         case (IEZ)
            vertexOnSurfacePerimeter = vz == min(surface%zi, surface%ze) .and. &
               vx >= min(surface%xi, surface%xe) .and. vx <= max(surface%xi, surface%xe) + 1 .and. &
               vy >= min(surface%yi, surface%ye) .and. vy <= max(surface%yi, surface%ye) + 1 .and. &
               (vx == min(surface%xi, surface%xe) .or. vx == max(surface%xi, surface%xe) + 1 .or. &
                vy == min(surface%yi, surface%ye) .or. vy == max(surface%yi, surface%ye) + 1)
         end select
      end function

      subroutine getThinSlotMedium(component, normal, sourceMedium, sourceTag)
         type(ThinSlotComp_t), intent(in) :: component
         integer(kind=4), intent(in) :: normal
         integer(kind=4), intent(out) :: sourceMedium
         integer(kind=IKINDMTAG), intent(out) :: sourceTag
         integer(kind=4) :: i, j, k

         i = component%i
         j = component%j
         k = component%k
         sourceMedium = -1
         sourceTag = 0
         select case (abs(normal))
         case (IEX)
            if (component%dir == IEY .and. inEzBounds(i, j, k)) sourceMedium = media%sggMiEz(i, j, k)
            if (component%dir == IEZ .and. inEyBounds(i, j, k)) sourceMedium = media%sggMiEy(i, j, k)
         case (IEY)
            if (component%dir == IEX .and. inEzBounds(i, j, k)) sourceMedium = media%sggMiEz(i, j, k)
            if (component%dir == IEZ .and. inExBounds(i, j, k)) sourceMedium = media%sggMiEx(i, j, k)
         case (IEZ)
            if (component%dir == IEX .and. inEyBounds(i, j, k)) sourceMedium = media%sggMiEy(i, j, k)
            if (component%dir == IEY .and. inExBounds(i, j, k)) sourceMedium = media%sggMiEx(i, j, k)
         end select
         if (sourceMedium < 0 .or. sourceMedium > sgg%NumMedia) then
            sourceMedium = -1
         else if (.not. sgg%Med(sourceMedium)%Is%ThinSlot .or. .not. inMtagBounds(i, j, k)) then
            sourceMedium = -1
         else
            sourceTag = media%sggMtag(i, j, k)
         end if
      end subroutine

      subroutine stampEx(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inExBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiEx(ii,jj,kk))%Priority) then
            media%sggMiEx(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%edge%x(ii,jj,kk) = itag
         end if
      end subroutine
      subroutine clearExThinSlot(ii,jj,kk,slot)
         integer(kind=4), intent(in) :: ii,jj,kk,slot
         if (.not. inExBounds(ii,jj,kk)) return
         if (isThinSlotEdgeOfSlot(slot, media%sggMiEx(ii,jj,kk), tag_numbers%edge%x(ii,jj,kk))) then
            media%sggMiEx(ii,jj,kk) = 0; tag_numbers%edge%x(ii,jj,kk) = 0
         end if
      end subroutine
      subroutine stampEy(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inEyBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiEy(ii,jj,kk))%Priority) then
            media%sggMiEy(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%edge%y(ii,jj,kk) = itag
         end if
      end subroutine
      subroutine clearEyThinSlot(ii,jj,kk,slot)
         integer(kind=4), intent(in) :: ii,jj,kk,slot
         if (.not. inEyBounds(ii,jj,kk)) return
         if (isThinSlotEdgeOfSlot(slot, media%sggMiEy(ii,jj,kk), tag_numbers%edge%y(ii,jj,kk))) then
            media%sggMiEy(ii,jj,kk) = 0; tag_numbers%edge%y(ii,jj,kk) = 0
         end if
      end subroutine
      subroutine stampEz(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inEzBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiEz(ii,jj,kk))%Priority) then
            media%sggMiEz(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%edge%z(ii,jj,kk) = itag
         end if
      end subroutine
      subroutine clearEzThinSlot(ii,jj,kk,slot)
         integer(kind=4), intent(in) :: ii,jj,kk,slot
         if (.not. inEzBounds(ii,jj,kk)) return
         if (isThinSlotEdgeOfSlot(slot, media%sggMiEz(ii,jj,kk), tag_numbers%edge%z(ii,jj,kk))) then
            media%sggMiEz(ii,jj,kk) = 0; tag_numbers%edge%z(ii,jj,kk) = 0
         end if
      end subroutine
      subroutine stampHx(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inHxBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiHx(ii,jj,kk))%Priority) then
            media%sggMiHx(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%face%x(ii,jj,kk) = itag
         end if
      end subroutine
      subroutine stampHy(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inHyBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiHy(ii,jj,kk))%Priority) then
            media%sggMiHy(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%face%y(ii,jj,kk) = itag
         end if
      end subroutine
      subroutine stampHz(ii,jj,kk,imed,itag)
         integer(kind=4), intent(in) :: ii,jj,kk,imed
         integer(kind=IKINDMTAG), intent(in) :: itag
         if (.not. inHzBounds(ii,jj,kk)) return
         if (sgg%Med(imed)%Priority > sgg%Med(media%sggMiHz(ii,jj,kk))%Priority) then
            media%sggMiHz(ii,jj,kk) = imed; media%sggMtag(ii,jj,kk) = itag; tag_numbers%face%z(ii,jj,kk) = itag
         end if
      end subroutine

      logical function inExBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inExBounds = ii >= Alloc_iEx_XI .and. ii <= Alloc_iEx_XE .and. jj >= Alloc_iEx_YI .and. jj <= Alloc_iEx_YE .and. &
            kk >= Alloc_iEx_ZI .and. kk <= Alloc_iEx_ZE
      end function
      logical function inEyBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inEyBounds = ii >= Alloc_iEy_XI .and. ii <= Alloc_iEy_XE .and. jj >= Alloc_iEy_YI .and. jj <= Alloc_iEy_YE .and. &
            kk >= Alloc_iEy_ZI .and. kk <= Alloc_iEy_ZE
      end function
      logical function inEzBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inEzBounds = ii >= Alloc_iEz_XI .and. ii <= Alloc_iEz_XE .and. jj >= Alloc_iEz_YI .and. jj <= Alloc_iEz_YE .and. &
            kk >= Alloc_iEz_ZI .and. kk <= Alloc_iEz_ZE
      end function
      logical function inHxBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inHxBounds = ii >= Alloc_iHx_XI .and. ii <= Alloc_iHx_XE .and. jj >= Alloc_iHx_YI .and. jj <= Alloc_iHx_YE .and. &
            kk >= Alloc_iHx_ZI .and. kk <= Alloc_iHx_ZE
      end function
      logical function inHyBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inHyBounds = ii >= Alloc_iHy_XI .and. ii <= Alloc_iHy_XE .and. jj >= Alloc_iHy_YI .and. jj <= Alloc_iHy_YE .and. &
            kk >= Alloc_iHy_ZI .and. kk <= Alloc_iHy_ZE
      end function
      logical function inHzBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inHzBounds = ii >= Alloc_iHz_XI .and. ii <= Alloc_iHz_XE .and. jj >= Alloc_iHz_YI .and. jj <= Alloc_iHz_YE .and. &
            kk >= Alloc_iHz_ZI .and. kk <= Alloc_iHz_ZE
      end function
      logical function inMtagBounds(ii,jj,kk)
         integer(kind=4), intent(in) :: ii,jj,kk
         inMtagBounds = ii >= Alloc_iHx_XI .and. ii <= Alloc_iHx_XE .and. jj >= Alloc_iHy_YI .and. jj <= Alloc_iHy_YE .and. &
            kk >= Alloc_iHz_ZI .and. kk <= Alloc_iHz_ZE
      end function

      ! Conformal features carry global cell coordinates. Under MPI only the cells inside this
      ! rank's allocation may be written to the media matrices or kept for the time loop.
      logical function inMediaArray(array, cell)
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(in) :: array
         integer(kind=4), dimension(3), intent(in) :: cell
         inMediaArray = all(cell >= lbound(array)) .and. all(cell <= ubound(array))
      end function

      logical function edgeInMediaArray(media, direction, cell)
         type(media_matrices_t), intent(in) :: media
         integer(kind=4), intent(in) :: direction
         integer(kind=4), dimension(3), intent(in) :: cell
         select case (direction)
         case (E_X); edgeInMediaArray = inMediaArray(media%sggMiEx, cell)
         case (E_Y); edgeInMediaArray = inMediaArray(media%sggMiEy, cell)
         case (E_Z); edgeInMediaArray = inMediaArray(media%sggMiEz, cell)
         case default; edgeInMediaArray = .false.
         end select
      end function

      logical function faceInMediaArray(media, direction, cell)
         type(media_matrices_t), intent(in) :: media
         integer(kind=4), intent(in) :: direction
         integer(kind=4), dimension(3), intent(in) :: cell
         select case (direction)
         case (F_X); faceInMediaArray = inMediaArray(media%sggMiHx, cell)
         case (F_Y); faceInMediaArray = inMediaArray(media%sggMiHy, cell)
         case (F_Z); faceInMediaArray = inMediaArray(media%sggMiHz, cell)
         case default; faceInMediaArray = .false.
         end select
      end function

      logical function edgeInLocalAlloc(direction, cell)
         integer(kind=4), intent(in) :: direction
         integer(kind=4), dimension(3), intent(in) :: cell
         select case (direction)
         case (E_X); edgeInLocalAlloc = inExBounds(cell(1), cell(2), cell(3))
         case (E_Y); edgeInLocalAlloc = inEyBounds(cell(1), cell(2), cell(3))
         case (E_Z); edgeInLocalAlloc = inEzBounds(cell(1), cell(2), cell(3))
         case default; edgeInLocalAlloc = .false.
         end select
      end function

      logical function faceInLocalAlloc(direction, cell)
         integer(kind=4), intent(in) :: direction
         integer(kind=4), dimension(3), intent(in) :: cell
         select case (direction)
         case (F_X); faceInLocalAlloc = inHxBounds(cell(1), cell(2), cell(3))
         case (F_Y); faceInLocalAlloc = inHyBounds(cell(1), cell(2), cell(3))
         case (F_Z); faceInLocalAlloc = inHzBounds(cell(1), cell(2), cell(3))
         case default; faceInLocalAlloc = .false.
         end select
      end function

      function computeConformalTimeFactor(volumes, surfaces, sgbc_surfaces) result(res)
         type(ConformalMedia_t), dimension(:), allocatable, intent(in) :: volumes, surfaces, sgbc_surfaces
         real(kind=rkind) :: res
         integer :: i
         res = 1.0_RKIND
         do i = 1, ubound(volumes, 1)
            res = min(res, volumes(i)%time_step_scale_factor)
         end do
         do i = 1, ubound(surfaces, 1)
            res = min(res, surfaces(i)%time_step_scale_factor)
         end do
         do i = 1, ubound(sgbc_surfaces, 1)
            res = min(res, sgbc_surfaces(i)%time_step_scale_factor)
         end do
      end function computeConformalTimeFactor

      function changeTimeStepIfConformalNeeded(sgg_dt) result(res)
         real(kind=RKIND_TIME), intent(in) :: sgg_dt
         real(kind=RKIND_TIME) :: res, yee_dt, time_scale_factor
         time_scale_factor = computeConformalTimeFactor(conformal_volumes, conformal_surfaces, conformal_sgbc_surfaces)
         yee_dt = (1.0_RKIND/(cluz*sqrt(((1.0_RKIND / minval(sgg%DX))**2.0_RKIND) + &
                  ((1.0_RKIND / minval(sgg%DY))**2.0_RKIND) + &
                  ((1.0_RKIND / minval(sgg%DZ))**2.0_RKIND))))
         res = sgg_dt
         if (sgg_dt > yee_dt*time_scale_factor) then
            res = yee_dt*time_scale_factor
            write(buff,*) 'Conformal geometry requires a time step change: ', sgg_dt, ' -> ', res
            call log_msg(LOG_WARN, 'PREPROCESS', buff)
         end if
      end function changeTimeStepIfConformalNeeded

      subroutine getSGBCProfilesWithNullRatios(sgbc_new_media, conformal_sgbc_media)
         type(ConformalMedia_t), dimension(:), allocatable, intent(in) :: conformal_sgbc_media
         integer(kind=4), dimension(:), allocatable, intent(inout) :: sgbc_new_media
         integer(kind=4), dimension(:), allocatable :: countedProfiles
         integer :: i, j, k
         integer :: res
         allocate(countedProfiles(size(conformal_sgbc_media)), source = 0)
         do i = 1, ubound(conformal_sgbc_media,1)
            do j = 1, ubound(conformal_sgbc_media(i)%edge_media,1)
               if (eq_ratio(0.0, conformal_sgbc_media(i)%edge_media(j)%ratio, EDGE_RATIO_EQ_TOLERANCE)) then 
                  if (.not. profileHasBeenCounted(countedProfiles, conformal_sgbc_media(i)%sgbc_profile%material_id)) &
                     countedProfiles(i) = conformal_sgbc_media(i)%sgbc_profile%material_id
                  exit
               end if
            end do
         end do
         sgbc_new_media = pack(countedProfiles, countedProfiles /= 0)
      end subroutine
      
      logical function profileHasBeenCounted(profiles, p)
         integer(kind=4), dimension(:), allocatable, intent(in) :: profiles
         integer(kind=4), intent(in) :: p
         profileHasBeenCounted = (count(profiles == p) /= 0)
      end function

      subroutine getDifferentEdgeRatios(ratios, conformal_media)
         real(kind=rkind), dimension(:), allocatable, intent(inout) :: ratios
         type(ConformalMedia_t), dimension(:), allocatable, intent(in) :: conformal_media
         integer :: i, j, k
         real(kind=rkind), dimension(:), allocatable :: aux
         logical :: isNew
         if (.not. allocated(ratios)) allocate(ratios(0))
         do i = 1, ubound(conformal_media,1)
            do j = 1, ubound(conformal_media(i)%edge_media,1)

               isNew = .true.
               do k = 1, ubound(ratios,1)
                  if (eq_ratio(ratios(k), conformal_media(i)%edge_media(j)%ratio, EDGE_RATIO_EQ_TOLERANCE)) isNew = .false.
               end do
               if (isNew) then
                  block
                     if (ubound(ratios,1) == 0) then
                        deallocate(ratios)
                        allocate(ratios(1))
                        ratios(1) = conformal_media(i)%edge_media(j)%ratio
                     else
                        if (allocated(aux)) deallocate(aux)
                        allocate(aux(ubound(ratios,1) + 1))
                        aux(1:ubound(ratios,1)) = ratios
                        aux(ubound(ratios,1) + 1) = conformal_media(i)%edge_media(j)%ratio
                        deallocate(ratios)
                        allocate(ratios(ubound(aux,1)))
                        ratios = aux
                     end if
                  end block
               end if
            end do
         end do
      end subroutine getDifferentEdgeRatios
      subroutine getDifferentFaceRatios(ratios, conformal_media)
         real(kind=rkind), dimension(:), allocatable, intent(inout) :: ratios
         type(ConformalMedia_t), dimension(:), allocatable, intent(in) :: conformal_media
         integer :: i, j, k
         real(kind=rkind), dimension(:), allocatable :: aux
         logical :: isNew
         if (.not. allocated(ratios)) allocate(ratios(0))
         do i = 1, ubound(conformal_media,1)
            do j = 1, ubound(conformal_media(i)%face_media,1)

               isNew = .true.
               do k = 1, ubound(ratios,1)
                  if (eq_ratio(ratios(k), conformal_media(i)%face_media(j)%ratio, FACE_RATIO_EQ_TOLERANCE)) isNew = .false.
               end do
               if (isNew) then
                  block
                     if (ubound(ratios,1) == 0) then
                        deallocate(ratios)
                        allocate(ratios(1))
                        ratios(1) = conformal_media(i)%face_media(j)%ratio
                     else
                        if (allocated(aux)) deallocate(aux)
                        allocate(aux(ubound(ratios,1) + 1))
                        aux(1:ubound(ratios,1)) = ratios
                        aux(ubound(ratios,1) + 1) = conformal_media(i)%face_media(j)%ratio
                        deallocate(ratios)
                        allocate(ratios(ubound(aux,1)))
                        ratios = aux
                     end if
                  end block
               end if
            end do
         end do
      end subroutine getDifferentFaceRatios

      subroutine processConformalVolume(volume, side_map)
         ! Stamps and fills one conformal PEC volume on temporary arrays spanning the whole
         ! element, so that the ray-tracing fill sees the same media as a serial run even when
         ! the volume crosses an MPI cut. Only the cells changed by the volume are copied back
         ! into this rank's media matrices and tag lists.
         type(ConformalMedia_t), intent(in) :: volume
         type(side_tris_map_t), intent(in) :: side_map
         type(XYZlimit_t) :: span
         type(media_matrices_t) :: vol, seed
         type(taglist_t) :: vol_tags
         integer(kind=4) :: owned_zi, owned_ze
         integer(kind=8) :: span_cells

         span = conformalVolumeSpan(volume)
         if (span%XI > span%XE .or. span%YI > span%YE .or. span%ZI > span%ZE) return

         span_cells = int(span%XE - span%XI + 1, 8) * int(span%YE - span%YI + 1, 8) * int(span%ZE - span%ZI + 1, 8)
         call check_memory_budget(span_cells * (12_8 * int(INTEGERSIZEOFMEDIAMATRICES, 8) + 7_8 * int(IKINDMTAG, 8)), &
                                  'before conformal volume filling')

         ! Each z plane is seeded by exactly one rank: the one whose sweep owns it.
         owned_zi = -huge(0_4)
         owned_ze = huge(0_4)
         if (num_procs > 1) then
            if (layoutnumber > 0) owned_zi = sgg%Sweep(IHX)%ZI
            if (layoutnumber < num_procs - 1) owned_ze = sgg%Sweep(IHX)%ZE
         end if

         call allocateSpanMedia(vol, span)
         call seedSpanMedia(vol%sggMiEx, media%sggMiEx, owned_zi, owned_ze)
         call seedSpanMedia(vol%sggMiEy, media%sggMiEy, owned_zi, owned_ze)
         call seedSpanMedia(vol%sggMiEz, media%sggMiEz, owned_zi, owned_ze)
         call seedSpanMedia(vol%sggMiHx, media%sggMiHx, owned_zi, owned_ze)
         call seedSpanMedia(vol%sggMiHy, media%sggMiHy, owned_zi, owned_ze)
         call seedSpanMedia(vol%sggMiHz, media%sggMiHz, owned_zi, owned_ze)
#ifdef CompileWithMPI
         ! Priority checks and the ray-tracing parity depend on media seeded by other ranks.
         if (num_procs > 1) then
            call gatherSpanMedia(vol%sggMiEx)
            call gatherSpanMedia(vol%sggMiEy)
            call gatherSpanMedia(vol%sggMiEz)
            call gatherSpanMedia(vol%sggMiHx)
            call gatherSpanMedia(vol%sggMiHy)
            call gatherSpanMedia(vol%sggMiHz)
         end if
#endif
         call finishSpanSeed(vol%sggMiEx)
         call finishSpanSeed(vol%sggMiEy)
         call finishSpanSeed(vol%sggMiEz)
         call finishSpanSeed(vol%sggMiHx)
         call finishSpanSeed(vol%sggMiHy)
         call finishSpanSeed(vol%sggMiHz)
         vol%sggMtag = TAG_UNSET
         call allocateSpanTags(vol_tags, span)
         seed = vol

         call addConformalMedia(sgg, vol, volume, edge_ratios, face_ratios, contamedia, side_map, isVolume)
         numertag = searchtag(tagtype, volume%tag)
         call CreateConformalPECVolume (layoutnumber, vol%sggMtag, vol_tags, numertag, vol%sggMiEx, vol%sggMiEy, vol%sggMiEz, &
            & vol%sggMiHx, vol%sggMiHy, vol%sggMiHz, &
            & span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, &
            & span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, &
            & span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, span%XI, span%XE, span%YI, span%YE, span%ZI, span%ZE, &
            & sgg%Med, sgg%NumMedia, volume%bbox, 0)

         call copyChangedMedia(media%sggMiEx, vol%sggMiEx, seed%sggMiEx)
         call copyChangedMedia(media%sggMiEy, vol%sggMiEy, seed%sggMiEy)
         call copyChangedMedia(media%sggMiEz, vol%sggMiEz, seed%sggMiEz)
         call copyChangedMedia(media%sggMiHx, vol%sggMiHx, seed%sggMiHx)
         call copyChangedMedia(media%sggMiHy, vol%sggMiHy, seed%sggMiHy)
         call copyChangedMedia(media%sggMiHz, vol%sggMiHz, seed%sggMiHz)
         call copyWrittenTags(media%sggMtag, vol%sggMtag)
         call copyWrittenTags(tag_numbers%edge%x, vol_tags%edge%x)
         call copyWrittenTags(tag_numbers%edge%y, vol_tags%edge%y)
         call copyWrittenTags(tag_numbers%edge%z, vol_tags%edge%z)
         call copyWrittenTags(tag_numbers%face%x, vol_tags%face%x)
         call copyWrittenTags(tag_numbers%face%y, vol_tags%face%y)
         call copyWrittenTags(tag_numbers%face%z, vol_tags%face%z)
      end subroutine processConformalVolume

      subroutine allocateSpanMedia(span_media, span)
         type(media_matrices_t), intent(inout) :: span_media
         type(XYZlimit_t), intent(in) :: span
         allocate(span_media%sggMiEx(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMiEy(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMiEz(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMiHx(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMiHy(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMiHz(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
         allocate(span_media%sggMtag(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE))
      end subroutine allocateSpanMedia

      subroutine allocateSpanTags(span_tags, span)
         type(taglist_t), intent(inout) :: span_tags
         type(XYZlimit_t), intent(in) :: span
         allocate(span_tags%edge%x(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
         allocate(span_tags%edge%y(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
         allocate(span_tags%edge%z(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
         allocate(span_tags%face%x(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
         allocate(span_tags%face%y(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
         allocate(span_tags%face%z(span%XI:span%XE, span%YI:span%YE, span%ZI:span%ZE), source=TAG_UNSET)
      end subroutine allocateSpanTags

      subroutine seedSpanMedia(span_media, local_media, owned_zi, owned_ze)
         ! Copies the z planes this rank owns; every other cell keeps UNSEEDED_MEDIUM.
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(inout) :: span_media
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(in) :: local_media
         integer(kind=4), intent(in) :: owned_zi, owned_ze
         integer(kind=4), dimension(3) :: lo, hi
         span_media = UNSEEDED_MEDIUM
         lo = max(lbound(span_media), lbound(local_media))
         hi = min(ubound(span_media), ubound(local_media))
         lo(3) = max(lo(3), owned_zi)
         hi(3) = min(hi(3), owned_ze)
         if (any(lo > hi)) return
         span_media(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)) = local_media(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3))
      end subroutine seedSpanMedia

#ifdef CompileWithMPI
      subroutine gatherSpanMedia(span_media)
         ! Every span cell is seeded by at most one rank; the others hold UNSEEDED_MEDIUM (-1),
         ! which never wins a maximum against a valid medium index.
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(inout) :: span_media
         integer(kind=4) :: ierr
         call MPI_AllReduce(MPI_IN_PLACE, span_media, int(size(span_media), 4), INTEGERSIZE, MPI_MAX, SUBCOMM_MPI, ierr)
         if (ierr /= MPI_SUCCESS) call log_msg(LOG_FATAL, 'PREPROCESS', 'Unable to gather media for a conformal volume')
      end subroutine gatherSpanMedia
#endif

      subroutine finishSpanSeed(span_media)
         ! Cells outside the global domain are read by the fill stencils as background medium.
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(inout) :: span_media
         where (span_media == UNSEEDED_MEDIUM) span_media = 1
      end subroutine finishSpanSeed

      subroutine copyChangedMedia(local_media, span_media, seed_media)
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(inout) :: local_media
         integer(kind=INTEGERSIZEOFMEDIAMATRICES), dimension(:,:,:), allocatable, intent(in) :: span_media, seed_media
         integer(kind=4), dimension(3) :: lo, hi
         integer(kind=4) :: i, j, k
         lo = max(lbound(local_media), lbound(span_media))
         hi = min(ubound(local_media), ubound(span_media))
         do k = lo(3), hi(3)
            do j = lo(2), hi(2)
               do i = lo(1), hi(1)
                  if (span_media(i,j,k) /= seed_media(i,j,k)) local_media(i,j,k) = span_media(i,j,k)
               end do
            end do
         end do
      end subroutine copyChangedMedia

      subroutine copyWrittenTags(local_tags, span_tags)
         integer(kind=IKINDMTAG), dimension(:,:,:), allocatable, intent(inout) :: local_tags
         integer(kind=IKINDMTAG), dimension(:,:,:), allocatable, intent(in) :: span_tags
         integer(kind=4), dimension(3) :: lo, hi
         integer(kind=4) :: i, j, k
         lo = max(lbound(local_tags), lbound(span_tags))
         hi = min(ubound(local_tags), ubound(span_tags))
         do k = lo(3), hi(3)
            do j = lo(2), hi(2)
               do i = lo(1), hi(1)
                  if (span_tags(i,j,k) /= TAG_UNSET) local_tags(i,j,k) = span_tags(i,j,k)
               end do
            end do
         end do
      end subroutine copyWrittenTags

      subroutine addConformalMedia(sgg, media, conformal_media, edge_ratios, face_ratios, contamedia, side_map, type, &
                                   is_sgbc, profile_index, sbgc_new_media)
         type(SGGFDTDINFO_t), intent(inout) :: sgg
         type(media_matrices_t), intent(inout) :: media
         type(ConformalMedia_t), intent(in) :: conformal_media
         real(kind=rkind), dimension(:), allocatable, intent(in) :: edge_ratios, face_ratios
         real(kind=rkind), dimension(:), allocatable :: edge_ratios_no_zero, face_ratios_no_zero
         integer(kind=4), intent(in) :: contamedia
         integer(kind=4) :: num_media
         type(side_tris_map_t), intent(in) :: side_map
         integer(kind=4), intent(in) :: type
         logical, optional, intent(in) :: is_sgbc
         integer(kind=4), optional, intent(in) :: profile_index
         integer(kind=4), dimension(:), allocatable, intent(in), optional :: sbgc_new_media
         integer :: i, j
         logical :: sgbc_behavior
         integer(kind=4) :: sgbc_profile_index
         integer(kind=4), dimension(:), allocatable :: sgbc_media
         sgbc_behavior = .false.
         if (present(is_sgbc)) sgbc_behavior = is_sgbc
         sgbc_profile_index = 0
         if (present(profile_index)) sgbc_profile_index = profile_index
         if (present(sbgc_new_media)) then 
            sgbc_media = sbgc_new_media
         else 
            allocate(sgbc_media(0))
         end if

         if (findloc(edge_ratios, 0.0, 1) /= 0) then
            allocate(edge_ratios_no_zero(ubound(edge_ratios,1) - 1))
            k = 0
            do j = 1, ubound(edge_ratios,1)
               if (edge_ratios(j) /= 0) then
                  k = k + 1
                  edge_ratios_no_zero(k) = edge_ratios(j)
               end if
            end do
         else
            edge_ratios_no_zero = edge_ratios
         end if

         if (findloc(face_ratios, 0.0, 1) /= 0) then
            allocate(face_ratios_no_zero(ubound(face_ratios,1) - 1))
            k = 0
            do j = 1, ubound(face_ratios,1)
               if (face_ratios(j) /= 0) then
                  k = k + 1
                  face_ratios_no_zero(k) = face_ratios(j)
               end if
            end do
         else
            face_ratios_no_zero = face_ratios
         end if
         num_media = contamedia
         call addConformalEdgeMedia(sgg, media, conformal_media, num_media, edge_ratios_no_zero, type, sgbc_behavior, sgbc_profile_index, sgbc_media)
         num_media = contamedia + size(edge_ratios_no_zero,1) + size(sgbc_media)
         call addConformalFaceMedia(sgg, media, conformal_media, num_media, face_ratios_no_zero, type, &
                                    sgbc_behavior, sgbc_profile_index)
         if (type == isVolume) then
            call addUndetectedBorderFaces(sgg, media, conformal_media, num_media, edge_ratios_no_zero, side_map)
         end if
      end subroutine

      subroutine addConformalFaceMedia(sgg, media, conformal_media, num_media, face_ratios, type, is_sgbc, profile_index)
         type(SGGFDTDINFO_t), intent(INOUT) :: sgg
         type(media_matrices_t), intent(inout) :: media
         type(ConformalMedia_t), intent(in) :: conformal_media
         integer(kind=4), intent(in) :: num_media
         real(kind=rkind), dimension(:), allocatable, intent(in) :: face_ratios

         integer(kind=4) :: face_media
         integer(kind=4) :: cell(3)
         integer(kind=4) :: previous_faces
         type(face_t), dimension(:), allocatable :: combined_faces
         logical, dimension(:), allocatable :: accept_face
         integer(kind=4), intent(in) :: type
         logical, intent(in) :: is_sgbc
         integer(kind=4), intent(in) :: profile_index
         integer :: j, k, accepted_faces, next_face, existing_face_media
         integer(kind=4) :: direction
         do j = 1, conformal_media%n_faces_media
            ! A zero-ratio group aliases medium zero in the legacy conformal
            ! mapper.  It is an unsupported one-sided/grid-aligned SGBC case,
            ! already reported by buildSGBCSurfaceMedia, and must never alter
            ! the global PEC medium metadata.
            if (is_sgbc .and. conformal_media%face_media(j)%ratio == 0.0_RKIND) cycle
            if (conformal_media%face_media(j)%ratio /= 0) then
               face_media = num_media + minloc(abs(face_ratios - conformal_media%face_media(j)%ratio), 1)
               sgg%Med(face_media)%Is%ConformalPEC = .not. is_sgbc
               sgg%Med(face_media)%Is%ConformalSGBC = is_sgbc
               sgg%Med(face_media)%Is%Needed = .TRUE.
               if (type == isVolume) sgg%Med(face_media)%Is%Volume = .TRUE.
               if (type == isSurface) sgg%Med(face_media)%Is%Surface = .TRUE.
               if (is_sgbc) then
                  sgg%Med(face_media)%Priority = prior_CS
               else
                  sgg%Med(face_media)%Priority = prior_PEC
               end if
               sgg%Med(face_media)%Epr = this%mats%mats(1)%eps / Eps0
               if (is_sgbc) then
                  sgg%Med(face_media)%Sigma = this%mats%mats(1)%sigma
               else
                  sgg%Med(face_media)%Sigma = 1.0e29_RKIND
               end if
               sgg%Med(face_media)%Mur = conformal_media%face_media(j)%ratio * this%mats%mats(1)%mu / Mu0
               sgg%Med(face_media)%SigmaM = this%mats%mats(1)%sigmam
            else
               face_media = 0
            end if
            previous_faces = 0
            if (allocated(sgg%Med(face_media)%ConformalFace)) previous_faces = ubound(sgg%Med(face_media)%ConformalFace, 1)
            allocate(accept_face(conformal_media%face_media(j)%size))
            accept_face = .false.
            accepted_faces = 0
            block
               type(fhash_tbl_t) :: seen_faces
               integer(kind=4) :: face_key(4)
               integer :: l, stat

               call seen_faces%allocate(max(127, previous_faces + conformal_media%face_media(j)%size))
               do l = 1, previous_faces
                  face_key = [sgg%Med(face_media)%ConformalFace(l)%cell, sgg%Med(face_media)%ConformalFace(l)%direction]
                  call seen_faces%set(fhash_key(face_key), 1)
               end do
               do k = 1, conformal_media%face_media(j)%size
                  cell(:) = conformal_media%face_media(j)%faces(k)%cell(:)
                  direction = conformal_media%face_media(j)%faces(k)%direction
                  if (.not. faceInMediaArray(media, direction, cell)) cycle
                  if (.not. faceInLocalAlloc(direction, cell)) cycle
                  select case(direction)
                  case(F_X); existing_face_media = media%sggMiHx(cell(1), cell(2), cell(3))
                  case(F_Y); existing_face_media = media%sggMiHy(cell(1), cell(2), cell(3))
                  case(F_Z); existing_face_media = media%sggMiHz(cell(1), cell(2), cell(3))
                  end select
                  if (sgg%Med(existing_face_media)%Priority > sgg%Med(face_media)%Priority) cycle
                  face_key = [cell, direction]
                  call seen_faces%check_key(fhash_key(face_key), stat)
                  if (stat == 0) cycle
                  call seen_faces%set(fhash_key(face_key), 1)
                  accept_face(k) = .true.
                  accepted_faces = accepted_faces + 1
               end do
            end block
            allocate(combined_faces(previous_faces + accepted_faces))
            if (previous_faces > 0) combined_faces(1:previous_faces) = sgg%Med(face_media)%ConformalFace
            next_face = previous_faces
            do k = 1, conformal_media%face_media(j)%size
               cell(:) = conformal_media%face_media(j)%faces(k)%cell(:)
               direction = conformal_media%face_media(j)%faces(k)%direction
               if (.not. faceInMediaArray(media, direction, cell)) cycle
               select case(direction)
               case(F_X); existing_face_media = media%sggMiHx(cell(1), cell(2), cell(3))
               case(F_Y); existing_face_media = media%sggMiHy(cell(1), cell(2), cell(3))
               case(F_Z); existing_face_media = media%sggMiHz(cell(1), cell(2), cell(3))
               end select
               ! Preserve a previously mapped higher-priority medium.  In the
               ! normal priority configuration this makes PEC win at a
               ! PEC/SGBC junction and, importantly, avoids creating an SGBC
               ! state that is not connected to the selected Yee face.
               if (sgg%Med(existing_face_media)%Priority > sgg%Med(face_media)%Priority) cycle
               ! if (cell(1) < bbox%xi) bbox%xi = cell(1)
               ! if (cell(1) > bbox%xe) bbox%xe = cell(1)
               ! if (cell(2) < bbox%yi) bbox%yi = cell(2)
               ! if (cell(2) > bbox%ye) bbox%ye = cell(2)
               ! if (cell(3) < bbox%zi) bbox%zi = cell(3)
               ! if (cell(3) > bbox%ze) bbox%ze = cell(3)

               select case(conformal_media%face_media(j)%faces(k)%direction)
               case(F_X)
                  media%sggMiHx(cell(1), cell(2), cell(3)) = face_media
               case(F_Y)
                  media%sggMiHy(cell(1), cell(2), cell(3)) = face_media
               case(F_Z)
                  media%sggMiHz(cell(1), cell(2), cell(3)) = face_media
               end select
               if (.not. accept_face(k)) cycle
               next_face = next_face+1
               combined_faces(next_face) = conformal_media%face_media(j)%faces(k)
               if (is_sgbc) then 
                  combined_faces(next_face)%sgbc_profile_index = profile_index
               end if
            end do
            deallocate(accept_face)
            call move_alloc(combined_faces, sgg%Med(face_media)%ConformalFace)
         end do
      end subroutine



      function getEdgeNormalFromTriangles(triangles) result(res)
         type(triangle_t), dimension(:), allocatable :: triangles
         real, dimension(3) :: res
         integer :: i
         res(:) = 0.0
         do i = 1, ubound(triangles, 1)
            res = res + triangles(i)%getNormal()
         end do
         res = res/ubound(triangles,1)
      end function

      subroutine addConformalEdgeMedia(sgg, media, conformal_media, num_media, edge_ratios, type, is_sgbc, profile_index, sgbc_media)
         type(SGGFDTDINFO_t), intent(INOUT) :: sgg
         type(media_matrices_t), intent(inout) :: media
         type(ConformalMedia_t), intent(in) :: conformal_media
         integer(kind=4), intent(in) :: num_media

         real(kind=rkind), dimension(:), allocatable, intent(in) :: edge_ratios
         integer(kind=4) :: edge_media
         integer(kind=4) :: cell(3)
         integer(kind=4) :: previous_edges
         type(edge_t), dimension(:), allocatable :: combined_edges
         logical, dimension(:), allocatable :: accept_edge
         integer(kind=4), intent(in) :: type
         logical, intent(in) :: is_sgbc
         integer(kind=4), intent(in) :: profile_index
         integer(kind=4), dimension(:), allocatable, intent(in) :: sgbc_media
         integer(kind=4) :: sgbc_layers
         integer :: j, k, n, existing_edge_media, accepted_edges, next_edge
         integer(kind=4) :: direction
         real, dimension(3) :: normal

         ! SGBC sheets are penetrable and therefore do not own Yee electric
         ! edges.  In particular, processing a zero retained-edge ratio here
         ! would mutate medium zero (PEC), even though no SGBC edge mapping is
         ! required by the coupled face formulation.
         ! if (is_sgbc) return

         do j = 1, conformal_media%n_edges_media
            if (conformal_media%edge_media(j)%ratio /= 0) then
            ! if (conformal_media%edge_media(j)%ratio /= 0 .or. conformal_media%edge_media(j)%is_two_sided) then
               edge_media = num_media + minloc(abs(edge_ratios - conformal_media%edge_media(j)%ratio),1)
               sgg%Med(edge_media)%Is%ConformalPEC = .not. is_sgbc
               sgg%Med(edge_media)%Is%ConformalSGBC = is_sgbc
               sgg%Med(edge_media)%Is%Needed = .TRUE.
               if (type == isVolume) sgg%Med(edge_media)%Is%Volume = .TRUE.
               if (type == isSurface) sgg%Med(edge_media)%Is%Surface = .TRUE.
               if (is_sgbc) then
                  sgg%Med(edge_media)%Priority = prior_CS
               else
                  sgg%Med(edge_media)%Priority = prior_PEC
               end if
               sgg%Med(edge_media)%Epr = (this%mats%mats(1)%eps / conformal_media%edge_media(j)%ratio ) / Eps0
               if (is_sgbc) then
                  sgg%Med(edge_media)%Sigma = this%mats%mats(1)%sigma
               else
                  sgg%Med(edge_media)%Sigma = 1.0e29_RKIND
               end if
               sgg%Med(edge_media)%Mur = this%mats%mats(1)%mu / Mu0
               sgg%Med(edge_media)%SigmaM = this%mats%mats(1)%sigmam
            else
               if (is_sgbc) then 
                  edge_media = num_media + size(edge_ratios) + findloc(sgbc_media, conformal_media%sgbc_profile%material_id, 1)
                  sgg%Med(edge_media)%Is%ConformalPEC = .false.
                  sgg%Med(edge_media)%Is%ConformalSGBC = .false.
                  sgg%Med(edge_media)%Is%SGBC = .true.
                  sgg%Med(edge_media)%Is%Needed = .true.
                  sgg%Med(edge_media)%Is%Lossy = .true.
                  sgg%Med(contamedia)%Is%dielectric = .false.

                  if (type == isVolume) sgg%Med(edge_media)%Is%Volume = .TRUE.
                  if (type == isSurface) sgg%Med(edge_media)%Is%Surface = .TRUE.

                  sgg%Med(edge_media)%Priority = prior_CS

                  sgbc_layers = conformal_media%sgbc_profile%num_layers
                  allocate(sgg%Med(edge_media)%multiport(1))
                  allocate(sgg%Med(edge_media)%Multiport(1)%epr(1:sgbc_layers), &
                           sgg%Med(edge_media)%Multiport(1)%mur(1:sgbc_layers), &
                           sgg%Med(edge_media)%Multiport(1)%sigma(1:sgbc_layers), &
                           sgg%Med(edge_media)%Multiport(1)%sigmam(1:sgbc_layers), &
                           sgg%Med(edge_media)%Multiport(1)%width(1:sgbc_layers))
                  sgg%Med(edge_media)%Multiport(1)%numLayers = sgbc_layers
                  sgg%Med(edge_media)%Multiport(1)%Multiportdir = ISlant
                  do n = 1, sgbc_layers
                     ! something for layer inversion depending on direction?
                     sgg%Med(edge_media)%Multiport(1)%epr(n)    = conformal_media%sgbc_profile%eps(n)/Eps0
                     sgg%Med(edge_media)%Multiport(1)%mur(n)    = conformal_media%sgbc_profile%mu(n)/mu0
                     sgg%Med(edge_media)%Multiport(1)%sigma(n)  = conformal_media%sgbc_profile%Sigma(n)
                     sgg%Med(edge_media)%Multiport(1)%sigmam(n) = abs(conformal_media%sgbc_profile%Sigmam(n))
                     sgg%Med(edge_media)%Multiport(1)%width(n)  = conformal_media%sgbc_profile%thickness(n)
                  end do
                  sgg%Med(edge_media)%Priority = prior_CS
                  sgg%Med(edge_media)%Epr =  conformal_media%sgbc_profile%eps(1)/Eps0
                  sgg%Med(edge_media)%Mur = conformal_media%sgbc_profile%mu(1)/mu0
                  sgg%Med(edge_media)%Sigma = conformal_media%sgbc_profile%Sigma(1)
                  sgg%Med(edge_media)%SigmaM = abs(conformal_media%sgbc_profile%Sigmam(1))
               else
                  edge_media = 0
               end if
            end if
            previous_edges = 0
            if (allocated(sgg%Med(edge_media)%ConformalEdge)) previous_edges = ubound(sgg%Med(edge_media)%ConformalEdge, 1)
            allocate(accept_edge(conformal_media%edge_media(j)%size))
            accepted_edges = 0
            block
               type(fhash_tbl_t) :: seen_edges
               integer(kind=4) :: edge_key(4)
               integer :: l, stat

               call seen_edges%allocate(max(127, previous_edges + conformal_media%edge_media(j)%size))
               do l = 1, previous_edges
                  edge_key = [sgg%Med(edge_media)%ConformalEdge(l)%cell, sgg%Med(edge_media)%ConformalEdge(l)%direction]
                  call seen_edges%set(fhash_key(edge_key), 1)
               end do
               do k = 1, conformal_media%edge_media(j)%size
                  cell(:) = conformal_media%edge_media(j)%edges(k)%cell(:)
                  direction = conformal_media%edge_media(j)%edges(k)%direction
                  accept_edge(k) = edgeInMediaArray(media, direction, cell) .and. edgeInLocalAlloc(direction, cell)
                  if (accept_edge(k) .and. is_sgbc) then
                     select case (direction)
                     case (E_X); existing_edge_media = media%sggMiEx(cell(1), cell(2), cell(3))
                     case (E_Y); existing_edge_media = media%sggMiEy(cell(1), cell(2), cell(3))
                     case (E_Z); existing_edge_media = media%sggMiEz(cell(1), cell(2), cell(3))
                     case default; existing_edge_media = 0
                     end select
                     ! An SGBC sheet only claims an edge that no higher-priority medium owns.
                     accept_edge(k) = sgg%Med(existing_edge_media)%Priority <= prior_CS
                     ! A strip of the sheet still closes the split of a conformal PEC
                     ! edge it covers, otherwise the junction stays open.
                     if (.not. accept_edge(k) .and. sgg%Med(existing_edge_media)%Is%ConformalPEC) then
                        if (allocated(sgg%Med(existing_edge_media)%ConformalEdge)) &
                           call closeSplitEdgesUnderStrip(sgg%Med(existing_edge_media)%ConformalEdge, &
                                                          conformal_media%edge_media(j)%edges(k))
                     end if
                  end if
                  if (accept_edge(k)) then
                     edge_key = [cell, direction]
                     call seen_edges%check_key(fhash_key(edge_key), stat)
                     accept_edge(k) = stat /= 0
                     if (accept_edge(k)) then
                        call seen_edges%set(fhash_key(edge_key), 1)
                        accepted_edges = accepted_edges + 1
                     end if
                  end if
               end do
            end block
            allocate(combined_edges(previous_edges + accepted_edges))
            if (previous_edges > 0) combined_edges(1:previous_edges) = sgg%Med(edge_media)%ConformalEdge
            next_edge = previous_edges
            do k = 1, conformal_media%edge_media(j)%size
               if (.not. accept_edge(k)) cycle
               cell(:) = conformal_media%edge_media(j)%edges(k)%cell(:)
               direction = conformal_media%edge_media(j)%edges(k)%direction
               if (.not. edgeInMediaArray(media, direction, cell)) cycle

               select case(conformal_media%edge_media(j)%edges(k)%direction)
               case(E_X)
                  media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
               case(E_Y)
                  media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
               case(E_Z)
                  media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
               end select
               if (.not. edgeInLocalAlloc(direction, cell)) cycle
               next_edge = next_edge + 1
               combined_edges(next_edge) = conformal_media%edge_media(j)%edges(k)
            end do
            deallocate(accept_edge)
            call move_alloc(combined_edges, sgg%Med(edge_media)%ConformalEdge)
         end do
      end subroutine

      subroutine filterAcceptedEdges()


      end subroutine

      subroutine addUndetectedBorderFaces(sgg, media, conformal_media, num_media, edge_ratios, side_map)
         type(SGGFDTDINFO_t), intent(inout) :: sgg
         type(media_matrices_t), intent(inout) :: media
         type(ConformalMedia_t), intent(in) :: conformal_media
         integer(kind=4), intent(in) :: num_media

         real(kind=rkind), dimension(:), allocatable, intent(in) :: edge_ratios
         integer(kind=4) :: edge_media
         integer(kind=4) :: cell(3)
         type(side_tris_map_t), intent(in) :: side_map
         type(triangle_t), dimension(:), allocatable :: tris
         integer(kind=4), dimension(4) :: key
         integer :: j, k
         real, dimension(3) :: normal

         do j = 1, conformal_media%n_edges_media
            if (conformal_media%edge_media(j)%ratio == 0) then
               edge_media = 0
               do k = 1, conformal_media%edge_media(j)%size
                  cell(:) = conformal_media%edge_media(j)%edges(k)%cell(:)
                  key(1:3) = cell

                  select case(conformal_media%edge_media(j)%edges(k)%direction)
                  case(E_X)
                     key(4) = E_X
                     if (side_map%hasKey(key)) then
                        tris = side_map%getTrianglesFromSide(key)
                        normal = getEdgeNormalFromTriangles(tris)
                        if (normal(2) < 0 .and. .not. sgg%med(media%sggMiHz(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHz(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2)+1, cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1)+1, cell(2), cell(3)) = edge_media
                        else if (normal(2) > 0 .and. .not. sgg%med(media%sggMiHz(cell(1), cell(2)-1, cell(3)))%is%conformalPEC) then
                           media%sggMiHz(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEy(cell(1)+1, cell(2)-1, cell(3)) = edge_media
                        end if

                        if (normal(3) < 0 .and. .not. sgg%med(media%sggMiHy(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)+1) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1)+1, cell(2), cell(3)) = edge_media

                        else if (normal(3) > 0 .and. .not. sgg%med(media%sggMiHy(cell(1), cell(2), cell(3)-1))%is%conformalPEC) then
                           media%sggMiHy(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEz(cell(1)+1, cell(2), cell(3)-1) = edge_media

                        end if
                     end if
                  case(E_Y)
                     key(4) = E_Y
                     if (edge_media == 0 .and. side_map%hasKey(key)) then
                        tris = side_map%getTrianglesFromSide(key)
                        normal = getEdgeNormalFromTriangles(tris)
                        if (normal(3) < 0 .and. .not. sgg%med(media%sggMiHx(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)+1) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1), cell(2)+1, cell(3)) = edge_media
                        else if (normal(3) > 0 .and. .not. sgg%med(media%sggMiHx(cell(1), cell(2), cell(3)-1))%is%conformalPEC) then
                           media%sggMiHx(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)-1) = edge_media
                           media%sggMiEz(cell(1), cell(2)+1, cell(3)-1) = edge_media
                        end if

                        if (normal(1) < 0 .and. .not. sgg%med(media%sggMiHz(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHz(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2)+1, cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1)+1, cell(2), cell(3)) = edge_media
                        else if (normal(1) > 0 .and. .not. sgg%med(media%sggMiHz(cell(1)-1, cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHz(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1)-1, cell(2)+1, cell(3)) = edge_media
                           media%sggMiEy(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)) = edge_media
                        end if
                     end if
                  case(E_Z)
                     key(4) = E_Z
                     if (edge_media == 0 .and. side_map%hasKey(key)) then
                        tris = side_map%getTrianglesFromSide(key)
                        normal = getEdgeNormalFromTriangles(tris)
                        if (normal(2) < 0 .and. .not. sgg%med(media%sggMiHx(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3))   = edge_media
                           media%sggMiEy(cell(1), cell(2), cell(3)+1) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3))   = edge_media
                           media%sggMiEz(cell(1), cell(2)+1, cell(3)) = edge_media
                        else if (normal(2) > 0 .and. .not. sgg%med(media%sggMiHx(cell(1), cell(2)-1, cell(3)))%is%conformalPEC) then
                           media%sggMiHx(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEy(cell(1), cell(2)-1, cell(3)+1) = edge_media
                           media%sggMiEz(cell(1), cell(2)-1, cell(3)) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
                        end if
                        if (normal(1) < 0 .and. .not. sgg%med(media%sggMiHy(cell(1), cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHy(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1), cell(2), cell(3)+1) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1)+1, cell(2), cell(3)) = edge_media
                        else if (normal(1) > 0 .and. .not. sgg%med(media%sggMiHy(cell(1)-1, cell(2), cell(3)))%is%conformalPEC) then
                           media%sggMiHy(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEx(cell(1)-1, cell(2), cell(3)+1) = edge_media
                           media%sggMiEz(cell(1)-1, cell(2), cell(3)) = edge_media
                           media%sggMiEz(cell(1), cell(2), cell(3)) = edge_media
                        end if
                     end if
                  end select
               end do
            end if
         end do
      end subroutine

      subroutine read_TIMEFRECTRANSFsourcefiles(simu_devia)
         logical :: simu_devia
         real(kind=RKIND) :: deviafactor_Multiplier,unillo,timePrev
         if (simu_devia) then
            deviafactor_Multiplier=1.0_RKIND !fix of 160619. I handle illumination or not with the simu_devia variable, so that the devia_ files are post-processed correctly !deprecate deviafactor_Multiplier someday
         else
            deviafactor_Multiplier=1.0_RKIND
         end if
!!!! SOURCES IN WIRES
         maxSourceValue=0.0_RKIND
         minSpaceStep=min(min(minval(sgg%dx),minval(sgg%dy)),minval(sgg%dz))
         do i = 1, sgg%NumMedia
            if (sgg%Med(i)%Is%ThinWire) then
               if (sgg%Med(i)%wire(1)%VsourceExists) then
                  do CONTAVOLT=1,sgg%Med(i)%wire(1)%NUMVOLTAGESOURCES
                     errnofile = .FALSE.
                     inquire(file=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NAME)), EXIST=errnofile)
                     if (.NOT. errnofile) then
                        buff=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%name))//' DOES NOT EXIST'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     if (.not. file_has_samples(trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NAME)), 2)) then
                        buff=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     open(15, file=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NAME)),action='read')
                     read (15,*) time1, field1
                     read (15,*) time2, field2
                     sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%deltaSamples = time2 - time1
                     nsurfs = 3
                     !problems with multivac
                     ! while (.not.eof(15))
                     do
                        read (15,*, end=77) time1, field1
                        if (field1/minspacestep > maxSourceValue) maxSourceValue=field1/minspacestep
                        nsurfs = nsurfs + 1
                     end do
77                   continue
                     close (15)
                     numus = nsurfs - 2
                     sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NumSamples = numus
                    allocate(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%Samples(0:numus))
                     open(15, file=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NAME)),action='read')
                     do k = 0, numus
                        timePrev=time1
                        read (15,*) time1, sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%Samples(k)
                        sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%Samples(k) = sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%Samples(k) * &
                        & sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%Multiplier * &
                           deviafactor_Multiplier
                        !!avoid non-uniform sampling
                        if ((k>1).and.(k<numus-1)) then
                           unillo=(time1-timePrev)/sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%deltaSamples
                           if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                              if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                                 buff=trim(adjustl(sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                                 if (.not.ignoresamplingerrors) then
                                    close(15)
                                    call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                                 end if
                              end if
                           end if
                        end if
                     end do
                     close (15)
                     sgg%Med(i)%wire(1)%VSource(CONTAVOLT)%sourceFile%NumSamples = numus
                  end do
               end if
            end if
            if (sgg%Med(i)%Is%ThinWire) then
               if (sgg%Med(i)%wire(1)%IsourceExists) then
                  do CONTACURR=1,sgg%Med(i)%wire(1)%NUMCURRENTSOURCES
                     errnofile = .FALSE.
                     inquire(file=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NAME)), EXIST=errnofile)
                     if (.NOT. errnofile) then
                        buff=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%name))//' DOES NOT EXIST'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     if (.not. file_has_samples(trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NAME)), 2)) then
                        buff=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     open(15, file=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NAME)),action='read')
                     read (15,*) time1, field1
                     read (15,*) time2, field2
                     sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%deltaSamples = time2 - time1
                     nsurfs = 3
                     !problems with multivac
                     ! while (.not.eof(15))
                     do
                        read (15,*, end=79) time1, field1
                        if (field1/minspacestep**2.0_RKIND > maxSourceValue) maxSourceValue=field1/minspacestep**2.0_RKIND !I have no feeling here, but these sources are not used !!? rethink
                        nsurfs = nsurfs + 1
                     end do
79                   continue
                     close (15)
                     numus = nsurfs - 2
                     sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NumSamples = numus
                    allocate(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%Samples(0:numus))
                     open(15, file=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NAME)),action='read')
                     do k = 0, numus
                        timePrev=time1
                        read (15,*) time1, sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%Samples(k)
                        sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%Samples(k) = sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%Samples(k) * &
                        & sgg%Med(i)%wire(1)%ISource(CONTACURR)%Multiplier * &
                           deviafactor_Multiplier
                        !!avoid non-uniform sampling
                        if ((k>1).and.(k<numus-1)) then
                           unillo=(time1-timePrev)/sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%deltaSamples
                           if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                              if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                                 buff=trim(adjustl(sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                                 if (.not.ignoresamplingerrors) then
                                    close(15)
                                    call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                                 end if
                              end if
                           end if
                        end if
                        !!
                     end do
                     close (15)
                     sgg%Med(i)%wire(1)%ISource(CONTACURR)%sourceFile%NumSamples = numus
                  end do
               end if
            end if
            !
            if (sgg%Med(i)%Is%SlantedWire) then
               do j = 1,sgg%Med(i)%SlantedWire(1)%numNodes
                  if (sgg%Med(i)%SlantedWire(1)%nodes(j)%VsourceExists) then
                     errnofile = .FALSE.
                     inquire(file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NAME)), EXIST=errnofile)
                     if (.NOT. errnofile) then
                        buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%name))//' DOES NOT EXIST'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     if (.not. file_has_samples(trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NAME)), 2)) then
                        buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     open(15, file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NAME)),action='read')
                     read (15,*) time1, field1
                     read (15,*) time2, field2
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%deltaSamples = time2 - time1
                     nsurfs = 3
                     !problems with multivac
                     ! while (.not.eof(15))
                     do
                        read (15,*, end=179) time1, field1
                        if (field1/minspacestep > maxSourceValue) maxSourceValue=field1/minspacestep
                        nsurfs = nsurfs + 1
                     end do
179                  continue
                     close (15)
                     numus = nsurfs - 2
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NumSamples = numus
                    allocate(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%Samples(0:numus))
                     open(15, file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NAME)),action='read')
                     do k = 0, numus
                        timePrev=time1
                        read (15,*) time1, sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%Samples(k)
                        sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%Samples(k) = sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%Samples(k) * &
                           sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%Multiplier * &
                           deviafactor_Multiplier
                        !!avoid non-uniform sampling
                        if ((k>1).and.(k<numus-1)) then
                           unillo=(time1-timePrev)/sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%deltaSamples
                           if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                              if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                                 buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                                 if (.not.ignoresamplingerrors) then
                                    close(15)
                                    call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                                 end if
                              end if
                           end if
                        end if
                        !!
                     end do
                     close (15)
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Vsource%sourceFile%NumSamples = numus
                  end if
                  if (sgg%Med(i)%SlantedWire(1)%nodes(j)%IsourceExists) then
                     errnofile = .FALSE.
                     inquire(file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NAME)), EXIST=errnofile)
                     if (.NOT. errnofile) then
                        buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%name))//' DOES NOT EXIST'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     if (.not. file_has_samples(trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NAME)), 2)) then
                        buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
                        call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                     end if
                     open(15, file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NAME)),action='read')
                     read (15,*) time1, field1
                     read (15,*) time2, field2
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%deltaSamples = time2 - time1
                     nsurfs = 3
                     !problems with multivac
                     ! while (.not.eof(15))
                     do
                        read (15,*, end=279) time1, field1
                        if (field1/minspacestep**2.0_RKIND > maxSourceValue) maxSourceValue=field1/minspacestep**2.0_RKIND !I have no feeling here, but these sources are not used !!? rethink
                        nsurfs = nsurfs + 1
                     end do
279                  continue
                     close (15)
                     numus = nsurfs - 2
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NumSamples = numus
                    allocate(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%Samples(0:numus))
                     open(15, file=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NAME)),action='read')
                     do k = 0, numus
                        timePrev=time1
                        read (15,*) time1, sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%Samples(k)
                        sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%Samples(k) = sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%Samples(k) * &
                           sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%Multiplier * &
                           deviafactor_Multiplier
                        !!avoid non-uniform sampling
                        if ((k>1).and.(k<numus-1)) then
                           unillo=(time1-timePrev)/sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%deltaSamples
                           if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                              if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                                 buff=trim(adjustl(sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                                 if (.not.ignoresamplingerrors) then
                                    close(15)
                                    call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                                 end if
                              end if
                           end if
                        end if
                        !!
                     end do
                     close (15)
                     sgg%Med(i)%SlantedWire(1)%nodes(j)%Isource%sourceFile%NumSamples = numus
                  end if
               end do
            end if
         end do
         !nodal sources
         do j = 1, sgg%NumNodalSources
            !Read the time evolution file
            !
            if (.not.sgg%NodalSource(j)%IsInitialValue) then
               errnofile = .FALSE.
               inquire(file=trim(adjustl(sgg%NodalSource(j)%sourceFile%NAME)), EXIST=errnofile)
               if (.NOT. errnofile) then
                  buff=trim(adjustl(sgg%NodalSource(j)%sourceFile%name))//' DOES NOT EXIST'
                  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               if (.not. file_has_samples(trim(adjustl(sgg%NodalSource(j)%sourceFile%NAME)), 2)) then
                  buff=trim(adjustl(sgg%NodalSource(j)%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
                  call log_msg(LOG_FATAL, 'PREPROCESS', buff)
               end if
               open(15, file=trim(adjustl(sgg%NodalSource(j)%sourceFile%NAME)),action='read')
               read (15,*) time1, field1
               read (15,*) time2, field2
               sgg%NodalSource(j)%sourceFile%deltaSamples = time2 - time1
               nsurfs = 3
               do
                  read (15,*, end=78) time1, field1
                  if (sgg%NodalSource(j)%isElec) then
                     if (field1 > maxSourceValue) maxSourceValue=field1
                  else
                     if (field1*zvac > maxSourceValue) maxSourceValue=field1*zvac
                  end if
                  nsurfs = nsurfs + 1
               end do
78             continue
               close (15)
               numus = nsurfs - 2
              allocate(sgg%NodalSource(j)%sourceFile%Samples(0:numus))
               open(15, file=trim(adjustl(sgg%NodalSource(j)%sourceFile%NAME)),action='read')
               do k = 0, numus
                  timePrev=time1
                  read (15,*) time1, sgg%NodalSource(j)%sourceFile%Samples(k)
                  sgg%NodalSource(j)%sourceFile%Samples(k) = sgg%NodalSource(j)%sourceFile%Samples(k) * deviafactor_Multiplier
                  !!avoid non-uniform sampling
                  if ((k>1).and.(k<numus-1)) then
                     unillo=(time1-timePrev)/sgg%NodalSource(j)%sourceFile%deltaSamples
                     if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                        if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                           buff=trim(adjustl(sgg%NodalSource(j)%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                           if (.not.ignoresamplingerrors) then
                              close(15)
                              call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                           end if
                        end if
                     end if
                  end if
                  !!
               end do
               close (15)
               sgg%NodalSource(j)%sourceFile%NumSamples = numus
            else !it is an initialvalue that does not need a file. initialize trivially
               numus = 0
               sgg%NodalSource(j)%sourceFile%deltaSamples = 1.0_RKIND !must be non-null
              allocate(sgg%NodalSource(j)%sourceFile%Samples(0:numus))
               do k = 0, numus
                  sgg%NodalSource(j)%sourceFile%Samples(k) = 1.0_RKIND * deviafactor_Multiplier
               end do
               sgg%NodalSource(j)%sourceFile%NumSamples = numus
            end if
         end do
         !Plane wave sources
         do j = 1, sgg%NumPlaneWaves
            !Read the time evolution file
            !
            errnofile = .FALSE.
            inquire(file=trim(adjustl(sgg%PlaneWave(j)%sourceFile%NAME)), EXIST=errnofile)
            if (.NOT. errnofile) then
               buff=trim(adjustl(sgg%PlaneWave(j)%sourceFile%name))//' DOES NOT EXIST'
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
            if (.not. file_has_samples(trim(adjustl(sgg%PlaneWave(j)%sourceFile%NAME)), 2)) then
               buff=trim(adjustl(sgg%PlaneWave(j)%sourceFile%name))//' IS EMPTY OR CONTAINS FEWER THAN TWO SAMPLES'
               call log_msg(LOG_FATAL, 'PREPROCESS', buff)
            end if
            open(15, file=trim(adjustl(sgg%PlaneWave(j)%sourceFile%NAME)),action='read')
            read (15,*) time1, field1
            read (15,*) time2, field2
            sgg%PlaneWave(j)%sourceFile%deltaSamples = time2 - time1
            nsurfs = 3
            do
               read (15,*, end=98) time1, field1
               if (field1 > maxSourceValue) maxSourceValue=field1
               nsurfs = nsurfs + 1
            end do
98          continue
            close (15)
            numus = nsurfs - 2
           allocate(sgg%PlaneWave(j)%sourceFile%Samples(0:numus))
            open(15, file=trim(adjustl(sgg%PlaneWave(j)%sourceFile%NAME)),action='read')
            do k = 0, numus
               timePrev=time1
               read (15,*) time1, sgg%PlaneWave(j)%sourceFile%Samples(k)
               sgg%PlaneWave(j)%sourceFile%Samples(k) = sgg%PlaneWave(j)%sourceFile%Samples(k) * deviafactor_Multiplier
               !!avoid non-uniform sampling
               if ((k>1).and.(k<numus-1)) then
                  unillo=(time1-timePrev)/sgg%PlaneWave(j)%sourceFile%deltaSamples
                  if ((unillo<0.9).or.(unillo>1.0_RKIND/0.9)) then
                     if (2.0_RKIND*(time1-timePrev)/(time1+timePrev)>1e-6_RKIND) then !at very high times I ignore the rounding
                        buff=trim(adjustl(sgg%PlaneWave(j)%sourceFile%NAME))//' not uniformly sampled. Relaunch with -ignoresamplingerrors to ignore it.'
                        if (.not.ignoresamplingerrors) then
                           close(15)
                           call log_msg(LOG_FATAL, 'PREPROCESS', buff)
                        end if
                     end if
                  end if
               end if
               !!
            end do
            close (15)
            sgg%PlaneWave(j)%sourceFile%NumSamples = numus
         end do
         return
      end subroutine read_TIMEFRECTRANSFsourcefiles

!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!


      subroutine asignawiredisper(disp, file)
         type(WireDispersiveParams_t), intent(inout) :: disp
         character(len=BUFSIZE), intent(in) :: file

         integer(kind=4) :: i, numPoles
         real(kind=RKIND) :: valreal, valimag

         open (1712, file=file, action='READ')
         read (1712, *) numPoles

         disp%NumPoles = numPoles
        allocate(disp%res(1:numPoles))
        allocate(disp%p  (1:numPoles))
         do i = 1, numPoles
            read (1712, *) valreal, valimag
            disp%res(i) = CMPLX(valreal, valimag, CKIND)
         end do
         do i = 1, numPoles
            read (1712, *) valreal, valimag
            disp%p(i) = CMPLX(valreal, valimag, CKIND)
         end do
         read (1712, *) valreal, valimag
         disp%d = CMPLX(valreal, valimag, CKIND)
         read (1712, *) valreal, valimag
         disp%e = CMPLX(valreal, valimag, CKIND)

         return
      end subroutine asignawiredisper

      subroutine asignadisper(fdgeom)
         type(FreqDepenMaterial_t), pointer :: fdgeom

         if (fdgeom%l+fdgeom%LM /=0) then
            BUFF='SECOND ORDER DISPERSIVE MEDIA UNSUPPORTED. TRANSLATE THEM TO FIRST ORDER ()'
            call log_msg(LOG_ERROR, 'PREPROCESS', buff)
         end if
         !
        allocate(sgg%Med(contamedia)%EDispersive(1))
        allocate(sgg%Med(contamedia)%MDispersive(1))
         sgg%Med(contamedia)%Priority = prior_FDB
         sgg%Med(contamedia)%Epr = fdgeom%eps11 / Eps0
         sgg%Med(contamedia)%Sigma = fdgeom%Sigma11
         sgg%Med(contamedia)%Mur = fdgeom%mu11 / Mu0
         sgg%Med(contamedia)%SigmaM = fdgeom%SigmaM11
         !electric dispersion
         sgg%Med(contamedia)%Edispersive(1)%eps11=       fdgeom%eps11
         sgg%Med(contamedia)%Edispersive(1)%eps12=       fdgeom%eps12
         sgg%Med(contamedia)%Edispersive(1)%eps13=       fdgeom%eps13
         sgg%Med(contamedia)%Edispersive(1)%eps22=       fdgeom%eps22
         sgg%Med(contamedia)%Edispersive(1)%eps23=       fdgeom%eps23
         sgg%Med(contamedia)%Edispersive(1)%eps33=       fdgeom%eps33

         sgg%Med(contamedia)%Edispersive(1)%mu11=       fdgeom%MU11
         sgg%Med(contamedia)%Edispersive(1)%mu12=       fdgeom%MU12
         sgg%Med(contamedia)%Edispersive(1)%mu13=       fdgeom%MU13
         sgg%Med(contamedia)%Edispersive(1)%mu22=       fdgeom%MU22
         sgg%Med(contamedia)%Edispersive(1)%mu23=       fdgeom%MU23
         sgg%Med(contamedia)%Edispersive(1)%mu33=       fdgeom%MU33

         sgg%Med(contamedia)%EDispersive(1)%SIGMA11=  fdgeom%SIGMA11
         sgg%Med(contamedia)%EDispersive(1)%SIGMA12=  fdgeom%SIGMA12
         sgg%Med(contamedia)%EDispersive(1)%SIGMA13=  fdgeom%SIGMA13
         sgg%Med(contamedia)%EDispersive(1)%SIGMA22=  fdgeom%SIGMA22
         sgg%Med(contamedia)%EDispersive(1)%SIGMA23=  fdgeom%SIGMA23
         sgg%Med(contamedia)%EDispersive(1)%SIGMA33=  fdgeom%SIGMA33

         sgg%Med(contamedia)%EDispersive(1)%SIGMAM11=fdgeom%SIGMAM11
         sgg%Med(contamedia)%EDispersive(1)%SIGMAM12=fdgeom%SIGMAM12
         sgg%Med(contamedia)%EDispersive(1)%SIGMAM13=fdgeom%SIGMAM13
         sgg%Med(contamedia)%EDispersive(1)%SIGMAM22=fdgeom%SIGMAM22
         sgg%Med(contamedia)%EDispersive(1)%SIGMAM23=fdgeom%SIGMAM23
         sgg%Med(contamedia)%EDispersive(1)%SIGMAM33=fdgeom%SIGMAM33

         sgg%Med(contamedia)%Mdispersive(1)%eps11=        sgg%Med(contamedia)%Edispersive(1)%eps11
         sgg%Med(contamedia)%Mdispersive(1)%eps12=        sgg%Med(contamedia)%Edispersive(1)%eps12
         sgg%Med(contamedia)%Mdispersive(1)%eps13=        sgg%Med(contamedia)%Edispersive(1)%eps13
         sgg%Med(contamedia)%Mdispersive(1)%eps22=        sgg%Med(contamedia)%Edispersive(1)%eps22
         sgg%Med(contamedia)%Mdispersive(1)%eps23=        sgg%Med(contamedia)%Edispersive(1)%eps23
         sgg%Med(contamedia)%Mdispersive(1)%eps33=        sgg%Med(contamedia)%Edispersive(1)%eps33

         sgg%Med(contamedia)%Mdispersive(1)%mu11=        sgg%Med(contamedia)%Edispersive(1)%mu11
         sgg%Med(contamedia)%Mdispersive(1)%mu12=        sgg%Med(contamedia)%Edispersive(1)%mu12
         sgg%Med(contamedia)%Mdispersive(1)%mu13=        sgg%Med(contamedia)%Edispersive(1)%mu13
         sgg%Med(contamedia)%Mdispersive(1)%mu22=        sgg%Med(contamedia)%Edispersive(1)%mu22
         sgg%Med(contamedia)%Mdispersive(1)%mu23=        sgg%Med(contamedia)%Edispersive(1)%mu23
         sgg%Med(contamedia)%Mdispersive(1)%mu33=        sgg%Med(contamedia)%Edispersive(1)%mu33

         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA11=    sgg%Med(contamedia)%EDispersive(1)%SIGMA11
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA12=    sgg%Med(contamedia)%EDispersive(1)%SIGMA12
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA13=    sgg%Med(contamedia)%EDispersive(1)%SIGMA13
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA22=    sgg%Med(contamedia)%EDispersive(1)%SIGMA22
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA23=    sgg%Med(contamedia)%EDispersive(1)%SIGMA23
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMA33=    sgg%Med(contamedia)%EDispersive(1)%SIGMA33

         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM11=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM11
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM12=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM12
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM13=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM13
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM22=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM22
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM23=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM23
         sgg%Med(contamedia)%MDISPERSIVE(1)%SIGMAM33=  sgg%Med(contamedia)%EDispersive(1)%SIGMAM33
         !
         !only the first-order ones. The second-order ones do not come into play
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes11 = fdgeom%k11  !+ fdgeom%l
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes12 = fdgeom%k12
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes13 = fdgeom%k13
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes22 = fdgeom%k22
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes23 = fdgeom%k23
         sgg%Med(contamedia)%EDispersive(1)%NumPolRes33 = fdgeom%k33
         !magnetic
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes11 = fdgeom%KM11 ! + fdgeom%LM
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes12 = fdgeom%KM12
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes13 = fdgeom%KM13
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes22 = fdgeom%KM22
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes23 = fdgeom%KM23
         sgg%Med(contamedia)%MDispersive(1)%NumPolRes33 = fdgeom%KM33
         !
         if (sgg%Med(contamedia)%EDispersive(1)%NumPolRes11 /= 0) then
            sgg%Med(contamedia)%Is%EDispersive = .TRUE.
            sgg%Med(contamedia)%Is%EDispersiveANIS = .FALSE.
            sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.
         end if
         if (sgg%Med(contamedia)%EDispersive(1)%NumPolRes12+sgg%Med(contamedia)%EDispersive(1)%NumPolRes13+ &
            sgg%Med(contamedia)%EDispersive(1)%NumPolRes22+sgg%Med(contamedia)%EDispersive(1)%NumPolRes23+ &
            sgg%Med(contamedia)%EDispersive(1)%NumPolRes33 /= 0) then
            sgg%Med(contamedia)%Is%EDispersive = .TRUE.
            sgg%Med(contamedia)%Is%EDispersiveAnis = .TRUE.
            call log_msg(LOG_FATAL, 'PREPROCESS', 'anisotropic dispersive unsupported')
            sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.
         end if
         if (sgg%Med(contamedia)%MDispersive(1)%NumPolRes11 /= 0) then
            sgg%Med(contamedia)%Is%MDispersive = .TRUE.
            sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.
         end if
         if (sgg%Med(contamedia)%MDISPERSIVE(1)%NumPolRes12+sgg%Med(contamedia)%MDISPERSIVE(1)%NumPolRes13+ &
            sgg%Med(contamedia)%MDISPERSIVE(1)%NumPolRes22+sgg%Med(contamedia)%MDISPERSIVE(1)%NumPolRes23+ &
            sgg%Med(contamedia)%MDISPERSIVE(1)%NumPolRes33 /= 0) then
            sgg%Med(contamedia)%Is%MDISPERSIVE = .TRUE.
            sgg%Med(contamedia)%Is%MDISPERSIVEAnis = .TRUE.
            call log_msg(LOG_FATAL, 'PREPROCESS', 'anisotropic dispersive unsupported')
            sgg%Med(contamedia)%Is%DIELECTRIC = .FALSE.
         end if
         !!!!
        allocate(sgg%Med(contamedia)%EDispersive(1)%C11(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes11), &
         &          sgg%Med(contamedia)%EDispersive(1)%a11(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes11))
        allocate(sgg%Med(contamedia)%EDispersive(1)%C12(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes12), &
         &          sgg%Med(contamedia)%EDispersive(1)%a12(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes12))
        allocate(sgg%Med(contamedia)%EDispersive(1)%C13(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes13), &
         &          sgg%Med(contamedia)%EDispersive(1)%a13(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes13))
        allocate(sgg%Med(contamedia)%EDispersive(1)%C22(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes22), &
         &          sgg%Med(contamedia)%EDispersive(1)%a22(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes22))
        allocate(sgg%Med(contamedia)%EDispersive(1)%C23(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes23), &
         &          sgg%Med(contamedia)%EDispersive(1)%a23(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes23))
        allocate(sgg%Med(contamedia)%EDispersive(1)%C33(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes33), &
         &          sgg%Med(contamedia)%EDispersive(1)%a33(1:sgg%Med(contamedia)%EDispersive(1)%NumPolRes33))
         !
        allocate(sgg%Med(contamedia)%MDispersive(1)%C11(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes11), &
         &          sgg%Med(contamedia)%MDispersive(1)%a11(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes11))
        allocate(sgg%Med(contamedia)%MDispersive(1)%C12(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes12), &
         &          sgg%Med(contamedia)%MDispersive(1)%a12(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes12))
        allocate(sgg%Med(contamedia)%MDispersive(1)%C13(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes13), &
         &          sgg%Med(contamedia)%MDispersive(1)%a13(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes13))
        allocate(sgg%Med(contamedia)%MDispersive(1)%C22(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes22), &
         &          sgg%Med(contamedia)%MDispersive(1)%a22(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes22))
        allocate(sgg%Med(contamedia)%MDispersive(1)%C23(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes23), &
         &          sgg%Med(contamedia)%MDispersive(1)%a23(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes23))
        allocate(sgg%Med(contamedia)%MDispersive(1)%C33(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes33), &
         &          sgg%Med(contamedia)%MDispersive(1)%a33(1:sgg%Med(contamedia)%MDispersive(1)%NumPolRes33))
         !
         do k1 = 1,    (fdgeom%k11)
            sgg%Med(contamedia)%EDispersive(1)%C11(k1) =  (fdgeom%a11(k1))
            sgg%Med(contamedia)%EDispersive(1)%a11(k1) = (-fdgeom%b11(k1)) !the pole from ORIGINAL has its sign changed
         end do
         do k1 = 1,    (fdgeom%k12)
            sgg%Med(contamedia)%EDispersive(1)%C12(k1) =  (fdgeom%a12(k1))
            sgg%Med(contamedia)%EDispersive(1)%a12(k1) = (-fdgeom%b12(k1))
         end do
         do k1 = 1,    (fdgeom%k13)
            sgg%Med(contamedia)%EDispersive(1)%C13(k1) =  (fdgeom%a13(k1))
            sgg%Med(contamedia)%EDispersive(1)%a13(k1) = (-fdgeom%b13(k1))
         end do
         do k1 = 1,    (fdgeom%k22)
            sgg%Med(contamedia)%EDispersive(1)%C22(k1) =  (fdgeom%a22(k1))
            sgg%Med(contamedia)%EDispersive(1)%a22(k1) = (-fdgeom%b22(k1))
         end do
         do k1 = 1,    (fdgeom%k23)
            sgg%Med(contamedia)%EDispersive(1)%C23(k1) =  (fdgeom%a23(k1))
            sgg%Med(contamedia)%EDispersive(1)%a23(k1) = (-fdgeom%b23(k1))
         end do
         do k1 = 1,    (fdgeom%k33)
            sgg%Med(contamedia)%EDispersive(1)%C33(k1) =  (fdgeom%a33(k1))
            sgg%Med(contamedia)%EDispersive(1)%a33(k1) = (-fdgeom%b33(k1))
         end do
         !
         do k1 = 1,   (fdgeom%KM11)
            sgg%Med(contamedia)%MDispersive(1)%C11(k1) = (fdgeom%aM11(k1))
            sgg%Med(contamedia)%MDispersive(1)%a11(k1) = (-fdgeom%bM11(k1))
         end do
         do k1 = 1,   (fdgeom%KM12)
            sgg%Med(contamedia)%MDispersive(1)%C12(k1) =  (fdgeom%aM12(k1))
            sgg%Med(contamedia)%MDispersive(1)%a12(k1) = (-fdgeom%bM12(k1))
         end do
         do k1 = 1,   (fdgeom%KM13)
            sgg%Med(contamedia)%MDispersive(1)%C13(k1) =  (fdgeom%aM13(k1))
            sgg%Med(contamedia)%MDispersive(1)%a13(k1) = (-fdgeom%bM13(k1))
         end do
         do k1 = 1,   (fdgeom%KM22)
            sgg%Med(contamedia)%MDispersive(1)%C22(k1) =  (fdgeom%aM22(k1))
            sgg%Med(contamedia)%MDispersive(1)%a22(k1) = (-fdgeom%bM22(k1))
         end do
         do k1 = 1,   (fdgeom%KM23)
            sgg%Med(contamedia)%MDispersive(1)%C23(k1) =  (fdgeom%aM23(k1))
            sgg%Med(contamedia)%MDispersive(1)%a23(k1) = (-fdgeom%bM23(k1))
         end do
         do k1 = 1,   (fdgeom%KM33)
            sgg%Med(contamedia)%MDispersive(1)%C33(k1) =  (fdgeom%aM33(k1))
            sgg%Med(contamedia)%MDispersive(1)%a33(k1) = (-fdgeom%bM33(k1))
         end do

         return

      end subroutine asignadisper
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


   end subroutine read_geomData

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Surface-defined thin slots keep their raw surface intervals in the
   ! parser description. They are expanded here, after MPI partition rotation,
   ! and before tag and medium counting.
   subroutine expandSurfaceThinSlots(thinSlots)
      type(ThinSlots_t), intent(inout) :: thinSlots
      integer(kind=4) :: i

      if (.not. associated(thinSlots%tg)) return
      do i = 1, thinSlots%n_tg
         if (.not. allocated(thinSlots%Tg(i)%surfaceCoords)) cycle
         if (thinSlots%Tg(i)%N_tgc > 0) cycle
         if (associated(thinSlots%Tg(i)%tgc)) deallocate(thinSlots%Tg(i)%tgc)
         call coordsToThinSlotSurfaceComp(thinSlots%Tg(i)%tgc, thinSlots%Tg(i)%surfaceCoords)
         thinSlots%Tg(i)%N_tgc = size(thinSlots%Tg(i)%tgc)
         thinSlots%Tg(i)%N_tgc_max = thinSlots%Tg(i)%N_tgc
      end do
   end subroutine expandSurfaceThinSlots

   subroutine coordsToThinSlotSurfaceComp(tc, cs)
      type(coords_t), dimension(:), intent(in) :: cs
      type(ThinSlotComp_t), dimension(:), pointer :: tc
      integer(kind=4), parameter :: FACE_EDGE_START(4) = [1, 1, 2, 3]
      integer(kind=4), parameter :: FACE_EDGE_END(4) = [2, 3, 4, 4]
      integer(kind=4) :: segmentIdx, cellI, cellJ, cellK
      integer(kind=4) :: faceIdx, cornerIdx, edgeIdx
      integer(kind=4) :: nFaces, faceCount, nComponents, compIdx
      integer(kind=4) :: surfaceNormal, edgeAxis, dirAxis
      integer(kind=4) :: neighborIdx, dirIdx, stat, firstFace, vertexUseCount
      integer(kind=4), dimension(3) :: cornerA, cornerB
      integer(kind=4), dimension(4) :: faceKey
      integer(kind=4), dimension(6) :: edgeKey
      integer(kind=4), dimension(:), allocatable :: faceNormal
      integer(kind=4), dimension(:,:), allocatable :: faceCell
      integer(kind=4), dimension(:,:,:), allocatable :: faceCorners
      integer(kind=4), dimension(:), allocatable :: neighborCount
      integer(kind=4), dimension(:,:), allocatable :: neighborFace
      integer(kind=4), dimension(:,:), allocatable :: neighborDirAxis
      integer(kind=4), dimension(:), allocatable :: faceDirCount
      integer(kind=4), dimension(:,:), allocatable :: faceDirAxis
      character(len=BUFSIZE), dimension(:), allocatable :: faceTag
      type(fhash_tbl_t) :: faceMap, edgeMap, vertexMap

      nFaces = 0
      do segmentIdx = 1, size(cs)
         nFaces = nFaces + (cs(segmentIdx)%Xe - cs(segmentIdx)%Xi + 1) * &
            (cs(segmentIdx)%Ye - cs(segmentIdx)%Yi + 1) * &
            (cs(segmentIdx)%Ze - cs(segmentIdx)%Zi + 1)
      end do
      if (nFaces == 0) then
         allocate(tc(0))
         return
      end if

      allocate(faceCell(nFaces, 3), faceNormal(nFaces), faceTag(nFaces))
      allocate(faceCorners(nFaces, 4, 3))
      call faceMap%allocate(max(127, nFaces))

      faceCount = 0
      do segmentIdx = 1, size(cs)
         surfaceNormal = cs(segmentIdx)%Or
         select case (abs(surfaceNormal))
         case (IEX)
            if (cs(segmentIdx)%Xi /= cs(segmentIdx)%Xe) then
               call log_msg(LOG_FATAL, 'PREPROCESS', &
                  'Surface thin slot interval is not cell-aligned in X.')
            end if
         case (IEY)
            if (cs(segmentIdx)%Yi /= cs(segmentIdx)%Ye) then
               call log_msg(LOG_FATAL, 'PREPROCESS', &
                  'Surface thin slot interval is not cell-aligned in Y.')
            end if
         case (IEZ)
            if (cs(segmentIdx)%Zi /= cs(segmentIdx)%Ze) then
               call log_msg(LOG_FATAL, 'PREPROCESS', &
                  'Surface thin slot interval is not cell-aligned in Z.')
            end if
         case default
            call log_msg(LOG_FATAL, 'PREPROCESS', &
               'Surface thin slot has an invalid orientation.')
         end select

         do cellK = cs(segmentIdx)%Zi, cs(segmentIdx)%Ze
            do cellJ = cs(segmentIdx)%Yi, cs(segmentIdx)%Ye
               do cellI = cs(segmentIdx)%Xi, cs(segmentIdx)%Xe
                  faceCount = faceCount + 1
                  faceCell(faceCount, :) = [cellI, cellJ, cellK]
                  faceNormal(faceCount) = surfaceNormal
                  faceTag(faceCount) = cs(segmentIdx)%tag
                  select case (abs(surfaceNormal))
                  case (IEX)
                     faceCorners(faceCount, 1, :) = [cellI, cellJ, cellK]
                     faceCorners(faceCount, 2, :) = [cellI, cellJ + 1, cellK]
                     faceCorners(faceCount, 3, :) = [cellI, cellJ, cellK + 1]
                     faceCorners(faceCount, 4, :) = [cellI, cellJ + 1, cellK + 1]
                  case (IEY)
                     faceCorners(faceCount, 1, :) = [cellI, cellJ, cellK]
                     faceCorners(faceCount, 2, :) = [cellI + 1, cellJ, cellK]
                     faceCorners(faceCount, 3, :) = [cellI, cellJ, cellK + 1]
                     faceCorners(faceCount, 4, :) = [cellI + 1, cellJ, cellK + 1]
                  case (IEZ)
                     faceCorners(faceCount, 1, :) = [cellI, cellJ, cellK]
                     faceCorners(faceCount, 2, :) = [cellI + 1, cellJ, cellK]
                     faceCorners(faceCount, 3, :) = [cellI, cellJ + 1, cellK]
                     faceCorners(faceCount, 4, :) = [cellI + 1, cellJ + 1, cellK]
                  end select

                  faceKey = [cellI, cellJ, cellK, abs(surfaceNormal)]
                  call faceMap%check_key(fhash_key(faceKey), stat)
                  if (stat == 0) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', &
                        'Surface thin slot contains overlapping faces.')
                  end if
                  call faceMap%set(fhash_key(faceKey), 1)
               end do
            end do
         end do
      end do

      if (faceCount /= nFaces) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Unable to expand the surface thin-slot intervals.')
      end if

      allocate(neighborCount(nFaces), neighborFace(nFaces, 4))
      allocate(neighborDirAxis(nFaces, 4))
      neighborCount = 0
      neighborFace = 0
      neighborDirAxis = 0
      call edgeMap%allocate(max(127, 4 * nFaces))

      do faceIdx = 1, nFaces
         do edgeIdx = 1, 4
            cornerA = faceCorners(faceIdx, FACE_EDGE_START(edgeIdx), :)
            cornerB = faceCorners(faceIdx, FACE_EDGE_END(edgeIdx), :)
            edgeKey = edgeKeyFromCorners(cornerA, cornerB)
            call edgeMap%check_key(fhash_key(edgeKey), stat)
            if (stat /= 0) then
               call edgeMap%set(fhash_key(edgeKey), faceIdx)
            else
               call edgeMap%get(fhash_key(edgeKey), firstFace, stat)
               if (stat /= 0) then
                  call log_msg(LOG_FATAL, 'PREPROCESS', &
                     'Unable to read the surface thin-slot edge map.')
               end if
               if (firstFace < 0) then
                  call log_msg(LOG_FATAL, 'PREPROCESS', &
                     'Surface thin slot contains a non-manifold edge.')
               end if
               if (firstFace == faceIdx) then
                  call log_msg(LOG_FATAL, 'PREPROCESS', &
                     'Surface thin slot contains overlapping faces.')
               end if
               call checkNormalConsistency(firstFace, faceIdx, faceNormal)
               edgeAxis = edgeAxisFromCorners(cornerA, cornerB)
               call addFaceNeighbor(firstFace, faceIdx, &
                  otherInPlaneAxis(abs(faceNormal(firstFace)), edgeAxis), &
                  neighborCount, neighborFace, neighborDirAxis)
               call addFaceNeighbor(faceIdx, firstFace, &
                  otherInPlaneAxis(abs(faceNormal(faceIdx)), edgeAxis), &
                  neighborCount, neighborFace, neighborDirAxis)
               call edgeMap%set(fhash_key(edgeKey), -firstFace)
            end if
         end do
      end do

      call vertexMap%allocate(max(127, 4 * nFaces))
      do faceIdx = 1, nFaces
         do cornerIdx = 1, 4
            cornerA = faceCorners(faceIdx, cornerIdx, :)
            call vertexMap%check_key(fhash_key(cornerA), stat)
            if (stat /= 0) then
               call vertexMap%set(fhash_key(cornerA), 1)
            else
               call vertexMap%get(fhash_key(cornerA), vertexUseCount, stat)
               if (stat /= 0) then
                  call log_msg(LOG_FATAL, 'PREPROCESS', &
                     'Unable to read the surface thin-slot vertex map.')
               end if
               vertexUseCount = vertexUseCount + 1
               if (vertexUseCount >= 4) then
                  call log_msg(LOG_FATAL, 'PREPROCESS', &
                     'Surface thin slot cannot contain four-quad groups.')
               end if
               call vertexMap%set(fhash_key(cornerA), vertexUseCount)
            end if
         end do
      end do

      allocate(faceDirCount(nFaces), faceDirAxis(nFaces, 2))
      faceDirCount = 0
      faceDirAxis = 0
      nComponents = 0
      do faceIdx = 1, nFaces
         do neighborIdx = 1, neighborCount(faceIdx)
            call addFaceDirection(faceIdx, neighborDirAxis(faceIdx, neighborIdx), &
               faceDirCount, faceDirAxis)
         end do
         if (faceDirCount(faceIdx) == 0) then
            call log_msg(LOG_FATAL, 'PREPROCESS', &
               'Surface thin slot has an isolated quad; its direction is ambiguous.')
         end if
         nComponents = nComponents + faceDirCount(faceIdx)
      end do

      allocate(tc(nComponents))
      compIdx = 0
      do faceIdx = 1, nFaces
         do dirIdx = 1, faceDirCount(faceIdx)
            dirAxis = faceDirAxis(faceIdx, dirIdx)
            compIdx = compIdx + 1
            tc(compIdx)%i = faceCell(faceIdx, 1)
            tc(compIdx)%j = faceCell(faceIdx, 2)
            tc(compIdx)%k = faceCell(faceIdx, 3)
            tc(compIdx)%dir = dirAxis
            ! Surface slots have no source traversal. Or carries the signed
            ! host-face normal supplied by the mesher.
            tc(compIdx)%Or = faceNormal(faceIdx)
            tc(compIdx)%tag = faceTag(faceIdx)
         end do
      end do
   end subroutine coordsToThinSlotSurfaceComp

   function edgeKeyFromCorners(firstCorner, secondCorner) result(key)
      integer(kind=4), dimension(3), intent(in) :: firstCorner, secondCorner
      integer(kind=4), dimension(6) :: key
      if (cornerLessOrEqual(firstCorner, secondCorner)) then
         key = [firstCorner, secondCorner]
      else
         key = [secondCorner, firstCorner]
      end if
   end function edgeKeyFromCorners

   logical function cornerLessOrEqual(firstCorner, secondCorner) result(res)
      integer(kind=4), dimension(3), intent(in) :: firstCorner, secondCorner
      integer(kind=4) :: axis
      do axis = 1, 3
         if (firstCorner(axis) < secondCorner(axis)) then
            res = .true.
            return
         else if (firstCorner(axis) > secondCorner(axis)) then
            res = .false.
            return
         end if
      end do
      res = .true.
   end function cornerLessOrEqual

   integer(kind=4) function edgeAxisFromCorners(firstCorner, secondCorner) result(edgeAxis)
      integer(kind=4), dimension(3), intent(in) :: firstCorner, secondCorner
      integer(kind=4), dimension(3) :: diff
      integer(kind=4) :: axis
      diff = abs(firstCorner - secondCorner)
      edgeAxis = 0
      do axis = 1, 3
         if (diff(axis) == 0) cycle
         if (edgeAxis /= 0) then
            call log_msg(LOG_FATAL, 'PREPROCESS', &
               'Surface thin slot faces share an invalid edge.')
         end if
         edgeAxis = axis
      end do
      if (edgeAxis == 0) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot faces share an invalid edge.')
      end if
   end function edgeAxisFromCorners

   integer(kind=4) function otherInPlaneAxis(normalAxis, edgeAxis) result(dirAxis)
      integer(kind=4), intent(in) :: normalAxis, edgeAxis
      integer(kind=4) :: axis
      dirAxis = 0
      if (normalAxis < 1 .or. normalAxis > 3 .or. edgeAxis < 1 .or. edgeAxis > 3 .or. &
          normalAxis == edgeAxis) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot has an invalid local direction.')
      end if
      do axis = 1, 3
         if (axis /= normalAxis .and. axis /= edgeAxis) dirAxis = axis
      end do
      if (dirAxis == 0) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot has an invalid local direction.')
      end if
   end function otherInPlaneAxis

   subroutine addFaceNeighbor(faceIdx, neighborIdx, dirAxis, neighborCount, &
                              neighborFace, neighborDirAxis)
      integer(kind=4), intent(in) :: faceIdx, neighborIdx, dirAxis
      integer(kind=4), dimension(:), intent(inout) :: neighborCount
      integer(kind=4), dimension(:,:), intent(inout) :: neighborFace
      integer(kind=4), dimension(:,:), intent(inout) :: neighborDirAxis
      integer(kind=4) :: neighborSlot
      neighborSlot = neighborCount(faceIdx) + 1
      if (neighborSlot > 2) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot branches or is wider than one quad at a face.')
      end if
      neighborCount(faceIdx) = neighborSlot
      neighborFace(faceIdx, neighborSlot) = neighborIdx
      neighborDirAxis(faceIdx, neighborSlot) = dirAxis
   end subroutine addFaceNeighbor

   subroutine addFaceDirection(faceIdx, dirAxis, faceDirCount, faceDirAxis)
      integer(kind=4), intent(in) :: faceIdx, dirAxis
      integer(kind=4), dimension(:), intent(inout) :: faceDirCount
      integer(kind=4), dimension(:,:), intent(inout) :: faceDirAxis
      if (faceDirCount(faceIdx) == 0) then
         faceDirCount(faceIdx) = 1
         faceDirAxis(faceIdx, 1) = dirAxis
      else if (faceDirCount(faceIdx) == 1) then
         if (faceDirAxis(faceIdx, 1) /= dirAxis) then
            faceDirCount(faceIdx) = 2
            faceDirAxis(faceIdx, 2) = dirAxis
         end if
      else if (dirAxis /= faceDirAxis(faceIdx, 1) .and. &
               dirAxis /= faceDirAxis(faceIdx, 2)) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot branches in more than two directions.')
      end if
   end subroutine addFaceDirection

   subroutine checkNormalConsistency(faceA, faceB, faceNormal)
      integer(kind=4), intent(in) :: faceA, faceB
      integer(kind=4), dimension(:), intent(in) :: faceNormal
      if (abs(faceNormal(faceA)) == abs(faceNormal(faceB)) .and. &
          faceNormal(faceA) /= faceNormal(faceB)) then
         call log_msg(LOG_FATAL, 'PREPROCESS', &
            'Surface thin slot has inconsistent normal orientation between adjacent faces.')
      end if
   end subroutine checkNormalConsistency

   subroutine read_limits_nogeom (layoutnumber,num_procs, sgg, fullsize, SINPML_fullsize, this,MurAfterPML,mur_exist)
      type(limit_t), dimension(1:6) :: fullsize, SINPML_fullsize
      type(SGGFDTDINFO_t), intent(inout) :: sgg

      type(Parseador_t), intent(in) :: this
      integer(kind=4) :: tama, i, field,j,k
      character(len=BUFSIZE) :: buff
      logical MurAfterPML,mur_exist
      integer(kind=4), intent(in) :: layoutnumber,num_procs
      real(kind=RKIND), pointer, dimension(:) :: DummyD
      real(kind=RKIND) :: delta
      !
      real(kind=RKIND), pointer, dimension(:) :: linesX, linesY, linesZ
      !
     allocate(sgg%dx(this%despl%mx1:this%despl%mx2-1), sgg%dy(this%despl%my1:this%despl%my2-1), &
      & sgg%dz(this%despl%mz1:this%despl%mz2-1))
      !displacement
      !materialMatrix
      tama = (this%despl%nx)
      if (tama == 1) then
         do i = this%despl%mx1, this%despl%mx2 - 1
            sgg%dx (i) = this%despl%desx(1)
         end do
      else
         if (tama /= this%despl%mx2-this%despl%mx1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%mx1, this%despl%mx2 - 1
            sgg%dx (i) = this%despl%desx(i)
         end do
      end if
      !
      !
      tama = (this%despl%nY)
      if (tama == 1) then
         do i = this%despl%my1, this%despl%my2 - 1
            sgg%dy (i) = this%despl%desY(1)
         end do
      else
         if (tama /= this%despl%my2-this%despl%my1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%my1, this%despl%my2 - 1
            sgg%dy (i) = this%despl%desY(i)
         end do
      end if
      !
      !
      tama = (this%despl%nZ)
      if (tama == 1) then
         do i = this%despl%mz1, this%despl%mz2 - 1
            sgg%dz (i) = this%despl%desZ(1)
         end do
      else
         if (tama /= this%despl%mz2-this%despl%mz1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%mz1, this%despl%mz2 - 1
            sgg%dz (i) = this%despl%desZ(i)
         end do
      end if
      !DISCRETIZATION LINES
      !displacement
      !materialMatrix
      tama = (this%despl%nx)
     allocate(linesX(this%despl%mx1:this%despl%mx2))
      linesX (this%despl%mx1) = this%despl%originX + this%despl%mx1 * this%despl%desx(1)
      if (tama == 1) then
         do i = this%despl%mx1, this%despl%mx2 - 1
            linesX (i+1) = this%despl%desx(1) * (i-this%despl%mx1+1) + linesX (this%despl%mx1)
         end do
      else
         if (tama /= this%despl%mx2-this%despl%mx1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%mx1, this%despl%mx2 - 1
            linesX (i+1) = this%despl%desx(i) + linesX (i)
         end do
      end if
      !Y
      tama = (this%despl%nY)
     allocate(linesY(this%despl%my1:this%despl%my2))
      linesY (this%despl%my1) = this%despl%originy+this%despl%my1*this%despl%desY(1)
      if (tama == 1) then
         do i = this%despl%my1, this%despl%my2 - 1
            linesY (i+1) = this%despl%desY(1) * (i-this%despl%my1+1) + linesY (this%despl%my1)
         end do
      else
         if (tama /= this%despl%my2-this%despl%my1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%my1, this%despl%my2 - 1
            linesY (i+1) = this%despl%desY(i) + linesY (i)
         end do
      end if
      !Z
      tama = (this%despl%nZ)
     allocate(linesZ(this%despl%mz1:this%despl%mz2))
      linesZ (this%despl%mz1) = this%despl%originZ+this%despl%mz1*this%despl%desZ(1)
      if (tama == 1) then
         do i = this%despl%mz1, this%despl%mz2 - 1
            linesZ (i+1) = this%despl%desZ(1) * (i-this%despl%mz1+1) + linesZ (this%despl%mz1)
         end do
      else
         if (tama /= this%despl%mz2-this%despl%mz1) then
            buff='Tamanio discretizacion distinto de la region'
            call log_msg(LOG_FATAL, 'PREPROCESS', buff)
         end if
         do i = this%despl%mz1, this%despl%mz2 - 1
            linesZ (i+1) = this%despl%desZ(i) + linesZ (i)
         end do
      end if
      !
     allocate(sgg%LineX(this%despl%mx1:this%despl%mx2), sgg%LineY(this%despl%my1:this%despl%my2), &
      & sgg%LineZ(this%despl%mz1:this%despl%mz2))
      !
      sgg%LineX (this%despl%mx1:this%despl%mx2) = linesX
      sgg%LineY (this%despl%my1:this%despl%my2) = linesY
      sgg%LineZ (this%despl%mz1:this%despl%mz2) = linesZ
      deallocate(linesX, linesY, linesZ)
      !General Parameter
      sgg%InitialTimeStep = 0
      sgg%TimeSteps = this%general%nmax
      sgg%dt = this%general%dt

      !border
      !I do not consider this%BORDER%PROPIEDADESPML(I)%ORDEN because inside my program I set it (it is normally 2)
      sgg%Border%IsBackPEC = .FALSE.
      sgg%Border%IsFrontPEC = .FALSE.
      sgg%Border%IsLeftPEC = .FALSE.
      sgg%Border%IsRightPEC = .FALSE.
      sgg%Border%IsUpPEC = .FALSE.
      sgg%Border%IsDownPEC = .FALSE.
      sgg%Border%IsBackPMC = .FALSE.
      sgg%Border%IsFrontPMC = .FALSE.
      sgg%Border%IsLeftPMC = .FALSE.
      sgg%Border%IsRightPMC = .FALSE.
      sgg%Border%IsUpPMC = .FALSE.
      sgg%Border%IsDownPMC = .FALSE.
      sgg%Border%IsBackPML = .FALSE.
      sgg%Border%IsFrontPML = .FALSE.
      sgg%Border%IsLeftPML = .FALSE.
      sgg%Border%IsRightPML = .FALSE.
      sgg%Border%IsUpPML = .FALSE.
      sgg%Border%IsDownPML = .FALSE.
      sgg%Border%IsBackPeriodic = .FALSE.
      sgg%Border%IsFrontPeriodic = .FALSE.
      sgg%Border%IsLeftPeriodic = .FALSE.
      sgg%Border%IsRightPeriodic = .FALSE.
      sgg%Border%IsUpPeriodic = .FALSE.
      sgg%Border%IsDownPeriodic = .FALSE.
      sgg%Border%IsBackMUR = .FALSE.
      sgg%Border%IsFrontMUR = .FALSE.
      sgg%Border%IsLeftMUR = .FALSE.
      sgg%Border%IsRightMUR = .FALSE.
      sgg%Border%IsUpMUR = .FALSE.
      sgg%Border%IsDownMUR = .FALSE.
      sgg%PML%NumLayers = 0
      do i = 1, 6
         if (this%front%boundaryType(i) == F_PML) then
            select case (i)
               !xmin
             case (1)
               sgg%Border%IsBackPML = .TRUE.
               sgg%PML%NumLayers (ICOORD, COMI) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (ICOORD, COMI) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (ICOORD, COMI)>=1.0_RKIND) sgg%PML%CoeffReflPML(ICOORD, COMI)=0.99999d0
               sgg%PML%orden (ICOORD, COMI) = this%front%PROPIEDADESPML(i)%orden
               !xmax
             case (2)
               sgg%Border%IsFrontPML = .TRUE.
               sgg%PML%NumLayers (ICOORD, FINE) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (ICOORD, FINE) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (ICOORD, FINE)>=1.0_RKIND) sgg%PML%CoeffReflPML(ICOORD, FINE)=0.99999d0
               sgg%PML%orden (ICOORD, FINE) = this%front%PROPIEDADESPML(i)%orden
               !ymin
             case (3)
               sgg%Border%IsLeftPML = .TRUE.
               sgg%PML%NumLayers (JCOORD, COMI) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (JCOORD, COMI) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (JCOORD, COMI)>=1.0_RKIND) sgg%PML%CoeffReflPML(JCOORD, COMI)=0.99999d0
               sgg%PML%orden (JCOORD, COMI) = this%front%PROPIEDADESPML(i)%orden
               !ymax
             case (4)
               sgg%Border%IsRightPML = .TRUE.
               sgg%PML%NumLayers (JCOORD, FINE) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (JCOORD, FINE) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (JCOORD, FINE)>=1.0_RKIND) sgg%PML%CoeffReflPML(JCOORD, FINE)=0.99999d0
               sgg%PML%orden (JCOORD, FINE) = this%front%PROPIEDADESPML(i)%orden
               !zmin
             case (5)
               sgg%Border%IsDownPML = .TRUE.
               sgg%PML%NumLayers (KCOORD, COMI) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (KCOORD, COMI) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (KCOORD, COMI)>=1.0_RKIND) sgg%PML%CoeffReflPML(KCOORD, COMI)=0.99999d0
               sgg%PML%orden (KCOORD, COMI) = this%front%PROPIEDADESPML(i)%orden
               !zmax
             case (6)
               sgg%Border%IsUpPML = .TRUE.
               sgg%PML%NumLayers (KCOORD, FINE) = this%front%PROPIEDADESPML(i)%numLayers
               sgg%PML%CoeffReflPML (KCOORD, FINE) = this%front%PROPIEDADESPML(i)%REFL
               if (sgg%PML%CoeffReflPML (KCOORD, FINE)>=1.0_RKIND) sgg%PML%CoeffReflPML(KCOORD, FINE)=0.99999d0
               sgg%PML%orden (KCOORD, FINE) = this%front%PROPIEDADESPML(i)%orden
            end select
         else if (this%front%boundaryType(i) == F_MUR) then
            mur_exist=.true.
            select case (i)
               !xmin
             case (1)
               sgg%Border%IsBackMUR = .TRUE.
               !xmax
             case (2)
               sgg%Border%IsFrontMUR = .TRUE.
               !ymin
             case (3)
               sgg%Border%IsLeftMUR = .TRUE.
               !ymax
             case (4)
               sgg%Border%IsRightMUR = .TRUE.
               !zmin
             case (5)
               sgg%Border%IsDownMUR = .TRUE.
               !zmax
             case (6)
               sgg%Border%IsUpMUR = .TRUE.
            end select
         else if (this%front%boundaryType(i) == F_PEC) then
            select case (i)
               !xmin
             case (1)
               sgg%Border%IsBackPEC = .TRUE.
               !xmax
             case (2)
               sgg%Border%IsFrontPEC = .TRUE.
               !ymin
             case (3)
               sgg%Border%IsLeftPEC = .TRUE.
               !ymax
             case (4)
               sgg%Border%IsRightPEC = .TRUE.
               !zmin
             case (5)
               sgg%Border%IsDownPEC = .TRUE.
               !zmax
             case (6)
               sgg%Border%IsUpPEC = .TRUE.
            end select
         else if (this%front%boundaryType(i) == F_PMC) then
            select case (i)
               !xmin
             case (1)
               sgg%Border%IsBackPMC = .TRUE.
               !xmax
             case (2)
               sgg%Border%IsFrontPMC = .TRUE.
               !ymin
             case (3)
               sgg%Border%IsLeftPMC = .TRUE.
               !ymax
             case (4)
               sgg%Border%IsRightPMC = .TRUE.
               !zmin
             case (5)
               sgg%Border%IsDownPMC = .TRUE.
               !zmax
             case (6)
               sgg%Border%IsUpPMC = .TRUE.
            end select
         else if (this%front%boundaryType(i) == F_Per) then
            select case (i)
               !xmin
             case (1)
               sgg%Border%IsBackPeriodic = .TRUE.
               !xmax
             case (2)
               sgg%Border%IsFrontPeriodic = .TRUE.
               !ymin
             case (3)
               sgg%Border%IsLeftPeriodic = .TRUE.
               !ymax
             case (4)
               sgg%Border%IsRightPeriodic = .TRUE.
               !zmin
             case (5)
               sgg%Border%IsDownPeriodic = .TRUE.
               !zmax
             case (6)
               sgg%Border%IsUpPeriodic = .TRUE.
            end select
         end if
      end do
      !assign limits
      do field = IEX, IHZ
         SINPML_fullsize(field)%XI = this%despl%mx1
         SINPML_fullsize(field)%YI = this%despl%my1
         SINPML_fullsize(field)%ZI = this%despl%mz1
         SINPML_fullsize(field)%XE = this%despl%mx2
         SINPML_fullsize(field)%YE = this%despl%my2
         SINPML_fullsize(field)%ZE = this%despl%mz2
      end do
      !adjust the endings
      SINPML_fullsize(IEX)%XE = SINPML_fullsize(IEX)%XE - 1
      SINPML_fullsize(IEY)%YE = SINPML_fullsize(IEY)%YE - 1
      SINPML_fullsize(IEZ)%ZE = SINPML_fullsize(IEZ)%ZE - 1
      !
      !
      SINPML_fullsize(IHX)%YE = SINPML_fullsize(IHX)%YE - 1
      SINPML_fullsize(IHX)%ZE = SINPML_fullsize(IHX)%ZE - 1
      SINPML_fullsize(IHY)%ZE = SINPML_fullsize(IHY)%ZE - 1
      SINPML_fullsize(IHY)%XE = SINPML_fullsize(IHY)%XE - 1
      SINPML_fullsize(IHZ)%XE = SINPML_fullsize(IHZ)%XE - 1
      SINPML_fullsize(IHZ)%YE = SINPML_fullsize(IHZ)%YE - 1
      !
      do field = IEX, IHZ
         fullsize(field)%XI = SINPML_fullsize(field)%XI - sgg%PML%NumLayers(ICOORD, COMI)
         fullsize(field)%YI = SINPML_fullsize(field)%YI - sgg%PML%NumLayers(JCOORD, COMI)
         fullsize(field)%ZI = SINPML_fullsize(field)%ZI - sgg%PML%NumLayers(KCOORD, COMI)
         fullsize(field)%XE = SINPML_fullsize(field)%XE + sgg%PML%NumLayers(ICOORD, FINE)
         fullsize(field)%YE = SINPML_fullsize(field)%YE + sgg%PML%NumLayers(JCOORD, FINE)
         fullsize(field)%ZE = SINPML_fullsize(field)%ZE + sgg%PML%NumLayers(KCOORD, FINE)
      end do
      !
      !readjust mur boundaries if necessary

      sgg%Border%IsBackMUR  = (sgg%Border%IsBackMUR  ).or.(sgg%Border%IsBackPML   .and. MurAfterPML)
      sgg%Border%IsFrontMUR = (sgg%Border%IsFrontMUR ).or.(sgg%Border%IsFrontPML  .and. MurAfterPML)
      sgg%Border%IsLeftMUR  = (sgg%Border%IsLeftMUR  ).or.(sgg%Border%IsLeftPML   .and. MurAfterPML)
      sgg%Border%IsRightMUR = (sgg%Border%IsRightMUR ).or.(sgg%Border%IsRightPML  .and. MurAfterPML)
      sgg%Border%IsUpMUR    = (sgg%Border%IsUpMUR    ).or.(sgg%Border%IsUpPML     .and. MurAfterPML)
      sgg%Border%IsDownMUR  = (sgg%Border%IsDownMUR  ).or.(sgg%Border%IsDownPML   .and. MurAfterPML)


      !readjust space steps accordingly 140815 so that the dx are correctly allocated
      ! Discretization Lines Matrix Resizing to accomodate PML regions
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     allocate(DummyD(SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE-1))
      DummyD = sgg%dx
      deallocate(sgg%dx)
      !

      sgg%allocDxI=-sgg%PML%NumLayers(1, 1)+SINPML_fullsize(IHX)%XI-1-1
      sgg%allocDxE= SINPML_fullsize(IHX)%XE+sgg%PML%NumLayers(1, 2)+1+1
     allocate(sgg%dx(sgg%allocDxI:sgg%allocDxE))
      !
      sgg%dx (SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE-1) = DummyD (SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE-1)
      deallocate(DummyD)
      !
     allocate(DummyD(SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE-1))
      DummyD = sgg%dy
      deallocate(sgg%dy)
      !
      sgg%allocDyI=-sgg%PML%NumLayers(2, 1)+SINPML_fullsize(IHY)%YI-1-1
      sgg%allocDyE= SINPML_fullsize(IHY)%YE+sgg%PML%NumLayers(2, 2)+1+1
     allocate(sgg%dy(sgg%allocDyI:sgg%allocDyE))
      !
      sgg%dy (SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE-1) = DummyD (SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE-1)
      deallocate(DummyD)
      !
     allocate(DummyD(SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE-1))
      DummyD = sgg%dz
      deallocate(sgg%dz)
      !
      sgg%allocDzI=-sgg%PML%NumLayers(3, 1)+SINPML_fullsize(IHZ)%ZI-1-1
      sgg%allocDzE= SINPML_fullsize(IHZ)%ZE+sgg%PML%NumLayers(3, 2)+1+1
     allocate(sgg%dz(sgg%allocDzI:sgg%allocDzE))
      sgg%dz (SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE-1) = DummyD (SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE-1)
      deallocate(DummyD)
      !
      delta = sgg%dx (SINPML_fullsize(IHX)%XI)
      do i = SINPML_fullsize(IHX)%XI - 1, SINPML_fullsize(IHX)%XI - 1 - sgg%PML%NumLayers(1, 1) - 1, - 1
         sgg%dx (i) = delta
      end do
      delta = sgg%dx (SINPML_fullsize(IHX)%XE-1)
      do i = SINPML_fullsize(IHX)%XE, SINPML_fullsize(IHX)%XE + sgg%PML%NumLayers(1, 2) + 1 + 1
         sgg%dx (i) = delta
      end do
      !
      delta = sgg%dy (SINPML_fullsize(IHY)%YI)
      do j = SINPML_fullsize(IHY)%YI - 1, SINPML_fullsize(IHY)%YI - 1 - sgg%PML%NumLayers(2, 1) - 1, - 1
         sgg%dy (j) = delta
      end do
      !
      delta = sgg%dy (SINPML_fullsize(IHY)%YE-1)
      do j = SINPML_fullsize(IHY)%YE, SINPML_fullsize(IHY)%YE + sgg%PML%NumLayers(2, 2) + 1 + 1
         sgg%dy (j) = delta
      end do
      !
      delta = sgg%dz (SINPML_fullsize(IHZ)%ZI)
      do k = SINPML_fullsize(IHZ)%ZI - 1, SINPML_fullsize(IHZ)%ZI - 1 - sgg%PML%NumLayers(3, 1) - 1, - 1
         sgg%dz (k) = delta
      end do
      !
      delta = sgg%dz (SINPML_fullsize(IHZ)%ZE-1)
      do k = SINPML_fullsize(IHZ)%ZE, SINPML_fullsize(IHZ)%ZE + sgg%PML%NumLayers(3, 2) + 1 + 1
         sgg%dz (k) = delta
      end do
      !DISCRETIZATION LINES (TO BE DEPRECATED IN A NEAR FUTURE, ONLY NEEDED BY THE PLANEWAVE CORNER ROUTINE)
      !
     allocate(DummyD(SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE))
      DummyD = sgg%LineX
      deallocate(sgg%LineX)
     allocate(sgg%LineX(-sgg%PML%NumLayers(1, 1)+SINPML_fullsize(IHX)%XI-1:SINPML_fullsize(IHX)%XE+sgg%PML%NumLayers(1, 2)+1))
      sgg%LineX (SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE) = DummyD (SINPML_fullsize(IHX)%XI:SINPML_fullsize(IHX)%XE)
      deallocate(DummyD)
      !
     allocate(DummyD(SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE))
      DummyD = sgg%LineY
      deallocate(sgg%LineY)
     allocate(sgg%LineY(-sgg%PML%NumLayers(2, 1)+SINPML_fullsize(IHY)%YI-1:SINPML_fullsize(IHY)%YE+sgg%PML%NumLayers(2, 2)+1))
      sgg%LineY (SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE) = DummyD (SINPML_fullsize(IHY)%YI:SINPML_fullsize(IHY)%YE)
      deallocate(DummyD)
      !
     allocate(DummyD(SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE))
      DummyD = sgg%LineZ
      deallocate(sgg%LineZ)
     allocate(sgg%LineZ(-sgg%PML%NumLayers(3, 1)+SINPML_fullsize(IHZ)%ZI-1:SINPML_fullsize(IHZ)%ZE+sgg%PML%NumLayers(3, 2)+1))
      sgg%LineZ (SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE) = DummyD (SINPML_fullsize(IHZ)%ZI:SINPML_fullsize(IHZ)%ZE)
      deallocate(DummyD)
      !
      delta = sgg%LineX (SINPML_fullsize(IHX)%XI+1) - sgg%LineX(SINPML_fullsize(IHX)%XI)
      do i = SINPML_fullsize(IHX)%XI - 1, SINPML_fullsize(IHX)%XI - 1 - sgg%PML%NumLayers(1, 1), - 1
         sgg%LineX (i) = sgg%LineX(i+1) - delta
      end do
      delta = sgg%LineX (SINPML_fullsize(IHX)%XE) - sgg%LineX(SINPML_fullsize(IHX)%XE-1)
      do i = SINPML_fullsize(IHX)%XE + 1, SINPML_fullsize(IHX)%XE + sgg%PML%NumLayers(1, 2) + 1
         sgg%LineX (i) = sgg%LineX(i-1) + delta
      end do
      !
      delta = sgg%LineY (SINPML_fullsize(IHY)%YI+1) - sgg%LineY(SINPML_fullsize(IHY)%YI)
      do j = SINPML_fullsize(IHY)%YI - 1, SINPML_fullsize(IHY)%YI - 1 - sgg%PML%NumLayers(2, 1), - 1
         sgg%LineY (j) = sgg%LineY(j+1) - delta
      end do
      !
      delta = sgg%LineY (SINPML_fullsize(IHY)%YE) - sgg%LineY(SINPML_fullsize(IHY)%YE-1)
      do j = SINPML_fullsize(IHY)%YE + 1, SINPML_fullsize(IHY)%YE + sgg%PML%NumLayers(2, 2) + 1
         sgg%LineY (j) = sgg%LineY(j-1) + delta
      end do
      !
      delta = sgg%LineZ (SINPML_fullsize(IHZ)%ZI+1) - sgg%LineZ(SINPML_fullsize(IHZ)%ZI)
      do k = SINPML_fullsize(IHZ)%ZI - 1, SINPML_fullsize(IHZ)%ZI - 1 - sgg%PML%NumLayers(3, 1), - 1
         sgg%LineZ (k) = sgg%LineZ(k+1) - delta
      end do
      !
      delta = sgg%LineZ (SINPML_fullsize(IHZ)%ZE) - sgg%LineZ(SINPML_fullsize(IHZ)%ZE-1)
      do k = SINPML_fullsize(IHZ)%ZE + 1, SINPML_fullsize(IHZ)%ZE + sgg%PML%NumLayers(3, 2) + 1
         sgg%LineZ (k) = sgg%LineZ(k-1) + delta
      end do
      !2012
      !update actual number of media
      !!!!!!!

      !!      do i = SINPML_fullsize(iHx)%XI - 1,  SINPML_fullsize(iHx)%XE + sgg%PML%NumLayers(1, 2) + 1
      !!        write (6678,*) 'lineX ',i, sgg%LineX (i)
      !!      end do
      !!!
      !!      do j = SINPML_fullsize(iHy)%YI - 1,  SINPML_fullsize(iHy)%YE + sgg%PML%NumLayers(2, 2) + 1
      !!        write (6678,*) 'lineY ',j,sgg%LineY (j)
      !!      end do
      !!!
      !!      do k = SINPML_fullsize(iHz)%ZI - 1, SINPML_fullsize(iHz)%ZE + sgg%PML%NumLayers(3, 2) + 1
      !!        write (6678,*) 'lineZ ',k,sgg%LineZ (k)
      !!      end do


      return
      !
   end subroutine
   !



   !!!!!!!!!!!!!!!!PREPROCESSOR FOR SKIN-DEPTH 09/07/13
   subroutine prepro_skindepth(this,fichin)
      integer pozi,tama,j,k
      character(len=BUFSIZE) :: multiportFile
      type(Parseador_t), intent(in) :: this
      character(len=*), intent(in) :: fichin
      character(len=BUFSIZE) :: restocadena
      integer :: my_iostat

      open (unit=7533,file='UGRskindepthmatlab.layers')
      close(7533,status='delete')
      my_iostat=0
9306  if(my_iostat /= 0) write(*,FMT='(a)',advance='no'), '.' !!if(my_iostat /= 0) print '(i5,a1,i4,2x,a)',9306,'.',quienmpi,'UGRskindepthmatlab.layers'
      open (unit=7533,file='UGRskindepthmatlab.layers',err=9306,iostat=my_iostat,status='new',action='write')

      tama = this%LossyThinSurfs%length
      do j = 1, tama
         if (abs(this%LossyThinSurfs%cs(j)%SigmaM(1)) <= 1.0e-2_RKIND) then !SGBCs that must be replaced
            multiportFile =  trim(adjustl(this%LossyThinSurfs%cs(j)%files)) // '_z11.txt'
            !
            !09/07/13 !SGBCs with skindepth must be preprocessed

            !create the input file to use with the compiled Matlab
            pozi=index(multiportFile,'_z11.txt')
            write(7533,'(a)') trim(adjustl(multiportFile(1:pozi-1)))
            write(7533,*)     'layers    ',this%LossyThinSurfs%cs(j)%numLayers
            do k=1,this%LossyThinSurfs%cs(j)%numLayers
               write(7533,*) 'eps       ',k,this%LossyThinSurfs%cs(j)%eps(k)
               write(7533,*) 'mu        ',k,this%LossyThinSurfs%cs(j)%mu(k)
               write(7533,*) 'sigma     ',k,this%LossyThinSurfs%cs(j)%sigma(k)
               write(7533,*) 'thickness ',k,this%LossyThinSurfs%cs(j)%thk(k)
            end do
            write(7533,*) 'fmin      ',10**4
            write(7533,*) 'fmax      ',10**9
            write(7533,*) 'order     ',24
         end if
      end do
      close(7533)
      return

   end subroutine !prepro_skindepth

   subroutine AssigLossyOrPECtoNodes(sgg,media)
      type(SGGFDTDINFO_t), intent(inout) :: sgg
      type(media_matrices_t), intent(inout) :: media

      logical :: ispec, isSGBC, IsComposite, islossy, input_conformal_flag,nodallyEqual,iguaSGM,iguaSIG,iguaMUR,iguaPEC,iguaLOS,iguaEPR,ISconformal
      real(kind=RKIND) :: sigt,epst,SIGMA,SIGMAM,EPR,MUR
      integer(kind=4) i,j,k,n,kmenos1,jmenos1,imenos1,med(0:5),r,imed,i1
      character(len=BUFSIZE) :: buff

      do k= sgg%Alloc(IEZ)%ZI , sgg%Alloc(IEZ)%ZE
         do j= sgg%Alloc(IEY)%YI , sgg%Alloc(IEY)%YE
            do i= sgg%Alloc(IEX)%XI , sgg%Alloc(IEX)%XE
               imenos1= i-1
               jmenos1= j-1
               kmenos1= k-1
               if (i-1 <  sgg%alloc(IEX)%XI) imenos1=i
               if (j-1 <  sgg%alloc(IEY)%YI) jmenos1=j
               if (k-1 <  sgg%alloc(IEZ)%ZI) kmenos1=k

               med(0)  = media%sggMiEx(i       , j       , k)
               med(1)  = media%sggMiEx(imenos1 , j       , k)
               med(2)  = media%sggMiEy(i       , j       , k)
               med(3)  = media%sggMiEy(i       , jmenos1 , k)
               med(4)  = media%sggMiEz(i       , j       , k)
               med(5)  = media%sggMiEz(i       , j       , kmenos1)
               sigma                       = 0.0_RKIND
               sigmam                      = 0.0_RKIND
               epr                         = 0.0_RKIND
               mur                         = 0.0_RKIND
               ISPEC                       =.FALSE.
               ISLOSSY                     =.FALSE.
               do i1=0,5
                  imed=med(i1)
                  sigma                       = max(sigma,                      sgg%Med(imed)%sigma)
                  sigmam                      = max(sigmam,                     sgg%Med(imed)%sigmam)
                  epr                         =     epr                       + sgg%Med(imed)%epr / 6.0_RKIND
                  mur                         =     mur                       + sgg%Med(imed)%mur /6.0_RKIND
                  if ((sgg%med(imed)%is%PEC).or.(imed==0)) isPEC = .true.
               end do
               if ((.not.isPEC).and.(sigma >= 1e-4)) then
                  islossy = .true.
               else
                  islossy = .false.
               end if
               !  CREATE A NEW MEDIUM and assign it its properties according to its adjacencies
               if (.not.(sgg%med(med(0))%is%PML.OR.sgg%med(med(1))%is%PML.OR.sgg%med(med(2))%is%PML.OR.sgg%med(med(3))%is%PML.OR.sgg%med(med(4))%is%PML.OR.sgg%med(med(5))%is%PML)) then
                  if ((MED(0)/=MED(1)).OR.(MED(1)/=MED(2)).OR.(MED(2)/=MED(3)).OR.(MED(3)/=MED(4)).OR.(MED(4)/=MED(5)).OR.(MED(5)/=MED(0))) then
                     nodallyEqual=.FALSE.
                     busqueda: do I1=0,SGG%NUMMEDIA
!changes 230817 bug milano borja in routine iguales
                        iguaSGM=isEqual(SGG%MED(I1)%SIGMAM,SIGMAM)
                        iguaSIG=isEqual(SGG%MED(I1)%SIGMA,SIGMA) !sgg230817 when setting sigma 1e29 and PEC as well, the iguales routine failed
                        iguaEPR=isEqual(SGG%MED(I1)%EPR,EPR)
                        iguaMUR=isEqual(SGG%MED(I1)%MUR,MUR)
                        iguaPEC=(SGG%MED(I1)%iS%PEC.eqv.ISPEC)
                        iguaLOS=(SGG%MED(I1)%iS%LOSSY.eqv.ISLOSSY)
                        ISconformal=((SGG%MED(I1)%iS%already_YEEadvanced_byconformal).or.(SGG%MED(I1)%is%split_and_useless))
                        nodallyEqual=nodallyEqual.OR.(((iguaSGM.and.iguaSIG.and.iguaEPR.and.iguaMUR.and.iguaLOS).OR.iguaPEC).and.(.not.ISconformal))
                        if (nodallyEqual) exit busqueda
                     end do busqueda
                     if (.NOT.nodallyEqual) then
                        if (SGG%NUMMEDIA+1 > SGG%ALLOCmed) then
                           call READJUST(SGG%ALLOCmed,sgg%med,2*SGG%ALLOCmed) !I do it by reallocating to double. I CREATE NEW PARAMETER sgg%ALLOCmed. But this is a mess.... 261115
                        end if
                        SGG%NUMMEDIA=SGG%NUMMEDIA+1
                        media%sggMiNo(i,j,k)=SGG%NUMMEDIA
                        r=media%sggMiNo(i,j,k)
                        sgg%med(r)%sigma =sigma
                        sgg%med(r)%sigmam=sigmam
                        sgg%med(r)%epr   =epr
                        sgg%med(r)%mur   =mur
                        sgg%med(r)%is%PEC = ISPEC !beware with these media; the priority system no longer affects them because this routine runs after preprocess 03116
                        sgg%med(r)%is%LOSSY = ISLOSSY
                        sgg%med(r)%is%needed = .true.  !sgg 220817 by default I have set it to false in readjust
!write(113,*) '.NOT.NODALMENTEIGUALES--> ',i,j,k,' - ',med(0),med(1),med(2),med(3),med(4),med(5),' - ',SGG%NUMMEDIA
                     else
                        media%sggMiNo(i,j,k)=i1  !THEY MAY NOT BE EQUAL BUT NODALLY THEY ARE (ONLY FOR SIGMA,EPR,SIGMAM,MUR,ISLOSSY,ISPEC
                        !bug 060417 I must set it to the medium found equal (i1) and it was set to med(0)!!!!
!write(114,*) '.YES.NODALMENTEIGUALES--> ',i,j,k,' - ',med(0),med(1),med(2),med(3),med(4),med(5),' - ',SGG%NUMMEDIA
                     end if
                  else
                     media%sggMiNo(i,j,k)=MED(0)  !all equal
                  end if
               end if !of the not pml
               !!!!here the new nodal medium types will later have to be created and stored based on sigt and epst so that wires uses that info directly
            end do
         end do
      end do

      return
   end subroutine AssigLossyOrPECtoNodes

   logical function isEqual(A,B) result(areEqual)
      real(kind=RKIND) :: A,B,ERR
      areEqual=.false.
      if (abs(A+B)>1e-20) then
         ERR=2.0_RKIND*ABS((A-B)/(A+B))
         if (err <1e-2_RKIND) areEqual=.true. !as a percentage I make do with 1 percent
      else
         ERR=ABS(A-B)
         if (err <1e-20_RKIND) areEqual=.true. !in absolute value, for nearly null values I require the error to be nearly null
      end if
      return
   end function isEqual


   subroutine populatePlaneWaveRC(Planewave,simu_devia)
      type(planeonde_t) :: PlaneWave
      integer :: kkk
      real(kind=8) :: theta, phi, alpha,beta,alpha1,alpha2,amplitud,FACTOR
      complex :: beta1,beta2
      logical :: primeravez,simu_devia
      character(len=BUFSIZE) :: buff
!integer :: values(1:8), k
!integer, dimension(:), allocatable :: seed
!real(8) :: r
!call date_and_time(values=values)
!call random_seed(num_procs=k)
!allocate(seed(1:k))
!seed(:) = values(8)
!call random_seed(put=seed)

      call random_seed()

      amplitud=1.0
      do kkk=1,PlaneWave%numModes
1        continue !return point if there is any rounding error !long live gotos !!!!
         primeravez=.true.
         theta=0.; phi=0.;
         do while(((2.0_RKIND *pi*sin(theta) < phi)).or.primeravez) !moglie
            primeravez=.false.
            call RANDOM_NUMBER(theta)
            theta=pi*theta
            call RANDOM_NUMBER(phi)
            phi=2.0_RKIND *pi*phi
         end do !moglie
         phi=phi/sin(theta) !moglie
!now the polarization
!!!! if I do them this way there is clumping at the poles 281115 but with the betas it does not work either. Keep thinking and do it with Poincare someday 281115
!generated with ortogonalidad_teM_parafuentesRC.nb
!beware that Fortran's and Mathematica's atan are swapped!!!!
2        continue
         call RANDOM_NUMBER(beta)
         beta=2.0_RKIND *pi*beta
         alpha1=atan2(Cos(theta)/Sqrt(Cos(theta)**2.0_RKIND+ Cos(beta - phi)**2.0*Sin(theta)**2.0),-((Cos(beta - phi)*Sin(theta))/Sqrt(Cos(theta)**2.0_RKIND+ Cos(beta - phi)**2.0*Sin(theta)**2.0)))
         alpha2=atan2(-(Cos(theta)/Sqrt(Cos(theta)**2.0_RKIND+ Cos(beta - phi)**2.0*Sin(theta)**2.0)), (Cos(beta - phi)*Sin(theta))/Sqrt(Cos(theta)**2.0_RKIND+ Cos(beta - phi)**2.0*Sin(theta)**2.0))
         if ((alpha1 <= pi).and.(alpha1 >= 0.0)) then
            alpha=alpha1
         else if ((alpha2 <= pi).and.(alpha2 >= 0.0)) then
            alpha=alpha2
         else
            goto 2
            ! write(buff,*) 'Error generando direcciones aleatorias para RC planewaves. '
            ! call STOPONERROR(0,0,buff)
         end if
         !!! beta1=atan2(-2.0*1.0/Tan(alpha)*1.0/Tan(theta)*Sin(phi) + Sqrt(2.0)*1.0/Tan(phi)*1.0/Sin(alpha)**2.0*1.0/Sin(theta)**2.0*Sqrt(-((Cos(2.0*alpha) + Cos(2.0*theta))*Sin(alpha)**2.0*Sin(phi)**2.0*Sin(theta)**2.0)), &
         !!!    -(1.0/Sin(alpha)*1.0/Sin(theta)*(2.0*Cos(alpha)*Cos(phi)*Cos(theta) + Sqrt(2.0)*1.0/Sin(alpha)*1.0/Sin(theta)*Sqrt(-((Cos(2.0*alpha) + Cos(2.0*theta))*Sin(alpha)**2.0*Sin(phi)**2.0*Sin(theta)**2.0)))))
         !!! beta2=atan2(-(1.0/Sin(alpha)*1.0/Sin(theta)*(2.0*Cos(alpha)*Cos(theta)*Sin(phi) + Sqrt(2.0)*1.0/Tan(phi)*1.0/Sin(alpha)*1.0/Sin(theta)*Sqrt(-((Cos(2.0*alpha) + Cos(2.0*theta))*Sin(alpha)**2.0*Sin(phi)**2.0*Sin(theta)**2.0)))), &
         !!!      -2.0*Cos(phi)*1.0/Tan(alpha)*1.0/Tan(theta) + Sqrt(2.0)*1.0/Sin(alpha)**2.0*1.0/Sin(theta)**2.0*Sqrt(-((Cos(2.0*alpha) + Cos(2.0*theta))*Sin(alpha)**2.0*Sin(phi)**2.0*Sin(theta)**2.0)))


!!!now the uncertainty in position
         call RANDOM_NUMBER(factor)
         planewave%INCERT(kkk)=planewave%incertMax*factor
!!!
         !
         planewave%px(kkk) = Sin (theta) * Cos (phi)
         planewave%py(kkk) = Sin (theta) * Sin (phi)
         planewave%pz(kkk) = Cos (theta)
         planewave%ex(kkk) = amplitud * Sin (alpha) * Cos (beta)
         planewave%ey(kkk) = amplitud * Sin (alpha) * Sin (beta)
         planewave%ez(kkk) = amplitud * Cos (alpha)
         !be careful with these roundings.
         !!!if (Abs(planewave%ex(KKK)/amplitud) < 1e-4) planewave%ex(KKK) = 0.0_RKIND
         !!!if (Abs(planewave%ey(KKK)/amplitud) < 1e-4) planewave%ey(KKK) = 0.0_RKIND
         !!!if (Abs(planewave%ez(KKK)/amplitud) < 1e-4) planewave%ez(KKK) = 0.0_RKIND
         !!!if (Abs(planewave%px(KKK)) < 1e-4) planewave%px(KKK) = 0.0_RKIND
         !!!if (Abs(planewave%py(KKK)) < 1e-4) planewave%py(KKK) = 0.0_RKIND
         !!!if (Abs(planewave%pz(KKK)) < 1e-4) planewave%pz(KKK) = 0.0_RKIND
         if (abs(planewave%px(KKK)**2.+planewave%py(KKK)**2.+planewave%pz(KKK)**2.-1.)>1e-4) then
!!!            write(buff,*) 'NO TEM PLANEWAVE in RC routine'
            goto 1 !call STOPONERROR(0,0,buff)
         end if
         if (abs(planewave%ex(KKK)**2.+planewave%ey(KKK)**2.+planewave%ez(KKK)**2.-amplitud**2.)>1e-4) then
!!!            write(buff,*) 'NO TEM PLANEWAVE in RC routine'
            goto 1 !call STOPONERROR(0,0,buff)
         end if
         if (Abs(planewave%px(KKK)*planewave%ex(KKK)+planewave%py(KKK)*planewave%ey(KKK)+planewave%pz(KKK)*planewave%ez(KKK)) >= 1e-4) then
!!!            write(buff,*) 'NO TEM PLANEWAVE in RC routine'
            goto 1 !call STOPONERROR(0,0,buff)
         end if
!!!         write (777,'(i5,12e19.9e3)') kkk,theta, phi, alpha, beta,factor
      end do

      open(888,file='rc_EP.dat', FORM='formatted')
      do
         read (888,'(i5,12e19.9e3)',end=888,err=888) kkk, planewave%px(kkk),planewave%py(kkk),planewave%pz(kkk), &
            planewave%ex(kkk),planewave%ey(kkk),planewave%ez(kkk), planewave%INCERT(kkk)
      end do
888   continue
      close(888)

      if (.not.simu_devia) then !only the main one writes it
         open(888,file='rc_EP.dat', FORM='formatted')
         do kkk=1,PlaneWave%numModes
            write (888,'(i5,12e19.9e3)') kkk, planewave%px(kkk),planewave%py(kkk),planewave%pz(kkk), &
               planewave%ex(kkk),planewave%ey(kkk),planewave%ez(kkk),planewave%INCERT(kkk)
         end do
         close(888)
      end if

   end subroutine populatePlaneWaveRC

!!!!       subroutine init_random_seed()
!!!!           use iso_fortran_env, only: int64
!!!!           implicit none
!!!!           integer, allocatable :: seed(:)
!!!!           integer :: i, n, un, istat, dt(8), pid
!!!!           integer(int64) :: t
!!!!
!!!!           call random_seed(num_procs = n)
!!!!           allocate(seed(n))
!!!!           ! First try if the OS provides a random number generator
!!!!           open(newunit=un, file="/dev/urandom", access="stream", &
!!!!                form="unformatted", action="read", status="old", iostat=istat)
!!!!           if (istat == 0) then
!!!!              read(un) seed
!!!!              close(un)
!!!!           else
!!!!              ! Fallback to XOR:ing the current time and pid. The PID is
!!!!              ! useful in case one launches multiple instances of the same
!!!!              ! program in Parallel.
!!!!              call system_clock(t)
!!!!              if (t == 0) then
!!!!                 call date_and_time(values=dt)
!!!!                 t = (dt(1) - 1970) * 365_int64 * 24 * 60 * 60 * 1000 &
!!!!                      + dt(2) * 31_int64 * 24 * 60 * 60 * 1000 &
!!!!                      + dt(3) * 24_int64 * 60 * 60 * 1000 &
!!!!                      + dt(5) * 60 * 60 * 1000 &
!!!!                      + dt(6) * 60 * 1000 + dt(7) * 1000 &
!!!!                      + dt(8)
!!!!              end if
!!!!              pid = getpid()
!!!!              t = ieor(t, int(pid, kind(t)))
!!!!              do i = 1, n
!!!!                 seed(i) = lcg(t)
!!!!              end do
!!!!           end if
!!!!           call random_seed(put=seed)
!!!!         contains
!!!!           ! This simple PRNG might not be good enough for real work, but is
!!!!           ! sufficient for seeding a better PRNG.
!!!!           function lcg(s)
!!!!             integer :: lcg
!!!!             integer(int64) :: s
!!!!             if (s == 0) then
!!!!                s = 104729
!!!!             else
!!!!                s = mod(s, 4294967296_int64)
!!!!             end if
!!!!             s = mod(s * 279470273_int64, 4294967291_int64)
!!!!             lcg = int(mod(s, int(huge(0), int64)), kind(0))
!!!!           end function lcg
!!!!         end subroutine init_random_seed

   subroutine cuentatags(this,tagtype,layoutnumber,fichin)

      character(len=*), intent(in) :: fichin
      integer(kind=4), intent(in) :: layoutnumber

      type(Parseador_t), intent(inout) :: this
      logical :: foundDuplicate
      integer(kind=4) :: numertag, i,j, k, m, tama,tama2,tama3,tama2p,tama3p,precounting,acum,thefileno
      character(len=BUFSIZE) :: tagToCheck
      type(tagtype_t) :: tagtype

      !!!caution
!!!!return !caution

      do precounting=0,1
         numertag=0
         !
         tama = (this%pecregs%nvols)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pecregs%vols(i)%tag == this%pecregs%vols(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pecregs%vols(i)%tag
         end do
         tama = (this%pecregs%nsurfs)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pecregs%surfs(i)%tag == this%pecregs%surfs(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pecregs%surfs(i)%tag
         end do
         tama = (this%pecregs%nLINS)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pecregs%lins(i)%tag == this%pecregs%lins(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pecregs%lins(i)%tag
         end do
         !
         tama = (this%pmcregs%nvols)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pmcregs%vols(i)%tag == this%pmcregs%vols(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pmcregs%vols(i)%tag
         end do
         tama = (this%pmcregs%nsurfs)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pmcregs%surfs(i)%tag == this%pmcregs%surfs(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pmcregs%surfs(i)%tag
         end do
         tama = (this%pmcregs%nLINS)
         do i = 1, tama
            numertag = numertag + 1;
            if ((i>1)) then
               if ((this%pmcregs%lins(i)%tag == this%pmcregs%lins(i-1)%tag)) then !do not increase
                  numertag=numertag-1
               end if
            end if
            if (precounting==1) tagtype%tag(numertag) = this%pmcregs%lins(i)%tag
         end do
         !
         !
         !

         tama = (this%DielRegs%nvols)
         do i = 1, tama
            tama2 = (this%DielRegs%vols(i)%n_c1P)
            tama3 = (this%DielRegs%vols(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Dielectric Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkDielectricComponentTags(this%DielRegs%vols(i), this%DielRegs%vols(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Dielectric Volume Tags')

            ! Check c2P coordinates
            call checkDielectricComponentTags(this%DielRegs%vols(i), this%DielRegs%vols(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Dielectric Volume Tags')
         end do

         ! Similar for surfaces
         tama = (this%DielRegs%nSurfs)
         do i = 1, tama
            tama2 = (this%DielRegs%surfs(i)%n_c1P)
            tama3 = (this%DielRegs%surfs(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Dielectric Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkDielectricComponentTags(this%DielRegs%surfs(i), this%DielRegs%surfs(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Dielectric Surface Tags')

            ! Check c2P coordinates
            call checkDielectricComponentTags(this%DielRegs%surfs(i), this%DielRegs%surfs(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Dielectric Surface Tags')
         end do

         ! Similar for surfaces
         tama = (this%DielRegs%nLins)
         do i = 1, tama
            tama2 = (this%DielRegs%Lins(i)%n_c1P)
            tama3 = (this%DielRegs%Lins(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Dielectric Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkDielectricComponentTags(this%DielRegs%lins(i), this%DielRegs%lins(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Dielectric Line Tags')

            ! Check c2P coordinates
            call checkDielectricComponentTags(this%DielRegs%lins(i), this%DielRegs%lins(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Dielectric Line Tags')
         end do
!
         tama = (this%animats%nvols)
         do i = 1, tama
            tama2 = (this%DielRegs%vols(i)%n_c1P)
            tama3 = (this%DielRegs%vols(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Animat Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkAnimatedComponentTags(this%aniMats%vols(i), this%aniMats%vols(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Animat Volume Tags')

            ! Check c2P coordinates
            call checkAnimatedComponentTags(this%aniMats%vols(i), this%aniMats%vols(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Animat Volume Tags')
         end do
         !
         tama = (this%animats%nSurfs)
         do i = 1, tama
            tama2 = (this%DielRegs%Surfs(i)%n_c1P)
            tama3 = (this%DielRegs%Surfs(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Animat Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkAnimatedComponentTags(this%aniMats%Surfs(i), this%aniMats%Surfs(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Animat Surface Tags')

            ! Check c2P coordinates
            call checkAnimatedComponentTags(this%aniMats%Surfs(i), this%aniMats%Surfs(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Animat Surface Tags')
         end do
         !
         tama = (this%animats%nLins)
         do i = 1, tama
            tama2 = (this%DielRegs%Lins(i)%n_c1P)
            tama3 = (this%DielRegs%Lins(i)%n_c2P)

            if ((tama2 == 0) .and. (tama3==0)) then
               call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in Animat Tags. Missing coordinates')
            end if

            ! Check c1P coordinates
            call checkAnimatedComponentTags(this%aniMats%Lins(i), this%aniMats%Lins(1:i-1), i-1, &
               'c1P', numertag, tagtype, precounting, &
               'Bug in Animat Line Tags')

            ! Check c2P coordinates
            call checkAnimatedComponentTags(this%aniMats%Lins(i), this%aniMats%Lins(1:i-1), i-1, &
               'c2P', numertag, tagtype, precounting, &
               'Bug in Animat Line Tags')
         end do
!
!
!
         tama = (this%frqdepmats%nvols)
         do i = 1, tama
            numertag = numertag + 1;
            tama2 = (this%frqdepmats%vols(i)%n_c)
            if (tama2/=0) then
               if ((i>1)) then
                  if ((this%frqdepmats%vols(i)%c(1)%tag == this%frqdepmats%vols(i-1)%c(1)%tag)) then !do not increase
                     numertag=numertag-1
                  end if
               end if
            end if
            if (precounting==1) then
               if (tama2/=0) then
                  tagtype%tag(numertag) =  this%frqdepmats%vols(i)%c(1)%tag
               else
                  call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
               end if
               do j = 1, tama2
                  if (trim(adjustl(this%frqdepmats%vols(i)%c(j)%tag)) /= trim(adjustl(tagtype%tag(numertag)))) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
                  end if
               end do
            end if
         end do
         !
         tama = (this%frqdepmats%nsurfs)
         do i = 1, tama
            numertag = numertag + 1;
            tama2 = (this%frqdepmats%surfs(i)%n_c)
            if (tama2/=0) then
               if ((i>1)) then
                  if ((this%frqdepmats%surfs(i)%c(1)%tag == this%frqdepmats%surfs(i-1)%c(1)%tag)) then !do not increase
                     numertag=numertag-1
                  end if
               end if
            end if
            if (precounting==1) then
               if (tama2/=0) then
                  tagtype%tag(numertag) =  this%frqdepmats%surfs(i)%c(1)%tag
               else
                  call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
               end if
               do j = 1, tama2
                  if (trim(adjustl(this%frqdepmats%surfs(i)%c(j)%tag)) /= trim(adjustl(tagtype%tag(numertag)))) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
                  end if
               end do
            end if
         end do
         !
         tama = (this%frqdepmats%nlins)
         do i = 1, tama
            numertag = numertag + 1;
            tama2 = (this%frqdepmats%lins(i)%n_c)
            if (tama2/=0) then
               if ((i>1)) then
                  if ((this%frqdepmats%lins(i)%c(1)%tag == this%frqdepmats%lins(i-1)%c(1)%tag)) then !do not increase
                     numertag=numertag-1
                  end if
               end if
            end if
            if (precounting==1) then
               if (tama2/=0) then
                  tagtype%tag(numertag) =  this%LossyThinSurfs%cs(i)%C(1)%tag
               else
                  call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
               end if
               do j = 1, tama2
                  if (trim(adjustl(this%frqdepmats%lins(i)%c(j)%tag)) /= trim(adjustl(tagtype%tag(numertag)))) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
                  end if
               end do
            end if
         end do
!!!
         tama = this%LossyThinSurfs%length
         do i = 1, tama
            call checkLossyTags(this%LossyThinSurfs%cs(i), &
                              this%LossyThinSurfs%cs(1:i-1), &
                              i-1, numertag, tagtype, precounting)
         end do

         tama = this%twires%n_tw
         do i=1, tama
            numertag = numertag + 1
            tama2 = this%twires%TW(i)%N_TWC
            if (tama2/=0) then
               if ((i>1)) then
                  if ((this%twires%TW(i)%TWC(1)%tag   == this%twires%TW(i-1)%TWC(1)%tag  )) then !do not increase
                     numertag=numertag-1
                  end if
               end if
            end if
            if (precounting==1) then
               if (tama2/=0) then
                  tagtype%tag(numertag) =  this%twires%TW(i)%TWC(1)%tag
               else
                  call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
               end if
               do j = 1, tama2
                  if (trim(adjustl(this%twires%TW(i)%TWC(j)%tag)) /= trim(adjustl(tagtype%tag(numertag)))) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
                  end if
               end do
            end if
         end do
#ifdef CompileWithMTLN
         block
            class(cable_t), pointer :: ptr
            do i = 1, this%mtln%n_unsh + this%mtln%n_sh
               ptr => this%mtln%cables(i)%ptr
               select type(ptr)
               type is(unshielded_multiwire_t)
                  numertag = numertag + 1
               end select
               if (precounting == 1) then
                  select type(ptr)
                  type is(unshielded_multiwire_t)
                     tagtype%tag(numertag) = this%mtln%cables(i)%ptr%tag
                  end select
               end if
            end do
         end block
#endif

         tama = this%swires%n_sw
         do i=1, tama
            numertag = numertag + 1
            tama2=this%swires%SW(i)%n_swc
            if (tama2/=0) then
               if ((i>1)) then
                  if ((this%swires%SW(i)%swc(1)%tag == this%swires%SW(i-1)%swc(1)%tag)) then !do not increase
                     numertag=numertag-1
                  end if
               end if
            end if
            if (precounting==1) then
               if (tama2/=0) then
                  tagtype%tag(numertag) =  this%swires%SW(i)%swc(1)%tag
               else
                  call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
               end if
               do j = 1,tama2
                  if (trim(adjustl(this%swires%SW(i)%swc(j)%tag)) /= trim(adjustl(tagtype%tag(numertag)))) then
                     call log_msg(LOG_FATAL, 'PREPROCESS', 'bug in tags.')
                  end if
               end do
            end if
         end do

         tama = this%tSlots%n_tg
         do i = 1, tama
            call checkThinSlotTags(this%tSlots%Tg(i), &
                                   this%tSlots%Tg(1:i-1), &
                                   i-1, numertag, tagtype, precounting)
         end do

         if (associated(this%conformalRegs%volumes)) then
            numertag = numertag + 1
            if (precounting == 1) tagtype%tag(numertag) = this%conformalRegs%volumes(1)%tag
         end if
         if (associated(this%conformalRegs%surfaces)) then
            numertag = numertag + 1
            if (precounting == 1) tagtype%tag(numertag) = this%conformalRegs%surfaces(1)%tag
         end if
!!!!!!!!!!!!!!!!!!!!!!!
         !!!!!!!!!!!!!!!!!!!
         !!!!!!!!!!!!!!!!!!!!!
         if (precounting==0) then
            tagtype%numertags = numertag
            allocate(tagtype%tag(1:numertag+1)) !one more to play with later
            tagtype%tag=''
         else !removes duplicates
            do i=1,numertag
               do j=i+1,numertag
                  if ((trim(adjustl(tagtype%tag(i)))==trim(adjustl(tagtype%tag(j))))) then
                     tagtype%tag(j)=''
                  end if
               end do
            end do
            i=1
            acum=0
            do while ((i<=numertag).and.(acum<=numertag+1))
               if (trim(adjustl(tagtype%tag(i)))=='') then
                  tagtype%tag(i:numertag)=tagtype%tag(i+1:numertag+1)
                  acum=acum+1
               else
                  i=i+1
               end if
            end do
            numertag=i-1
            tagtype%numertags = numertag
         end if
      end do !of the precounting


      return
   end subroutine cuentatags


   subroutine checkDielectricComponentTags (component, prev_components, n_prev, coord_type, numertag, tagtype, precounting, error_msg)
       type(Dielectric_t), intent(in) :: component        ! Current component
       type(Dielectric_t), intent(in) :: prev_components(:) ! Array of previous components
       integer, intent(in) :: n_prev                            ! Number of previous components
       character(len=*), intent(in) :: coord_type               ! 'c1P' or 'c2P'
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting
       character(len=*), intent(in) :: error_msg

       integer :: j, tama2

       if (coord_type == 'c1P') then
          tama2 = component%n_c1P
       else
          tama2 = component%n_c2P
       end if

       check_tags: do j = 1, tama2
          numertag = numertag + 1
          call checkDielectricTagForDuplicate(component, prev_components, n_prev, j, coord_type, numertag, tagtype, precounting, error_msg)
       end do check_tags
    end subroutine

    subroutine checkDielectricTagForDuplicate(component, prev_components, n_prev, idx, coord_type, numertag, tagtype, precounting, error_msg)
       type(Dielectric_t), intent(in) :: component
       type(Dielectric_t), intent(in) :: prev_components(:)
       integer, intent(in) :: n_prev
       integer, intent(in) :: idx
       character(len=*), intent(in) :: coord_type
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting
       character(len=*), intent(in) :: error_msg

       logical :: foundDuplicate
       character(len=BUFSIZE) :: tagToCheck
       integer :: k, m

       if (coord_type == 'c1P') then
          tagToCheck = trim(adjustl(component%c1P(idx)%tag))
       else
          tagToCheck = trim(adjustl(component%c2P(idx)%tag))
       end if

       foundDuplicate = .false.

       if (idx > 1) then
          check_current: do k = 1, idx-1
             if (coord_type == 'c1P') then
                if (tagToCheck == trim(adjustl(component%c1P(k)%tag))) then
                   foundDuplicate = .true.
                   exit check_current
                end if
             else
                if (tagToCheck == trim(adjustl(component%c2P(k)%tag))) then
                   foundDuplicate = .true.
                   exit check_current
                end if
             end if
          end do check_current
       end if

       if (.not. foundDuplicate) then
          check_previous: do m = 1, n_prev
             if (prev_components(m)%n_c1P > 0) then
                do k = 1, prev_components(m)%n_c1P
                   if (tagToCheck == trim(adjustl(prev_components(m)%c1P(k)%tag))) then
                      call log_msg(LOG_FATAL, 'PREPROCESS', trim(error_msg)//' Duplicate tag found: '//trim(tagToCheck))
                   end if
                end do
             end if

             if (prev_components(m)%n_c2P > 0) then
                do k = 1, prev_components(m)%n_c2P
                   if (tagToCheck == trim(adjustl(prev_components(m)%c2P(k)%tag))) then
                      call log_msg(LOG_FATAL, 'PREPROCESS', trim(error_msg)//' Duplicate tag found: '//trim(tagToCheck))
                   end if
                end do
             end if
          end do check_previous
       end if

       if (foundDuplicate) then
          numertag = numertag - 1
       else if (precounting == 1) then
          tagtype%tag(numertag) = tagToCheck
       end if
    end subroutine


  subroutine checkAnimatedComponentTags (component, prev_components, n_prev, coord_type, numertag, tagtype, precounting, error_msg)
       type(ANISOTROPICbody_t), intent(in) :: component        ! Current component
       type(ANISOTROPICbody_t), intent(in) :: prev_components(:) ! Array of previous components
       integer, intent(in) :: n_prev                            ! Number of previous components
       character(len=*), intent(in) :: coord_type               ! 'c1P' or 'c2P'
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting
       character(len=*), intent(in) :: error_msg

       integer :: j, tama2

       if (coord_type == 'c1P') then
          tama2 = component%n_c1P
       else
          tama2 = component%n_c2P
       end if

       check_tags: do j = 1, tama2
          numertag = numertag + 1
          call checkAnimatedTagForDuplicate(component, prev_components, n_prev, j, coord_type, numertag, tagtype, precounting, error_msg)
       end do check_tags
    end subroutine

    subroutine checkAnimatedTagForDuplicate(component, prev_components, n_prev, idx, coord_type, numertag, tagtype, precounting, error_msg)
       type(ANISOTROPICbody_t), intent(in) :: component
       type(ANISOTROPICbody_t), intent(in) :: prev_components(:)
       integer, intent(in) :: n_prev
       integer, intent(in) :: idx
       character(len=*), intent(in) :: coord_type
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting
       character(len=*), intent(in) :: error_msg

       logical :: foundDuplicate
       character(len=BUFSIZE) :: tagToCheck
       integer :: k, m

       if (coord_type == 'c1P') then
          tagToCheck = trim(adjustl(component%c1P(idx)%tag))
       else
          tagToCheck = trim(adjustl(component%c2P(idx)%tag))
       end if

       foundDuplicate = .false.

       if (idx > 1) then
          check_current: do k = 1, idx-1
             if (coord_type == 'c1P') then
                if (tagToCheck == trim(adjustl(component%c1P(k)%tag))) then
                   foundDuplicate = .true.
                   exit check_current
                end if
             else
                if (tagToCheck == trim(adjustl(component%c2P(k)%tag))) then
                   foundDuplicate = .true.
                   exit check_current
                end if
             end if
          end do check_current
       end if

       if (.not. foundDuplicate) then
          check_previous: do m = 1, n_prev
             if (prev_components(m)%n_c1P > 0) then
                do k = 1, prev_components(m)%n_c1P
                   if (tagToCheck == trim(adjustl(prev_components(m)%c1P(k)%tag))) then
                      call log_msg(LOG_FATAL, 'PREPROCESS', trim(error_msg)//' Duplicate tag found: '//trim(tagToCheck))
                   end if
                end do
             end if

             if (prev_components(m)%n_c2P > 0) then
                do k = 1, prev_components(m)%n_c2P
                   if (tagToCheck == trim(adjustl(prev_components(m)%c2P(k)%tag))) then
                      call log_msg(LOG_FATAL, 'PREPROCESS', trim(error_msg)//' Duplicate tag found: '//trim(tagToCheck))
                   end if
                end do
             end if
          end do check_previous
       end if

       if (foundDuplicate) then
          numertag = numertag - 1
       else if (precounting == 1) then
          tagtype%tag(numertag) = tagToCheck
       end if
    end subroutine

 subroutine checkLossyTags(component, prev_components, n_prev, numertag, tagtype, precounting)
       type(LossyThinSurface_t), intent(in) :: component
       type(LossyThinSurface_t), intent(in) :: prev_components(:)
       integer, intent(in) :: n_prev
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting

       integer :: j

       if (component%nc == 0) then
          call log_msg(LOG_FATAL, 'PREPROCESS', 'Bug in LossyThinSurf Tags. Missing coordinates')
       end if

       check_tags: do j = 1, component%nc
          numertag = numertag + 1
          call checkLossyTagForDuplicate(component, prev_components, n_prev, j, numertag, tagtype, precounting)
       end do check_tags
    end subroutine

    subroutine checkLossyTagForDuplicate(component, prev_components, n_prev, idx, numertag, tagtype, precounting)
       type(LossyThinSurface_t), intent(in) :: component
       type(LossyThinSurface_t), intent(in) :: prev_components(:)
       integer, intent(in) :: n_prev
       integer, intent(in) :: idx
       integer, intent(inout) :: numertag
       type(tagtype_t), intent(inout) :: tagtype
       integer, intent(in) :: precounting

       logical :: foundDuplicate
       character(len=BUFSIZE) :: tagToCheck
       integer :: k, m

       tagToCheck = trim(adjustl(component%C(idx)%tag))
       foundDuplicate = .false.

       if (idx > 1) then
          check_current: do k = 1, idx-1
             if (tagToCheck == trim(adjustl(component%C(k)%tag))) then
                foundDuplicate = .true.
                exit check_current
             end if
          end do check_current
       end if

       if ((.not. foundDuplicate) .and. (n_prev > 0)) then
          check_previous: do m = 1, n_prev
             if (prev_components(m)%nc > 0) then
                do k = 1, prev_components(m)%nc
                   if (tagToCheck == trim(adjustl(prev_components(m)%C(k)%tag))) then
                      foundDuplicate = .true.
                   end if
                end do
             end if
          end do check_previous
       end if

       if (foundDuplicate) then
          numertag = numertag - 1
       else if (precounting == 1) then
          tagtype%tag(numertag) = tagToCheck
       end if
    end subroutine

   subroutine checkThinSlotTags(component, prev_components, n_prev, numertag, tagtype, precounting)
      type(ThinSlot_t), intent(in) :: component
      type(ThinSlot_t), intent(in) :: prev_components(:)
      integer, intent(in) :: n_prev
      integer, intent(inout) :: numertag
      type(tagtype_t), intent(inout) :: tagtype
      integer, intent(in) :: precounting

      integer :: j

      ! A zero-length slot is valid input and contributes no components.
      if (component%N_tgc == 0) return

      check_tags: do j = 1, component%N_tgc
         numertag = numertag + 1
         call checkThinSlotTagForDuplicate(component, prev_components, n_prev, j, numertag, tagtype, precounting)
      end do check_tags
   end subroutine

   subroutine checkThinSlotTagForDuplicate(component, prev_components, n_prev, idx, numertag, tagtype, precounting)
      type(ThinSlot_t), intent(in) :: component
      type(ThinSlot_t), intent(in) :: prev_components(:)
      integer, intent(in) :: n_prev
      integer, intent(in) :: idx
      integer, intent(inout) :: numertag
      type(tagtype_t), intent(inout) :: tagtype
      integer, intent(in) :: precounting

      logical :: foundDuplicate
      character(len=BUFSIZE) :: tagToCheck
      integer :: k, m

      tagToCheck = trim(adjustl(component%TgC(idx)%tag))
      if (len_trim(tagToCheck) == 0) then
         ! Legacy NFDE thin gaps carry no layer tag. Keep them out of the
         ! tag list, so searchtag() returns -1 for them, as it did before
         ! the layer tag checks were introduced.
         numertag = numertag - 1
         return
      end if
      foundDuplicate = .false.

      if (idx > 1) then
         check_current: do k = 1, idx-1
            if (tagToCheck == trim(adjustl(component%TgC(k)%tag))) then
               foundDuplicate = .true.
               exit check_current
            end if
         end do check_current
      end if

      if ((.not. foundDuplicate) .and. (n_prev > 0)) then
         check_previous: do m = 1, n_prev
            if (prev_components(m)%N_tgc > 0) then
               do k = 1, prev_components(m)%N_tgc
                  if (tagToCheck == trim(adjustl(prev_components(m)%TgC(k)%tag))) then
                     foundDuplicate = .true.
                  end if
               end do
            end if
         end do check_previous
      end if

      if (foundDuplicate) then
         numertag = numertag - 1
      else if (precounting == 1) then
         tagtype%tag(numertag) = tagToCheck
      end if
   end subroutine


   function searchtag(tagtype,tag) result(numertag)


       character(len=*), intent(in) :: tag
       integer(kind=4) :: i,numertag
       type(tagtype_t), intent(in) :: tagtype

      numertag=-1
      busca: do i=1,tagtype%numertags
         if (trim(adjustl(tagtype%tag(i)))==trim(adjustl(tag))) then
            numertag=i
            exit busca
         end if
      end do busca
      return
   end function searchtag


end module Preprocess_m
