integer function test_read_dispersive_materials() bind(C) result(err)
   use smbjson_m
   use smbjson_testingTools_m
   use NFDETypes_m

   implicit none

   character(len=*), parameter :: FILENAME = PATH_TO_TEST_DATA//INPUT_EXAMPLES//'dispersive_materials.fdtd.json'
   type(Parseador_t) :: pr
   type(parser_t) :: parser
   real(kind=RKIND), parameter :: TOL = 1.0e-5_RKIND
   complex(kind=CKIND), parameter :: ZERO = (0.0_CKIND, 0.0_CKIND)

   err = 0

   parser = parser_t(filename)
   pr = parser%readProblemDescription()

   call expect_eq_int(err, 4, pr%frqDepMats%nVols, 'frqDepMats should have four volumes')
   call expect_eq_int(err, 0, pr%frqDepMats%nSurfs, 'frqDepMats should have no surfaces')
   call expect_eq_int(err, 0, pr%frqDepMats%nLins, 'frqDepMats should have no lines')
   if (pr%frqDepMats%nVols /= 4) return

   ! Debye: eps_r = 2 + 3 / (1 + j*w*1ns), so b = 1/tau and a = eps0*deltaEps/tau.
   call expect_poles(err, pr%frqDepMats%Vols(1), 'water_like@debye_volume', 2.0_RKIND, &
      [cmplx(1.0e9_RKIND, 0.0_RKIND, CKIND)], &
      [cmplx(3.0e9_RKIND, 0.0_RKIND, CKIND)])

   ! Drude: eps_r = 1 - omegaP^2 / (w^2 - j*gamma*w), with poles at 0 and gamma
   ! and residues +-omegaP^2/gamma.
   call expect_poles(err, pr%frqDepMats%Vols(2), 'plasma@drude_volume', 1.0_RKIND, &
      [ZERO, cmplx(1.2e8_RKIND, 0.0_RKIND, CKIND)], &
      [cmplx(3.0e9_RKIND, 0.0_RKIND, CKIND), cmplx(-3.0e9_RKIND, 0.0_RKIND, CKIND)])

   ! Pole-residue: b = -pole and a = eps0*residue.
   call expect_poles(err, pr%frqDepMats%Vols(3), 'fitted@dispersive_volume', 2.5_RKIND, &
      [cmplx(1.0e9_RKIND, 0.0_RKIND, CKIND), cmplx(2.0e8_RKIND, -3.0e9_RKIND, CKIND), &
       cmplx(2.0e8_RKIND, 3.0e9_RKIND, CKIND)], &
      [cmplx(5.0e8_RKIND, 0.0_RKIND, CKIND), cmplx(1.0e8_RKIND, 4.0e8_RKIND, CKIND), &
       cmplx(1.0e8_RKIND, -4.0e8_RKIND, CKIND)])

   ! Constant permittivity with a Lorentz permeability: only magnetic poles,
   ! b = -pole and a = mu0*residue.
   call expect_magnetic_poles(err, pr%frqDepMats%Vols(4), 'ferrite@ferrite_volume', 4.0_RKIND, 1.5_RKIND, &
      [cmplx(1.0e8_RKIND, -9.0e8_RKIND, CKIND), cmplx(1.0e8_RKIND, 9.0e8_RKIND, CKIND)], &
      [cmplx(0.0_RKIND, -2.0e8_RKIND, CKIND), cmplx(0.0_RKIND, 2.0e8_RKIND, CKIND)])

contains
   subroutine expect_poles(err, entry, tag, epsInf, poles, relativeResidues)
      ! poles are the solver's b_k; relativeResidues are a_k / eps0.
      integer, intent(inout) :: err
      type(FreqDepenMaterial_t), intent(in) :: entry
      character(len=*), intent(in) :: tag
      real(kind=RKIND), intent(in) :: epsInf
      complex(kind=CKIND), intent(in) :: poles(:), relativeResidues(:)
      complex(kind=CKIND) :: residue
      real(kind=RKIND) :: scale
      integer :: k

      if (entry%n_c /= 1) then
         call testFails(err, tag//': entry should have one coordinate')
         return
      end if
      if (trim(entry%c(1)%tag) /= tag) call testFails(err, tag//': unexpected tag '//trim(entry%c(1)%tag))
      if (abs(entry%eps11 - epsInf*EPSILON_VACUUM) > TOL*EPSILON_VACUUM) &
         call testFails(err, tag//': unexpected high-frequency permittivity')
      if (abs(entry%mu11 - MU_VACUUM) > TOL*MU_VACUUM) &
         call testFails(err, tag//': permeability should be the vacuum value')
      if (entry%sigma11 /= 0.0_RKIND) call testFails(err, tag//': conductivity should be zero')
      if (entry%KM11 /= 0) call testFails(err, tag//': should have no magnetic poles')
      if (entry%K11 /= size(poles)) then
         call testFails(err, tag//': unexpected number of poles')
         return
      end if

      scale = maxval(abs(poles))
      do k = 1, size(poles)
         if (abs(entry%b11(k) - poles(k)) > TOL*scale) call testFails(err, tag//': unexpected pole')
         residue = EPSILON_VACUUM*relativeResidues(k)
         if (abs(entry%a11(k) - residue) > TOL*abs(residue)) call testFails(err, tag//': unexpected residue')
      end do
   end subroutine

   subroutine expect_magnetic_poles(err, entry, tag, epsInf, muInf, poles, relativeResidues)
      ! poles are the solver's bm_k; relativeResidues are am_k / mu0.
      integer, intent(inout) :: err
      type(FreqDepenMaterial_t), intent(in) :: entry
      character(len=*), intent(in) :: tag
      real(kind=RKIND), intent(in) :: epsInf, muInf
      complex(kind=CKIND), intent(in) :: poles(:), relativeResidues(:)
      complex(kind=CKIND) :: residue
      real(kind=RKIND) :: scale
      integer :: k

      if (entry%n_c /= 1) then
         call testFails(err, tag//': entry should have one coordinate')
         return
      end if
      if (trim(entry%c(1)%tag) /= tag) call testFails(err, tag//': unexpected tag '//trim(entry%c(1)%tag))
      if (abs(entry%eps11 - epsInf*EPSILON_VACUUM) > TOL*EPSILON_VACUUM) &
         call testFails(err, tag//': unexpected permittivity')
      if (abs(entry%mu11 - muInf*MU_VACUUM) > TOL*MU_VACUUM) &
         call testFails(err, tag//': unexpected high-frequency permeability')
      if (entry%K11 /= 0) call testFails(err, tag//': should have no electric poles')
      if (entry%KM11 /= size(poles)) then
         call testFails(err, tag//': unexpected number of magnetic poles')
         return
      end if

      scale = maxval(abs(poles))
      do k = 1, size(poles)
         if (abs(entry%bm11(k) - poles(k)) > TOL*scale) call testFails(err, tag//': unexpected magnetic pole')
         residue = MU_VACUUM*relativeResidues(k)
         if (abs(entry%am11(k) - residue) > TOL*abs(residue)) call testFails(err, tag//': unexpected magnetic residue')
      end do
   end subroutine
end function
