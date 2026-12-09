! D6.1 oracle driver (own program; oracle_main.F90 is not touched).
! usage: oracle_d6_1 <icepack|cesm> [outdir [ncat]]   (ncat default 5, up to 8)
!   d61_params.txt, d61_inputs.txt, d61_ridge.txt (ridge_itd), d61_strength.txt (icepack_ice_strength)
program oracle_d6_1
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_mechred_d61, only: ridge_itd, icepack_ice_strength
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, nrow = 40
   integer :: ncat
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u_in, u_rd, u_st, row, kp, kr, n
   real(wp), allocatable :: aicen(:), vicen(:), apartic(:), hrmin(:), hrmax(:), hrexp(:), krdg(:)
   real(wp) :: aice, vice, aice0, aksum, strength
   real(wp) :: cp, cf, pstar, cstar, mu, puny_q
   integer :: u_pa

   if (command_argument_count() < 1) stop 2
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   ncat = 5
   if (command_argument_count() >= 3) then
      call get_command_argument(3, arg)
      read (arg, *) ncat
   end if
   allocate (aicen(ncat), vicen(ncat), apartic(0:ncat), hrmin(ncat), hrmax(ncat), hrexp(ncat), krdg(ncat))
   call execute_command_line('mkdir -p '//trim(outdir))
   call init_constants(trim(cset), 4)

   call icepack_query_parameters(Cp_out=cp, Cf_out=cf, Pstar_out=pstar, Cstar_out=cstar, mu_rdg_out=mu, puny_out=puny_q)
   u_pa = open_table('d61_params.txt', 'Cp Cf Pstar Cstar mu_rdg puny')
   write (u_pa, '(6(1x,a))') trim(f(cp)), trim(f(cf)), trim(f(pstar)), trim(f(cstar)), trim(f(mu)), trim(f(puny_q))
   close (u_pa)

   u_in = open_table('d61_inputs.txt', 'row | aice0 aicen(1:5) vicen(1:5) aice vice  [gen_col(row)]')
   u_rd = open_table('d61_ridge.txt', 'row krdg_partic krdg_redist | aksum apartic(0:5) krdg(1:5) hrmin(1:5) hrmax(1:5) hrexp(1:5)  [ridge_itd, mu_rdg=3]')
   u_st = open_table('d61_strength.txt', 'row kstrength krdg_partic krdg_redist | strength  [icepack_ice_strength, strength zeroed first]')
   do row = 0, nrow - 1
      call gen_col(row, aice0, aicen, vicen)
      aice = sum(aicen)
      vice = sum(vicen)
      write (u_in, '(i3,1x,a,*(1x,a))') row, trim(f(aice0)), (trim(f(aicen(n))), n=1, ncat), (trim(f(vicen(n))), n=1, ncat), &
         trim(f(aice)), trim(f(vice))
      do kp = 0, 1
         do kr = 0, 1
            call icepack_init_parameters(kstrength_in=1, krdg_partic_in=kp, krdg_redist_in=kr, mu_rdg_in=3.0_wp)
            call ridge_itd(aice0, aicen, vicen, kp, kr, 3.0_wp, aksum, apartic, hrmin, hrmax, hrexp, krdg)
            write (u_rd, '(i3,2(1x,i1),*(1x,a))') row, kp, kr, trim(f(aksum)), (trim(f(apartic(n))), n=0, ncat), &
               (trim(f(krdg(n))), n=1, ncat), (trim(f(hrmin(n))), n=1, ncat), (trim(f(hrmax(n))), n=1, ncat), &
               (trim(f(hrexp(n))), n=1, ncat)
            strength = 0.0_wp
            call icepack_ice_strength(aice, vice, aice0, aicen, vicen, strength)
            write (u_st, '(i3,3(1x,i1),1x,a)') row, 1, kp, kr, trim(f(strength))
         end do
      end do
      call icepack_init_parameters(kstrength_in=0, krdg_partic_in=1, krdg_redist_in=1)
      strength = 0.0_wp
      call icepack_ice_strength(aice, vice, aice0, aicen, vicen, strength)
      write (u_st, '(i3,3(1x,i1),1x,a)') row, 0, 1, 1, trim(f(strength))
   end do
   close (u_in); close (u_rd); close (u_st)
   call icepack_warnings_flush(output_unit)
   if (icepack_warnings_aborted()) stop 1
   write (output_unit, '(a)') 'oracle_d6_1 tables written to '//trim(outdir)

contains

   subroutine init_constants(set, nilyr)
      character(len=*), intent(in) :: set
      integer, intent(in) :: nilyr
      call icepack_init_tracer_sizes(ncat_in=ncat, nilyr_in=nilyr, nslyr_in=1)
      select case (set)
      case ('icepack')
         call icepack_init_parameters(tfrz_option_in='linear_salt')
      case ('cesm')
         call icepack_init_parameters( &
            secday_in=86400.0_wp, rhoi_in=0.917e3_wp, rhow_in=1.026e3_wp, &
            cp_air_in=1.00464e3_wp, cp_ice_in=2.11727e3_wp, cp_ocn_in=3.996e3_wp, &
            gravit_in=9.80616_wp, rhofresh_in=1.0e3_wp, zvir_in=cesm_zvir(), &
            vonkar_in=0.4_wp, cp_wv_in=1.810e3_wp, stefan_boltzmann_in=5.67e-8_wp, &
            Tffresh_in=273.15_wp, Lsub_in=3.337e5_wp + 2.501e6_wp, Lvap_in=2.501e6_wp, &
            Timelt_in=0.0_wp, Tsmelt_in=0.0_wp, ice_ref_salinity_in=4.0_wp, &
            depressT_in=0.054_wp, Tocnfrz_in=-34.0_wp*0.054_wp, &
            pi_in=3.14159265358979323846_wp, snowpatch_in=0.005_wp, &
            tfrz_option_in='linear_salt')
      case default
         write (output_unit, '(a)') 'unknown constant set: '//set
         stop 2
      end select
   end subroutine init_constants

   function cesm_zvir() result(z)
      real(wp) :: z, rgas, rdair, rwv
      rgas = 6.02214e26_wp*1.38065e-23_wp
      rdair = rgas/28.966_wp
      rwv = rgas/18.016_wp
      z = rwv/rdair - 1.0_wp
   end function cesm_zvir

   function f(x) result(s)
      real(wp), intent(in) :: x
      character(len=24) :: s
      write (s, '(es24.16e3)') x
   end function f

   integer function open_table(name, header)
      character(len=*), intent(in) :: name, header
      open (newunit=open_table, file=trim(outdir)//'/'//name, status='replace', action='write')
      write (open_table, '(a)') '# constants_set='//trim(cset)//'  '//header
   end function open_table

   function lcg_next(state) result(nx)
      integer(8), intent(in) :: state
      integer(8) :: nx, s, s_hi, s_lo, mid
      integer(8), parameter :: M48 = 281474976710655_8, M24 = 16777215_8
      integer(8), parameter :: A_HI = 16002380_8, A_LO = 9797421_8, C48 = 135785246851407_8
      s = iand(state, M48); s_hi = ishft(s, -24); s_lo = iand(s, M24)
      mid = iand(A_LO*s_hi + A_HI*s_lo, M24)
      nx = iand(A_LO*s_lo + ishft(mid, 24) + C48, M48)
   end function lcg_next

   function lcg_unit(state) result(u)
      integer(8), intent(in) :: state
      real(wp) :: u
      u = real(iand(state, 281474976710655_8), wp)/281474976710656.0_wp
   end function lcg_unit

   subroutine gen_col(row, aice0, aicen, vicen)
      ! Row r: ~30% of categories empty, mean thickness 0.05..3.5 m (log-ish spread), total ice
      ! area 0.15..1.15 (row 0 of each 8 exactly full, so open water is empty and the sum can
      ! exceed 1); row 39 is an empty open-ocean cell.  Draw order is part of the contract.
      integer, intent(in) :: row
      real(wp), intent(out) :: aice0, aicen(ncat), vicen(ncat)
      integer(8) :: st
      integer :: n
      real(wp) :: u1, u2, u3, tot, tgt
      st = lcg_next(int(row, 8)*104729_8 + 17_8)
      tot = 0.0_wp
      do n = 1, ncat
         st = lcg_next(st); u1 = lcg_unit(st)
         st = lcg_next(st); u2 = lcg_unit(st)
         st = lcg_next(st); u3 = lcg_unit(st)
         aicen(n) = 0.01_wp + u2
         vicen(n) = aicen(n)*(0.05_wp + 3.45_wp*u3*u3)
         if (u1 < 0.3_wp) then
            aicen(n) = 0.0_wp
            vicen(n) = 0.0_wp
         end if
         tot = tot + aicen(n)
      end do
      st = lcg_next(st); tgt = 0.15_wp + 1.0_wp*lcg_unit(st)
      if (mod(row, 8) == 0) tgt = 1.0_wp
      if (tot > 0.0_wp) then
         vicen = vicen*(tgt/tot)
         aicen = aicen*(tgt/tot)
      end if
      if (row == nrow - 1) then
         aicen = 0.0_wp
         vicen = 0.0_wp
      end if
      aice0 = max(1.0_wp - sum(aicen), 0.0_wp)
   end subroutine gen_col

end program oracle_d6_1
