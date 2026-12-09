! D6.2 oracle driver (own program; oracle_main.F90 is not touched).
! The real upstream ridge_ice (private upstream; made public in the renamed, otherwise pristine copy
! src/d62_mechred.F90, module icepack_mechred_d62).  ncat 5, kitd 1, kcatbound 0, nslyr 1, no ponds / aerosols /
! isotopes / bio / brine, conserv_check off.
!   usage: oracle_d6_2 <icepack|cesm> [outdir]     writes d62_ridge.txt
! Row: cell kpartic kredist nilyr ndtd dt Tf aice0 rdg_conv rdg_shear | a(5) v(5) s(5) trcrn_in(ntr,5)
!      | aice0 a(5) v(5) s(5) fresh fhocn dardg1dt dardg2dt dvirdgdt opening trcrn(ntr,5)
program oracle_d6_2
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_itd,        only: icepack_init_itd
   use icepack_mechred_d62, only: ridge_ice
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, NCAT = 5, NC = 12
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u, c, kp, kr, nilyr, ntr, n, it, ndtd, ipass
   real(wp) :: hin_max(0:NCAT), hin(0:NCAT), a(NCAT), v(NCAT), s(NCAT), a1(NCAT), v1(NCAT), s1(NCAT)
   real(wp), allocatable :: trcrn(:, :), trin(:, :), base(:, :)
   integer, allocatable :: depend(:), strata(:), nts(:, :)
   real(wp) :: aice0, aice0_in, fresh, fhocn, d1, d2, dv, op, tf, dt, rhos, lf, cpi, rhoi, conv, shear

   if (command_argument_count() < 1) stop 2
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   u = open_table('d62_ridge.txt', 'cell kp kr nilyr ndtd dt Tf aice0 conv shear | a v s trcrn_in | aice0 a v s fresh fhocn d1 d2 dv op trcrn')
   do ipass = 1, 2
   do kp = 0, 1
      do kr = 0, 1
         do c = merge(1, 13, ipass == 1), merge(NC, 15, ipass == 1)
            nilyr = 7
            if (c == 5 .or. c == 6 .or. c == 11) nilyr = 4
            if (c == 9) nilyr = 1
            ntr = 2*nilyr + 2
            call init_constants(trim(cset), nilyr, kp, kr)
            call icepack_query_parameters(rhos_out=rhos, Lfresh_out=lf, cp_ice_out=cpi, rhoi_out=rhoi)
            call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nilyr, nslyr_in=1, ntrcr_in=ntr)
            call icepack_init_tracer_indices(nt_Tsfc_in=1, nt_qice_in=2, nt_qsno_in=2 + nilyr, nt_sice_in=3 + nilyr)
            call icepack_init_itd(hin_max)
            if (icepack_warnings_aborted()) stop 3
            allocate (trcrn(ntr, NCAT), trin(ntr, NCAT), base(ntr, 3), depend(ntr), strata(ntr), nts(ntr, 1))
            depend = 1; depend(1) = 0; depend(2 + nilyr) = 2
            strata = 0; nts = 0; base = 0.0_wp
            do it = 1, ntr
               base(it, depend(it) + 1) = 1.0_wp
            end do
            tf = -1.8_wp
            if (mod(c, 4) == 3) tf = -1.7_wp
            dt = 3600.0_wp
            if (mod(c, 3) == 0) dt = 900.0_wp
            ndtd = 1
            if (c == 10) ndtd = 2
            call gen_case(c, nilyr, ntr, rhos, lf, cpi, aice0_in, conv, shear, a, v, s, trcrn)
            trin = trcrn; a1 = a; v1 = v; s1 = s
            aice0 = aice0_in
            fresh = 0.25_wp; fhocn = -3.5_wp; d1 = 0.0_wp; d2 = 0.0_wp; dv = 0.0_wp; op = 0.0_wp
            hin = hin_max
            call ridge_ice(dt, ndtd, hin, conv, shear, a, trcrn, v, s, aice0, depend, base, strata, nts, kp, kr, 3.0_wp, &
                           .false., dardg1dt=d1, dardg2dt=d2, dvirdgdt=dv, opening=op, fresh=fresh, fhocn=fhocn, Tf=tf)
            if (icepack_warnings_aborted()) then
               call icepack_warnings_flush(output_unit)
               write (output_unit, '(a,3i3)') 'ABORT in case ', kp, kr, c
               stop 1
            end if
            ! fresh, fhocn go in with a nonzero start (0.25, -3.5): the table carries the increments
            write (u, '(i3,3(1x,i1),1x,i1,*(1x,a))') c, kp, kr, nilyr, ndtd, trim(f(dt)), trim(f(tf)), trim(f(aice0_in)), &
               trim(f(conv)), trim(f(shear)), &
               (trim(f(a1(n))), n = 1, NCAT), (trim(f(v1(n))), n = 1, NCAT), (trim(f(s1(n))), n = 1, NCAT), &
               ((trim(f(trin(it, n))), it = 1, ntr), n = 1, NCAT), &
               trim(f(aice0)), (trim(f(a(n))), n = 1, NCAT), (trim(f(v(n))), n = 1, NCAT), (trim(f(s(n))), n = 1, NCAT), &
               trim(f(fresh)), trim(f(fhocn)), trim(f(d1)), trim(f(d2)), trim(f(dv)), trim(f(op)), &
               ((trim(f(trcrn(it, n))), it = 1, ntr), n = 1, NCAT)
            deallocate (trcrn, trin, base, depend, strata, nts)
         end do
      end do
   end do
   end do
   close (u)
   call icepack_warnings_flush(output_unit)
   write (output_unit, '(a)') 'oracle_d6_2 tables written to '//trim(outdir)

contains

   subroutine init_constants(set, nilyr, kp, kr)
      character(len=*), intent(in) :: set
      integer, intent(in) :: nilyr, kp, kr
      call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nilyr, nslyr_in=1)
      select case (set)
      case ('icepack')
         call icepack_init_parameters(tfrz_option_in='linear_salt', kitd_in=1, kcatbound_in=0, &
                                      krdg_partic_in=kp, krdg_redist_in=kr, mu_rdg_in=3.0_wp)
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
            tfrz_option_in='linear_salt', kitd_in=1, kcatbound_in=0, &
            krdg_partic_in=kp, krdg_redist_in=kr, mu_rdg_in=3.0_wp)
      case default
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

   subroutine gen_case(c, nilyr, ntr, rhos, lf, cpi, aice0, conv, shear, a, v, s, tr)
      ! Cell c: the ice columns differ in thickness, emptiness, total area and deformation so that every branch
      ! of the ridging step is reached: overfull (no rates), open-water limiter (multi-pass), category limiter,
      ! divergence only, a single full category, thin and thick ice, snow heavy.  Draw order is part of the contract.
      integer, intent(in) :: c, nilyr, ntr
      real(wp), intent(in) :: rhos, lf, cpi
      real(wp), intent(out) :: aice0, conv, shear, a(NCAT), v(NCAT), s(NCAT), tr(ntr, NCAT)
      integer(8) :: st
      integer :: n, k
      real(wp) :: u1, u2, u3, tot, tgt, hmax
      st = lcg_next(int(c, 8)*7919_8 + 101_8)
      if (c >= 13) then        ! ice-free cells: convergence, divergence, convergence cut by the open-water limiter
         a = 0.0_wp; v = 0.0_wp; s = 0.0_wp
         aice0 = 1.0_wp; conv = 0.0_wp; shear = 0.0_wp
         if (c == 13) then; conv = 2.0e-6_wp; shear = 1.0e-6_wp; end if
         if (c == 14) aice0 = 0.97_wp
         if (c == 15) conv = 5.0e-4_wp
         tr = 0.0_wp
         do n = 1, NCAT
            st = lcg_next(st); tr(1, n) = -30.0_wp*lcg_unit(st)
            do k = 1, nilyr
               st = lcg_next(st); tr(1 + k, n) = -(2.0e8_wp + 2.0e8_wp*lcg_unit(st))
               st = lcg_next(st); tr(2 + nilyr + k, n) = 1.0_wp + 5.0_wp*lcg_unit(st)
            end do
            tr(2 + nilyr, n) = -rhos*(lf - cpi*(-5.0_wp))
         end do
         return
      end if
      tot = 0.0_wp
      hmax = 3.45_wp
      if (mod(c, 5) == 2) hmax = 9.0_wp
      do n = 1, NCAT
         st = lcg_next(st); u1 = lcg_unit(st)
         st = lcg_next(st); u2 = lcg_unit(st)
         st = lcg_next(st); u3 = lcg_unit(st)
         a(n) = 0.01_wp + u2
         v(n) = a(n)*(0.05_wp + hmax*u3*u3)
         if (u1 < 0.25_wp .and. c /= 7) then
            a(n) = 0.0_wp
            v(n) = 0.0_wp
         end if
         tot = tot + a(n)
      end do
      if (c == 7) then            ! one full category
         a = 0.0_wp; v = 0.0_wp
         a(1) = 1.0_wp; v(1) = 1.0_wp
         tot = 1.0_wp
      end if
      st = lcg_next(st); u1 = lcg_unit(st)
      select case (mod(c, 4))
      case (0); tgt = 0.82_wp + 0.15_wp*u1       ! open water left
      case (1); tgt = 1.0_wp + 0.04_wp*u1        ! overfull
      case (2); tgt = 0.9_wp + 0.1_wp*u1
      case default; tgt = 0.97_wp + 0.04_wp*u1
      end select
      if (c == 7) tgt = 1.0_wp
      if (c == 4) tgt = 1.015_wp                 ! almost no open water, overfull: the open-water limiter, two passes
      if (c == 8) tgt = 1.02_wp
      if (c == 12) tgt = 1.01_wp
      if (tot > 0.0_wp) then
         v = v*(tgt/tot)
         a = a*(tgt/tot)
      end if
      aice0 = max(1.0_wp - sum(a), 0.0_wp)
      if (c == 4) aice0 = 0.002_wp
      if (c == 8) aice0 = 0.003_wp
      if (c == 12) aice0 = 0.001_wp
      st = lcg_next(st); u2 = lcg_unit(st)
      st = lcg_next(st); u3 = lcg_unit(st)
      conv = 0.0_wp; shear = 0.0_wp
      if (mod(c, 3) /= 1) conv = 3.0e-5_wp*u2
      if (mod(c, 2) == 0) shear = 2.0e-5_wp*u3
      if (c == 4) conv = 4.0e-5_wp
      if (c == 8) then; conv = 5.0e-5_wp; shear = 2.0e-5_wp; end if
      if (c == 12) then; conv = 6.0e-5_wp; shear = 1.0e-5_wp; end if
      if (c == 3) then; conv = 0.0_wp; shear = 0.0_wp; end if   ! pure area budget
      ! tracers: Tsfc, qice(k), qsno, sice(k) (packed)
      tr = 0.0_wp
      do n = 1, NCAT
         st = lcg_next(st); tr(1, n) = -30.0_wp*lcg_unit(st)
         do k = 1, nilyr
            st = lcg_next(st); tr(1 + k, n) = -(2.0e8_wp + 2.0e8_wp*lcg_unit(st))
            st = lcg_next(st); tr(2 + nilyr + k, n) = 1.0_wp + 5.0_wp*lcg_unit(st)
         end do
         st = lcg_next(st); u1 = lcg_unit(st)
         ! snow enthalpy of T in [-25, -1] C: -rhos (cp_ice (T_melt - T) ... ) -> -(rhos*(Lf - cpi*T))
         tr(2 + nilyr, n) = -rhos*(lf - cpi*(-1.0_wp - 24.0_wp*u1))
      end do
      ! snow volume: a share of the ice area times a depth up to 0.4 m (heavier on odd cells)
      do n = 1, NCAT
         st = lcg_next(st); u1 = lcg_unit(st)
         s(n) = a(n)*0.4_wp*u1*merge(1.0_wp, 0.3_wp, mod(c, 2) == 1)
      end do
   end subroutine gen_case

end program oracle_d6_2
