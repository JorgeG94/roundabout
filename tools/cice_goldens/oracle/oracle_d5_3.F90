! D5.3 oracle driver: the real upstream cleanup_itd (public in icepack_itd; the shared objects are used unchanged).
! ncat 5, nilyr 7 / 4, nslyr 1, kitd 1, kcatbound 0, ktherm 1, saltflux_option constant, no ponds / aerosols / bio.
!   usage: oracle_d5_3 <icepack|cesm> [outdir]     writes d53_cleanup.txt
! Row: case nilyr dt Tf fresh0 fsalt0 fhocn0 | a(5) v(5) s(5) trcrn_in(ntr,5) | a(5) v(5) s(5) aice aice0 fresh fsalt fhocn trcrn(ntr,5)
program oracle_d5_3
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_itd,        only: icepack_init_itd, cleanup_itd
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, NCAT = 5, NC = 40
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u, c, nilyr, ntr, n, it, k
   real(wp) :: hin_max(0:NCAT), a(NCAT), v(NCAT), s(NCAT), a1(NCAT), v1(NCAT), s1(NCAT)
   real(wp), allocatable :: trcrn(:, :), trin(:, :), base(:, :)
   integer, allocatable :: depend(:), strata(:), nts(:, :)
   logical :: first_ice(NCAT)
   real(wp) :: aice, aice0, fresh, fsalt, fhocn, f0(3), tf, dt, rhos, lf, cpi, rhoi

   if (command_argument_count() < 1) stop 2
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   u = open_table('d53_cleanup.txt', 'case nilyr dt Tf f0(3) | a v s trcrn_in | a v s aice aice0 fresh fsalt fhocn trcrn')
   do c = 1, NC
      nilyr = 7
      if (mod(c, 5) == 0) nilyr = 4
      ntr = 2*nilyr + 2
      call init_constants(trim(cset), nilyr)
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
      dt = 3600.0_wp
      if (mod(c, 3) == 0) dt = 900.0_wp
      call gen_case(c, nilyr, ntr, rhos, lf, cpi, a, v, s, trcrn)
      f0 = [0.125_wp, -0.5_wp, 7.25_wp]
      trin = trcrn; a1 = a; v1 = v; s1 = s
      fresh = f0(1); fsalt = f0(2); fhocn = f0(3)
      aice = sum(a); aice0 = max(1.0_wp - aice, 0.0_wp)
      first_ice = .false.
      call cleanup_itd(dt, hin_max, a, trcrn, v, s, aice0, aice, .false., .false., first_ice, depend, base, strata, nts, &
                       fresh=fresh, fsalt=fsalt, fhocn=fhocn, Tf=tf)
      if (icepack_warnings_aborted()) then
         call icepack_warnings_flush(output_unit)
         write (output_unit, '(a,i0)') 'ABORT in case ', c
         stop 1
      end if
      write (u, '(i3,1x,i2,*(1x,a))') c, nilyr, trim(f(dt)), trim(f(tf)), (trim(f(f0(n))), n = 1, 3), &
         (trim(f(a1(n))), n = 1, NCAT), (trim(f(v1(n))), n = 1, NCAT), (trim(f(s1(n))), n = 1, NCAT), &
         ((trim(f(trin(it, n))), it = 1, ntr), n = 1, NCAT), &
         (trim(f(a(n))), n = 1, NCAT), (trim(f(v(n))), n = 1, NCAT), (trim(f(s(n))), n = 1, NCAT), &
         trim(f(aice)), trim(f(aice0)), trim(f(fresh)), trim(f(fsalt)), trim(f(fhocn)), &
         ((trim(f(trcrn(it, n))), it = 1, ntr), n = 1, NCAT)
      deallocate (trcrn, trin, base, depend, strata, nts)
   end do
   close (u)
   call icepack_warnings_flush(output_unit)
   write (output_unit, '(a)') 'oracle_d5_3 tables written to '//trim(outdir)

contains

   subroutine init_constants(set, nilyr)
      character(len=*), intent(in) :: set
      integer, intent(in) :: nilyr
      call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nilyr, nslyr_in=1)
      select case (set)
      case ('icepack')
         call icepack_init_parameters(tfrz_option_in='linear_salt', kitd_in=1, kcatbound_in=0)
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
            tfrz_option_in='linear_salt', kitd_in=1, kcatbound_in=0)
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

   subroutine gen_case(c, nilyr, ntr, rhos, lf, cpi, a, v, s, trcrn)
      ! Category state and packed tracers of case c.  Default tracers: Tsfc -5, qice(k) = -(2.0e8 + 1e7 k), sice(k) = 3 + 0.2 k,
      ! qsno = snow enthalpy of -10 degC.  Cases 1-20 are hand-built branch coverers, 21-40 random.
      integer, intent(in) :: c, nilyr, ntr
      real(wp), intent(in) :: rhos, lf, cpi
      real(wp), intent(out) :: a(NCAT), v(NCAT), s(NCAT), trcrn(ntr, NCAT)
      real(wp) :: hb(0:NCAT), h(NCAT), tsn(NCAT), sc, u1, u2, u3, u4, ttot, aa, lo, hi, f1
      integer(8) :: st
      integer :: n, k
      a = 0.0_wp; v = 0.0_wp; s = 0.0_wp; h = 0.0_wp; tsn = -10.0_wp
      hb = [0.0_wp, 0.6445072168194258_wp, 1.3914334975763036_wp, 2.4701793819598885_wp, 4.567287918850491_wp, 999.9_wp]
      select case (c)
      case (1)   ! clean, in bins: no-op
         a = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         s = a*[0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (2)   ! tiny category below puny with volume and snow
         a = [0.3_wp, 5.0e-12_wp, 0.4_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 0.9_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; v(2) = 2.0e-12_wp; s = [0.0_wp, 1.0e-12_wp, 0.04_wp, 0.0_wp, 0.0_wp]
      case (3)   ! tiny area with no volume and no snow
         a = [0.3_wp, 0.4_wp, 7.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
         v = a*h
      case (4)   ! slightly negative area with volume
         a = [0.3_wp, 0.4_wp, -4.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
         v = a*h; v(3) = 3.0e-12_wp; s(3) = -1.0e-12_wp
      case (5)   ! residual cell: aice < itd_area_min, all categories zapped
         a = [3.0e-12_wp, 0.0_wp, 4.0e-12_wp, 0.0_wp, 0.0_wp]; v = [1.0e-12_wp, 0.0_wp, 6.0e-12_wp, 0.0_wp, 0.0_wp]
         s = [0.0_wp, 0.0_wp, 2.0e-12_wp, 0.0_wp, 0.0_wp]
      case (6)   ! empty cell, all zero: tracers normalised only
         continue
      case (7)   ! aice slightly above 1: round-off scaling
         a = [0.4_wp, 0.3_wp, 0.3_wp + 5.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.0_wp, 0.1_wp, 0.2_wp, 0.0_wp, 0.0_wp]
      case (8)   ! round-off excess AND a zapped tiny category (stale-aice quirk)
         a = [3.0e-12_wp, 0.5_wp, 0.5_wp + 2.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.1_wp, 0.1_wp, 0.2_wp, 0.0_wp, 0.0_wp]
      case (9)   ! snow above freezing in category 2
         a = [0.2_wp, 0.4_wp, 0.3_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.1_wp, 0.12_wp, 0.1_wp, 0.0_wp, 0.0_wp]; tsn = [-10.0_wp, 0.5_wp, -10.0_wp, 0.0_wp, 0.0_wp]
      case (10)  ! snow colder than -100 degC in category 1
         a = [0.2_wp, 0.4_wp, 0.3_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.1_wp, 0.12_wp, 0.1_wp, 0.0_wp, 0.0_wp]; tsn = [-120.0_wp, -10.0_wp, -10.0_wp, 0.0_wp, 0.0_wp]
      case (11)  ! snow thinner than hs_min with a warm enthalpy: judged on the reference enthalpy, not zapped
         a = [0.2_wp, 0.4_wp, 0.3_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[5.0e-5_wp, 0.12_wp, 0.1_wp, 0.0_wp, 0.0_wp]; tsn = [5.0_wp, -10.0_wp, -10.0_wp, 0.0_wp, 0.0_wp]
      case (12)  ! out of bin: category 1 too thick (moves up), category 3 too thin (moves down)
         a = [0.2_wp, 0.2_wp, 0.3_wp, 0.0_wp, 0.0_wp]; h = [1.0_wp, 1.0_wp, 0.5_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.1_wp, 0.12_wp, 0.1_wp, 0.0_wp, 0.0_wp]
      case (13)  ! out of bin chain: category 2 above bin 3, category 4 below bin 4 and a tiny category
         a = [0.1_wp, 0.2_wp, 0.1_wp, 0.3_wp, 6.0e-12_wp]; h = [0.3_wp, 3.0_wp, 1.9_wp, 1.0_wp, 4.0_wp]
         v = a*h; s = a*[0.0_wp, 0.12_wp, 0.1_wp, 0.2_wp, 0.1_wp]
      case (14)  ! snow on a category with no ice area (zap_category with snow only)
         a = [0.3_wp, 0.4_wp, 0.0_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = [0.0_wp, 0.0_wp, 1.0e-3_wp, 0.0_wp, 0.0_wp]
      case (15)  ! two snow zaps at once, a thick category
         a = [0.1_wp, 0.2_wp, 0.1_wp, 0.1_wp, 0.3_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.5_wp, 6.0_wp]
         v = a*h; s = a*[0.1_wp, 0.12_wp, 0.1_wp, 0.1_wp, 0.2_wp]; tsn = [-10.0_wp, 0.2_wp, -10.0_wp, -150.0_wp, -10.0_wp]
      case (16)  ! full ice cover exactly 1, no excess
         a = [0.2_wp, 0.2_wp, 0.2_wp, 0.2_wp, 0.2_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.5_wp, 6.0_wp]
         v = a*h; s = a*0.1_wp
      case (17)  ! aice slightly below the area minimum but above puny: all zapped
         a = [4.0e-12_wp, 6.0e-12_wp, 0.0_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*0.2_wp
      case (18)  ! excess with snow, nothing else
         a = [0.3_wp, 0.35_wp, 0.35_wp + 8.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         v = a*h; s = a*[0.2_wp, 0.2_wp, 0.2_wp, 0.0_wp, 0.0_wp]
      case (19)  ! single thick category in the last bin boundary region
         a = [0.0_wp, 0.0_wp, 0.0_wp, 0.5_wp, 0.5_wp]; h = [0.0_wp, 0.0_wp, 0.0_wp, 5.0_wp, 4.0_wp]
         v = a*h; s = a*0.1_wp
      case (20)  ! category 5 too thin for its bin
         a = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.6_wp]; h = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.5_wp]
         v = a*h; s = a*0.05_wp
      case default   ! random cells
         st = lcg_next(int(c, 8)*7919_8 + 13_8)
         ttot = 0.0_wp
         st = lcg_next(st); sc = 0.3_wp + 0.7_wp*lcg_unit(st)
         do n = 1, NCAT
            st = lcg_next(st); u1 = lcg_unit(st)
            st = lcg_next(st); u2 = lcg_unit(st)
            st = lcg_next(st); u3 = lcg_unit(st)
            st = lcg_next(st); u4 = lcg_unit(st)
            if (u1 < 0.75_wp) then
               aa = 0.02_wp + 0.25_wp*u2
               a(n) = aa
               if (u4 < 0.4_wp) then      ! thickness anywhere (possibly out of bin)
                  h(n) = 0.05_wp + 6.0_wp*u3
               else
                  lo = hb(n - 1); hi = min(hb(n), 8.0_wp)
                  h(n) = lo + (hi - lo)*(0.05_wp + 0.9_wp*u3)
               end if
               v(n) = a(n)*h(n)
               st = lcg_next(st)
               if (lcg_unit(st) > 0.3_wp) then
                  st = lcg_next(st); s(n) = a(n)*0.4_wp*lcg_unit(st)
               end if
               st = lcg_next(st); f1 = lcg_unit(st)
               if (f1 < 0.2_wp) then
                  tsn(n) = 0.3_wp + 2.0_wp*lcg_unit(st)        ! too warm
               else if (f1 < 0.3_wp) then
                  tsn(n) = -130.0_wp                           ! too cold
               else
                  tsn(n) = -30.0_wp*lcg_unit(st)
               end if
            else if (u1 < 0.9_wp) then     ! tiny category
               a(n) = 1.0e-11_wp*(u2 - 0.2_wp)
               v(n) = 1.0e-11_wp*u3
               s(n) = 1.0e-12_wp*u4
            end if
            ttot = ttot + a(n)
         end do
         if (ttot > 1.0_wp) then
            a = a/ttot*(1.0_wp - 2.0e-12_wp*mod(c, 3))
            v = v/ttot*(1.0_wp - 2.0e-12_wp*mod(c, 3))
         end if
      end select
      if (c <= 20) then
         where (a > 1.0e-3_wp) v = v   ! (no-op; keeps v as set)
      end if
      st = lcg_next(int(c, 8)*104729_8 + 17_8)
      do n = 1, NCAT
         trcrn(1, n) = -5.0_wp
         do k = 1, nilyr
            trcrn(1 + k, n) = -(2.0e8_wp + 1.0e7_wp*real(k, wp))
            trcrn(2 + nilyr + k, n) = 3.0_wp + 0.2_wp*real(k, wp)
         end do
         trcrn(2 + nilyr, n) = -rhos*(lf - cpi*tsn(n))
         if (c > 20) then   ! random tracers
            st = lcg_next(st); trcrn(1, n) = -30.0_wp*lcg_unit(st)
            do k = 1, nilyr
               st = lcg_next(st); trcrn(1 + k, n) = -4.0e8_wp + 3.0e8_wp*lcg_unit(st)
               st = lcg_next(st); trcrn(2 + nilyr + k, n) = 6.0_wp*lcg_unit(st)
            end do
         end if
      end do
   end subroutine gen_case

end program oracle_d5_3
