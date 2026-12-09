! D4.3 oracle driver: the real upstream icepack_step_therm2 (public in icepack_therm_itd; shared objects unchanged).
! ncat 5, nilyr 7 / 4 / 1, nslyr 1, kitd 1, kcatbound 0, ktherm 1, saltflux_option constant, no ponds / aerosols / bio / FSD.
!   usage: oracle_d4_3 <icepack|cesm> [outdir]     writes d43_therm2.txt
! Row: case nilyr | dt Tf hfm updf sref frzmlt frain rside aice_in fresh0 fsalt0 fhocn0 meltl0 frazil0 | salinz(7)
!      | ai0(5) vi0(5) | a(5) v(5) s(5) | trcrn_in(ntr,5) | a(5) v(5) s(5) | trcrn(ntr,5) | aice aice0 fresh fsalt fhocn meltl frazil
! trcrn packed Tsfc | qice(nilyr) | qsno | sice(nilyr).  aice, aice0 are upstream's INTERMEDIATE aggregates (the step driver
! aggregates after therm2); the output state is what the test compares.
program oracle_d4_3
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_itd,        only: icepack_init_itd
   use icepack_therm_shared, only: icepack_init_salinity
   use icepack_therm_itd,  only: icepack_step_therm2
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, NCAT = 5, NC = 44
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u, c, nilyr, ntr, n, it, k
   real(wp) :: hin_max(0:NCAT), a(NCAT), v(NCAT), s(NCAT), ai0(NCAT), vi0(NCAT), tsn(NCAT)
   real(wp), allocatable :: trcrn(:, :), trin(:, :), base(:, :), sprof(:)
   integer, allocatable :: depend(:), strata(:), nts(:, :)
   logical :: first_ice(NCAT), updf
   real(wp) :: dt, tf, hfm, sref, frzmlt, frain, rside, aice_in, fresh0, fsalt0, fhocn0, meltl0, frazil0
   real(wp) :: aice, aice0, fresh, fsalt, fhocn, meltl, frazil, fdiag, fpond, rhos, lf, cpi, rhoi, vt, sss
   real(wp) :: rsiden(NCAT), salinz(7), faero(0), flux_bio(0), ocean_bio(0), tr_in_pad(1)

   if (command_argument_count() < 1) stop 2
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   u = open_table('d43_therm2.txt', 'case nilyr | dt Tf hfm updf sref frzmlt frain rside aice_in f0(5) | salinz(7) | ai0 vi0 | a v s | trcrn_in | a v s | trcrn | aice aice0 fresh fsalt fhocn meltl frazil')
   do c = 1, NC
      nilyr = 7
      if (mod(c, 6) == 0) nilyr = 4
      if (c == 18) nilyr = 4
      if (c == 19) nilyr = 1
      ntr = 2*nilyr + 2
      call init_constants(trim(cset), nilyr)
      call icepack_query_parameters(rhos_out=rhos, Lfresh_out=lf, cp_ice_out=cpi, rhoi_out=rhoi)
      call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nilyr, nslyr_in=1, ntrcr_in=ntr)
      call icepack_init_tracer_indices(nt_Tsfc_in=1, nt_qice_in=2, nt_qsno_in=2 + nilyr, nt_sice_in=3 + nilyr)
      call icepack_init_itd(hin_max)
      if (icepack_warnings_aborted()) stop 3
      allocate (trcrn(ntr, NCAT), trin(ntr, NCAT), base(ntr, 3), depend(ntr), strata(ntr), nts(ntr, 2), sprof(nilyr + 1))
      call icepack_init_salinity(sprof)
      salinz = 0.0_wp
      salinz(1:nilyr) = sprof(1:nilyr)
      depend = 1; depend(1) = 0; depend(2 + nilyr) = 2
      strata = 0; nts = 0; base = 0.0_wp
      do it = 1, ntr
         base(it, depend(it) + 1) = 1.0_wp
      end do
      call build(c, nilyr, hin_max, rhoi, lf, ai0, vi0, a, v, s, tsn, dt, vt, tf, hfm, updf, sref, rside, frain, &
                 fresh0, fsalt0, fhocn0, meltl0, frazil0)
      frzmlt = vt*rhoi*lf/dt
      if (c == 21) frzmlt = -50.0_wp
      if (c >= 25 .and. vt < 0.0_wp) frzmlt = 0.0_wp
      if (vt == 0.0_wp) frzmlt = 0.0_wp
      aice_in = sum(ai0)
      if (c == 17) aice_in = 0.0_wp
      call make_trcrn(c, nilyr, ntr, rhos, lf, cpi, tsn, trcrn)
      trin = trcrn
      call icepack_init_parameters(hfrazilmin_in=hfm, update_ocn_f_in=updf, ice_ref_salinity_in=sref)
      aice = aice_in
      aice0 = max(1.0_wp - aice, 0.0_wp)
      fresh = fresh0; fsalt = fsalt0; fhocn = fhocn0; meltl = meltl0; frazil = frazil0; fdiag = 0.0_wp; fpond = 0.0_wp
      sss = 34.0_wp
      rsiden = rside
      first_ice = .false.
      write (u, '(i3,1x,i2)', advance='no') c, nilyr
      call wvec([dt, tf, hfm, merge(1.0_wp, 0.0_wp, updf), sref, frzmlt, frain, rside, aice_in, fresh0, fsalt0, fhocn0, meltl0, frazil0])
      call wvec(salinz); call wvec(ai0); call wvec(vi0); call wvec(a); call wvec(v); call wvec(s); call wvec(reshape(trin, [ntr*NCAT]))
      call icepack_step_therm2(dt=dt, hin_max=hin_max, aicen=a, vicen=v, vsnon=s, aicen_init=ai0, vicen_init=vi0, trcrn=trcrn, &
                               aice0=aice0, aice=aice, trcr_depend=depend, trcr_base=base, n_trcr_strata=strata, nt_strata=nts, &
                               Tf=tf, sss=sss, salinz=sprof, rsiden=rsiden, meltl=meltl, frzmlt=frzmlt, frazil=frazil, &
                               frain=frain, fpond=fpond, fresh=fresh, fsalt=fsalt, fhocn=fhocn, update_ocn_f=updf, &
                               faero_ocn=faero, first_ice=first_ice, flux_bio=flux_bio, ocean_bio=ocean_bio, &
                               frazil_diag=fdiag)
      if (icepack_warnings_aborted()) then
         call icepack_warnings_flush(output_unit)
         write (output_unit, '(a,i0)') 'ABORT in case ', c
         stop 1
      end if
      call wvec(a); call wvec(v); call wvec(s); call wvec(reshape(trcrn, [ntr*NCAT]))
      call wvec([aice, aice0, fresh, fsalt, fhocn, meltl, frazil])
      write (u, '(a)') ''
      deallocate (trcrn, trin, base, depend, strata, nts, sprof)
   end do
   close (u)
   call icepack_warnings_flush(output_unit)
   write (output_unit, '(a)') 'oracle_d4_3 tables written to '//trim(outdir)

contains

   subroutine wvec(x)
      real(wp), intent(in) :: x(:)
      integer :: ii
      do ii = 1, size(x)
         write (u, '(a)', advance='no') ' '//trim(f(x(ii)))
      end do
   end subroutine wvec

   subroutine init_constants(set, nil)
      character(len=*), intent(in) :: set
      integer, intent(in) :: nil
      call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nil, nslyr_in=1)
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

   function f(x) result(sx)
      real(wp), intent(in) :: x
      character(len=24) :: sx
      write (sx, '(es24.16e3)') x
   end function f

   integer function open_table(name, header)
      character(len=*), intent(in) :: name, header
      open (newunit=open_table, file=trim(outdir)//'/'//name, status='replace', action='write')
      write (open_table, '(a)') '# constants_set='//trim(cset)//'  '//header
   end function open_table

   function lcg_next(state) result(nx)
      integer(8), intent(in) :: state
      integer(8) :: nx, ss, s_hi, s_lo, mid
      integer(8), parameter :: M48 = 281474976710655_8, M24 = 16777215_8
      integer(8), parameter :: A_HI = 16002380_8, A_LO = 9797421_8, C48 = 135785246851407_8
      ss = iand(state, M48); s_hi = ishft(ss, -24); s_lo = iand(ss, M24)
      mid = iand(A_LO*s_hi + A_HI*s_lo, M24)
      nx = iand(A_LO*s_lo + ishft(mid, 24) + C48, M48)
   end function lcg_next

   function lcg_unit(state) result(uu)
      integer(8), intent(in) :: state
      real(wp) :: uu
      uu = real(iand(state, 281474976710655_8), wp)/281474976710656.0_wp
   end function lcg_unit

   subroutine build(c, nil, hb, rhoi, lfresh, ai0, vi0, a, v, s, tsn, dt, vt, tf, hfm, updf, sref, rside, frain, &
                    fresh0, fsalt0, fhocn0, meltl0, frazil0)
      ! Designed cases 1..24 (every branch of the sequence), 25..NC random.  vt = new-ice volume target [m].
      integer, intent(in) :: c, nil
      real(wp), intent(in) :: hb(0:NCAT), rhoi, lfresh
      real(wp), intent(out) :: ai0(NCAT), vi0(NCAT), a(NCAT), v(NCAT), s(NCAT), tsn(NCAT), dt, vt, tf, hfm, sref, rside, frain
      real(wp), intent(out) :: fresh0, fsalt0, fhocn0, meltl0, frazil0
      logical, intent(out) :: updf
      real(wp) :: h(NCAT), dh(NCAT), sd(NCAT), u1, u2, u3, u4, sc, lo, hi, ttot
      integer(8) :: st
      integer :: n
      ai0 = 0.0_wp; h = 0.0_wp; dh = 0.0_wp; sd = 0.0_wp; tsn = -10.0_wp
      dt = 3600.0_wp; tf = -1.8_wp; hfm = 0.05_wp; updf = .true.; sref = 4.0_wp; rside = 0.0_wp; frain = 0.0_wp; vt = 0.0_wp
      fresh0 = 0.125_wp; fsalt0 = -0.5_wp; fhocn0 = 7.25_wp; meltl0 = 0.01_wp; frazil0 = 0.0_wp
      a = -1.0_wp; v = -1.0_wp; s = -1.0_wp
      select case (c)
      case (1)   ! calm growth, nothing crosses a bound
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = [0.02_wp, 0.02_wp, 0.02_wp, 0.02_wp, 0.0_wp]; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (2)   ! growth, remap UP
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = [0.6_wp, 0.7_wp, 0.8_wp, 0.9_wp, 0.0_wp]; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (3)   ! melt, remap DOWN
         ai0 = [0.1_wp, 0.2_wp, 0.3_wp, 0.2_wp, 0.2_wp]; h = [0.5_wp, 1.2_wp, 2.2_wp, 4.0_wp, 5.5_wp]
         dh = [-0.3_wp, -0.5_wp, -0.6_wp, -0.9_wp, -1.2_wp]; sd = [0.05_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.2_wp]
      case (4)   ! wild growth: the remap falls back, the clean-up rebins
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = [3.0_wp, 4.0_wp, 5.0_wp, 6.0_wp, 0.0_wp]; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (5)   ! wild melt: the remap falls back
         ai0 = [0.1_wp, 0.2_wp, 0.3_wp, 0.2_wp, 0.2_wp]; h = [0.5_wp, 1.2_wp, 2.2_wp, 4.0_wp, 5.5_wp]
         dh = [-0.45_wp, -1.1_wp, -2.1_wp, -3.9_wp, -5.4_wp]; sd = [0.05_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.2_wp]
      case (6)   ! new ice into open water (aice 0.6)
         ai0 = [0.2_wp, 0.2_wp, 0.1_wp, 0.1_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.01_wp; vt = 0.05_wp; sd = [0.0_wp, 0.1_wp, 0.1_wp, 0.1_wp, 0.0_wp]
      case (7)   ! new ice overflow into existing ice
         ai0 = [0.2_wp, 0.2_wp, 0.2_wp, 0.1_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.01_wp; vt = 0.6_wp; sd = [0.0_wp, 0.1_wp, 0.1_wp, 0.1_wp, 0.0_wp]
      case (8)   ! closed ice: no open water, new ice spread
         ai0 = 0.2_wp; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.5_wp, 6.0_wp]; dh = 0.01_wp; vt = 0.05_wp; sd = 0.1_wp
      case (9)   ! lateral melt only
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.02_wp; rside = 0.05_wp; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (10)  ! rside = 1: everything melts
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.02_wp; rside = 1.0_wp; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (11)  ! new ice AND lateral melt: the melt takes a share of the new ice (order)
         ai0 = [0.3_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
         dh = 0.01_wp; vt = 0.1_wp; rside = 0.1_wp
      case (12)  ! rain only, over ice
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.01_wp; frain = 2.0e-5_wp; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (13)  ! a tiny category after growth: zapped
         ai0 = [0.3_wp, 5.0e-12_wp, 0.4_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 0.9_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         dh = 0.01_wp; sd = [0.0_wp, 0.5_wp, 0.1_wp, 0.0_wp, 0.0_wp]
      case (14)  ! warm snow: zapped
         ai0 = [0.2_wp, 0.4_wp, 0.3_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         dh = 0.01_wp; sd = [0.1_wp, 0.12_wp, 0.1_wp, 0.0_wp, 0.0_wp]; tsn = [-10.0_wp, 0.5_wp, -10.0_wp, 0.0_wp, 0.0_wp]
      case (15)  ! round-off excess of the area
         ai0 = [0.4_wp, 0.3_wp, 0.3_wp + 5.0e-12_wp, 0.0_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         dh = 0.01_wp; sd = [0.0_wp, 0.1_wp, 0.2_wp, 0.0_wp, 0.0_wp]
      case (16)  ! empty cell, freezing: new ice from nothing
         vt = 0.02_wp
      case (17)  ! empty cell, frzmlt = 0: the early-out cell, rain and lateral melt on nothing
         frain = 1.0e-5_wp; rside = 0.1_wp
      case (18)  ! growth + new ice + lateral melt, nilyr 4
         ai0 = [0.2_wp, 0.2_wp, 0.15_wp, 0.1_wp, 0.0_wp]; h = [0.4_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = [0.5_wp, 0.4_wp, 0.3_wp, 0.2_wp, 0.0_wp]; vt = 0.08_wp; rside = 0.03_wp; frain = 1.0e-5_wp
         sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.2_wp, 0.0_wp]
      case (19)  ! nilyr 1, growth with remap
         ai0 = [0.3_wp, 0.3_wp, 0.2_wp, 0.0_wp, 0.0_wp]; h = [0.5_wp, 1.2_wp, 2.2_wp, 0.0_wp, 0.0_wp]
         dh = [0.4_wp, 0.5_wp, 0.5_wp, 0.0_wp, 0.0_wp]; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.0_wp, 0.0_wp]
      case (20)  ! category 1 melts below hi_min: area loss, volume conserved
         ai0 = [0.3_wp, 0.3_wp, 0.2_wp, 0.0_wp, 0.0_wp]; h = [0.2_wp, 1.0_wp, 1.9_wp, 0.0_wp, 0.0_wp]
         dh = [-0.195_wp, -0.2_wp, -0.2_wp, 0.0_wp, 0.0_wp]; sd = [0.0_wp, 0.1_wp, 0.15_wp, 0.0_wp, 0.0_wp]
      case (21)  ! frzmlt < 0: no new ice
         ai0 = [0.2_wp, 0.3_wp, 0.25_wp, 0.15_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = -0.05_wp; vt = 0.2_wp
      case (22)  ! thin frazil: hfrazilmin bounds the new area
         ai0 = [0.0_wp, 0.3_wp, 0.3_wp, 0.3_wp, 0.0_wp]; h = [0.0_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.0_wp; vt = 0.004_wp
      case (23)  ! update_ocn_f off
         ai0 = [0.2_wp, 0.2_wp, 0.1_wp, 0.1_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.01_wp; vt = 0.3_wp; updf = .false.
      case (24)  ! reference salinity 5, lateral melt and new ice
         ai0 = [0.2_wp, 0.2_wp, 0.1_wp, 0.1_wp, 0.0_wp]; h = [0.3_wp, 1.0_wp, 1.9_wp, 3.2_wp, 0.0_wp]
         dh = 0.02_wp; vt = 0.1_wp; rside = 0.2_wp; sref = 5.0_wp; sd = [0.0_wp, 0.1_wp, 0.1_wp, 0.1_wp, 0.0_wp]
      case default   ! random cells
         st = lcg_next(int(c, 8)*7919_8 + 4321_8)
         ttot = 0.0_wp
         st = lcg_next(st); sc = 0.2_wp + 2.8_wp*lcg_unit(st)         ! growth-rate scale [m per step]
         do n = 1, NCAT
            st = lcg_next(st); u1 = lcg_unit(st)
            st = lcg_next(st); u2 = lcg_unit(st)
            st = lcg_next(st); u3 = lcg_unit(st)
            st = lcg_next(st); u4 = lcg_unit(st)
            if (u1 < 0.75_wp) then
               ai0(n) = 0.02_wp + 0.25_wp*u2
               lo = hb(n - 1); hi = min(hb(n), 8.0_wp)
               h(n) = lo + (hi - lo)*(0.05_wp + 0.9_wp*u3)
               dh(n) = sc*0.3_wp*(u4 - 0.45_wp)
               st = lcg_next(st)
               if (lcg_unit(st) > 0.3_wp) then
                  st = lcg_next(st); sd(n) = 0.3_wp*lcg_unit(st)
               end if
               st = lcg_next(st); u1 = lcg_unit(st)
               if (u1 < 0.15_wp) then
                  tsn(n) = 0.3_wp + 2.0_wp*lcg_unit(st)
               else
                  tsn(n) = -30.0_wp*lcg_unit(st)
               end if
               ttot = ttot + ai0(n)
            end if
         end do
         if (ttot > 1.0_wp) ai0 = ai0/ttot*(1.0_wp - 1.0e-12_wp*mod(c, 3))
         st = lcg_next(st); u1 = lcg_unit(st)
         if (u1 < 0.6_wp) then
            st = lcg_next(st); vt = 10.0_wp**(-3.0_wp + 2.8_wp*lcg_unit(st))
         end if
         st = lcg_next(st); u1 = lcg_unit(st)
         if (u1 < 0.5_wp) then
            st = lcg_next(st); rside = 0.3_wp*lcg_unit(st)
         end if
         st = lcg_next(st); u1 = lcg_unit(st)
         if (u1 < 0.5_wp) then
            st = lcg_next(st); frain = 5.0e-5_wp*lcg_unit(st)
         end if
         st = lcg_next(st); dt = 900.0_wp + 3300.0_wp*lcg_unit(st)
         st = lcg_next(st); hfm = 0.01_wp + 0.1_wp*lcg_unit(st)
         st = lcg_next(st); updf = lcg_unit(st) > 0.25_wp
         st = lcg_next(st); sref = 4.0_wp + 2.0_wp*lcg_unit(st)
         st = lcg_next(st); tf = -1.0_wp - 1.0_wp*lcg_unit(st)
         st = lcg_next(st); fresh0 = -1.0e-4_wp + 2.0e-4_wp*lcg_unit(st)
         st = lcg_next(st); fsalt0 = -1.0e-7_wp + 2.0e-7_wp*lcg_unit(st)
         st = lcg_next(st); fhocn0 = -20.0_wp + 40.0_wp*lcg_unit(st)
      end select
      do n = 1, NCAT
         vi0(n) = ai0(n)*h(n)
         a(n) = ai0(n)
         v(n) = 0.0_wp
         s(n) = 0.0_wp
         if (ai0(n) > 0.0_wp) then
            v(n) = a(n)*max(h(n) + dh(n), 0.002_wp)
            s(n) = a(n)*sd(n)
            if (c == 13 .and. n == 2) then
               v(n) = 2.0e-12_wp; s(n) = 1.0e-12_wp
            end if
         end if
      end do
   end subroutine build

   subroutine make_trcrn(c, nil, ntr, rhos, lf, cpi, tsn, trcrn)
      integer, intent(in) :: c, nil, ntr
      real(wp), intent(in) :: rhos, lf, cpi, tsn(NCAT)
      real(wp), intent(out) :: trcrn(ntr, NCAT)
      integer(8) :: st
      integer :: n, k
      st = lcg_next(int(c, 8)*104729_8 + 17_8)
      do n = 1, NCAT
         trcrn(1, n) = -5.0_wp
         do k = 1, nil
            trcrn(1 + k, n) = -(2.0e8_wp + 1.0e7_wp*real(k, wp))
            trcrn(2 + nil + k, n) = 3.0_wp + 0.2_wp*real(k, wp)
         end do
         trcrn(2 + nil, n) = -rhos*(lf - cpi*tsn(n))
         if (c > 24) then   ! random tracers
            st = lcg_next(st); trcrn(1, n) = -30.0_wp*lcg_unit(st)
            do k = 1, nil
               st = lcg_next(st); trcrn(1 + k, n) = -4.0e8_wp + 3.0e8_wp*lcg_unit(st)
               st = lcg_next(st); trcrn(2 + nil + k, n) = 0.1_wp + 5.9_wp*lcg_unit(st)
            end do
         end if
      end do
   end subroutine make_trcrn

end program oracle_d4_3
