! D4.2 oracle driver: the real upstream add_new_ice (renamed copy icepack_therm_itd_d42, add_new_ice public).
! ncat 5, kitd 1, kcatbound 0, ktherm 1, no ponds / aerosols / FSD / isotopes / bgc, cpl_frazil and saltflux_option defaults.
!   usage: oracle_d4_2 <icepack|cesm> [outdir]     writes d42_new_ice.txt
! One line per case: IN = case nilyr updf sref hfm dt frzmlt Tf fresh0 fsalt0 hin1 | aicen(5) vicen(5) Tsfc(5) salinz(7) q(7,5) s(7,5)
!                    OUT = aicen(5) vicen(5) Tsfc(5) q(7,5) s(7,5) aice0 fresh fsalt frazil
! (layer arrays padded to 7 with zeros; q(k,n) k fastest.)  aice = sequential sum(aicen), aice0 = max(1-aice, 0).
program oracle_d4_2
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes, icepack_init_tracer_indices
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_itd,        only: icepack_init_itd
   use icepack_therm_shared, only: icepack_init_salinity
   use icepack_therm_itd_d42, only: add_new_ice
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, NCAT = 5, NCASE = 40
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u, c, nilyr, ntr, n, k
   real(wp) :: hin_max(0:NCAT), aicen(NCAT), vicen(NCAT), tsfc(NCAT), qi(7, NCAT), si(7, NCAT)
   real(wp) :: dt, frzmlt, tf, fresh, fsalt, fresh0, fsalt0, hfm, sref, aice, aice0, frazil, fdiag, sss, rhoi, lfresh
   real(wp) :: salinz(7), flux_bio(0), ocean_bio(0), vtarget
   logical :: updf
   real(wp), allocatable :: trcrn(:, :), sprof(:)

   if (command_argument_count() < 1) stop 2
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   u = open_table('d42_new_ice.txt', 'IN: case nilyr updf sref hfm dt frzmlt Tf fresh0 fsalt0 hin1 | aicen(5) vicen(5) Tsfc(5) salinz(7) q(7,5) s(7,5) ; '// &
                  'OUT: aicen(5) vicen(5) Tsfc(5) q(7,5) s(7,5) aice0 fresh fsalt frazil')
   do c = 1, NCASE
      nilyr = 7
      if (mod(c, 6) == 0) nilyr = 4
      if (c == 37) nilyr = 1
      ntr = 2*nilyr + 2
      call init_constants(trim(cset), nilyr)
      call icepack_init_tracer_sizes(ncat_in=NCAT, nilyr_in=nilyr, nslyr_in=1, ntrcr_in=ntr)
      call icepack_init_tracer_indices(nt_Tsfc_in=1, nt_qice_in=2, nt_qsno_in=2 + nilyr, nt_sice_in=3 + nilyr)
      call icepack_init_itd(hin_max)
      call icepack_query_parameters(rhoi_out=rhoi, Lfresh_out=lfresh)
      allocate (trcrn(ntr, NCAT), sprof(nilyr + 1))
      call icepack_init_salinity(sprof)
      salinz = 0.0_wp
      salinz(1:nilyr) = sprof(1:nilyr)
      call build(c, nilyr, hin_max, rhoi, lfresh, aicen, vicen, tsfc, qi, si, dt, vtarget, tf, hfm, updf, sref, fresh0, fsalt0)
      frzmlt = vtarget*rhoi*lfresh/dt
      if (c == 17) frzmlt = 0.0_wp
      if (c == 18) frzmlt = -35.0_wp
      call icepack_init_parameters(hfrazilmin_in=hfm, update_ocn_f_in=updf, ice_ref_salinity_in=sref)
      trcrn = 0.0_wp
      do n = 1, NCAT
         trcrn(1, n) = tsfc(n)
         trcrn(2:1 + nilyr, n) = qi(1:nilyr, n)
         trcrn(3 + nilyr:2 + 2*nilyr, n) = si(1:nilyr, n)
      end do
      aice = 0.0_wp
      do n = 1, NCAT
         aice = aice + aicen(n)
      end do
      aice0 = max(1.0_wp - aice, 0.0_wp)
      fresh = fresh0; fsalt = fsalt0; frazil = 0.0_wp; fdiag = 0.0_wp; sss = 34.0_wp
      write (u, '(i3,1x,i2,1x,i1,a)', advance='no') c, nilyr, merge(1, 0, updf), ' '//trim(f(sref))//' '//trim(f(hfm))// &
         ' '//trim(f(dt))//' '//trim(f(frzmlt))//' '//trim(f(tf))//' '//trim(f(fresh0))//' '//trim(f(fsalt0))//' '//trim(f(hin_max(1)))
      call wvec(aicen); call wvec(vicen); call wvec(tsfc); call wvec(salinz); call wvec(reshape(qi, [35])); call wvec(reshape(si, [35]))
      call add_new_ice(dt=dt, hin_max=hin_max, ktherm=1, aicen=aicen, trcrn=trcrn, vicen=vicen, aice0=aice0, aice=aice, &
                       frzmlt=frzmlt, frazil=frazil, fresh=fresh, fsalt=fsalt, Tf=tf, sss=sss, salinz=sprof, &
                       phi_init=0.75_wp, dSin0_frazil=3.0_wp, flux_bio=flux_bio, ocean_bio=ocean_bio, frazil_diag=fdiag)
      if (icepack_warnings_aborted()) then
         call icepack_warnings_flush(output_unit)
         stop 1
      end if
      qi = 0.0_wp; si = 0.0_wp
      do n = 1, NCAT
         tsfc(n) = trcrn(1, n)
         qi(1:nilyr, n) = trcrn(2:1 + nilyr, n)
         si(1:nilyr, n) = trcrn(3 + nilyr:2 + 2*nilyr, n)
      end do
      call wvec(aicen); call wvec(vicen); call wvec(tsfc); call wvec(reshape(qi, [35])); call wvec(reshape(si, [35]))
      write (u, '(a)') ' '//trim(f(aice0))//' '//trim(f(fresh))//' '//trim(f(fsalt))//' '//trim(f(frazil))
      deallocate (trcrn, sprof)
   end do
   close (u)
   call icepack_warnings_flush(output_unit)
   write (output_unit, '(a)') 'oracle_d4_2 tables written to '//trim(outdir)

contains

   subroutine wvec(v)
      real(wp), intent(in) :: v(:)
      integer :: i
      do i = 1, size(v)
         write (u, '(a)', advance='no') ' '//trim(f(v(i)))
      end do
   end subroutine wvec

   subroutine build(c, nilyr, hb, rhoi, lfresh, a, v, ts, q, s, dt, vt, tf, hfm, updf, sref, fresh0, fsalt0)
      ! Designed cases 1..24 (every branch), random cases 25..36.  vt = new-ice volume target [m] (frzmlt = vt*rhoi*Lfresh/dt).
      integer, intent(in) :: c, nilyr
      real(wp), intent(in) :: hb(0:NCAT), rhoi, lfresh
      real(wp), intent(out) :: a(NCAT), v(NCAT), ts(NCAT), q(7, NCAT), s(7, NCAT), dt, vt, tf, hfm, sref, fresh0, fsalt0
      logical, intent(out) :: updf
      integer(8) :: st
      integer :: n, k
      real(wp) :: h(NCAT), u1
      a = 0.0_wp; v = 0.0_wp; ts = 0.0_wp; q = 0.0_wp; s = 0.0_wp
      dt = 900.0_wp; hfm = 0.05_wp; updf = .true.; sref = 5.0_wp; tf = -1.8_wp; fresh0 = 0.0_wp; fsalt0 = 0.0_wp
      vt = 0.0_wp
      h = [0.3_wp, 1.0_wp, 1.9_wp, 3.5_wp, 6.0_wp]
      select case (c)
      case (1);  vt = 0.02_wp                                  ! empty cell, thin: hi0new = hfrazilmin
      case (2);  vt = 0.30_wp                                  ! empty cell, fills the lead, below hi0max
      case (3);  vt = 0.80_wp                                  ! empty cell, above hi0max, no ice: stays cat 1 thick
      case (4);  a(3) = 0.5_wp; vt = 0.40_wp                   ! overflow into existing ice
      case (5);  a = 0.2_wp; vt = 0.05_wp                      ! closed ice (aice 1.0): spread
      case (6);  a = [0.3_wp, 0.3_wp, 0.2_wp, 0.1_wp, 0.1_wp - 1.0e-12_wp]; vt = 0.03_wp   ! aice0 = 1e-12 <= puny: spread
      case (7);  a = [0.3_wp, 0.3_wp, 0.2_wp, 0.1_wp, 0.1_wp - 1.0e-8_wp]; vt = 0.9_wp     ! aice0 = 1e-8: overflow, tiny lead
      case (8);  a(2) = 0.3_wp; vt = 0.004_wp                  ! thin frazil: covers only V/hfrazilmin of the lead
      case (9);  a = [0.0_wp, 0.0_wp, 0.4_wp, 0.3_wp, 0.0_wp]; vt = 0.5_wp   ! cat 1 empty, overflow, empty cats in the spread
      case (10); a = [0.0_wp, 0.0_wp, 0.4_wp, 0.3_wp, 0.0_wp]; vt = 0.01_wp  ! cat 1 empty, thin new ice
      case (11); a(1) = 0.4_wp; ts(1) = 0.5_wp; vt = 0.001_wp ! Tsfc above 0: capped at 0 after the mean
      case (12); a(1) = 0.9_wp; vt = 0.02_wp; hfm = 0.01_wp   ! hfrazilmin sweep point 1
      case (13); a(1) = 0.9_wp; vt = 0.02_wp; hfm = 0.05_wp   ! hfrazilmin sweep point 2 (same state)
      case (14); a(1) = 0.9_wp; vt = 0.02_wp; hfm = 0.5_wp    ! hfrazilmin sweep point 3
      case (15); a(2) = 0.5_wp; vt = 0.4_wp; updf = .false.   ! overflow, update_ocn_f off
      case (16); a(3) = 0.5_wp; vt = 0.4_wp; sref = 4.0_wp; fresh0 = -2.0e-5_wp; fsalt0 = 3.0e-8_wp  ! nonzero accumulators, sref 4
      case (17); a(2) = 0.3_wp; vt = 0.2_wp                    ! frzmlt = 0 (no-op)
      case (18); a(2) = 0.3_wp; vt = 0.2_wp                    ! frzmlt < 0 (no-op)
      case (19); a = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.6_wp]; vt = 0.35_wp   ! only the thickest category present
      case (20); a(1) = 0.3_wp; vt = 0.6_wp; dt = 3600.0_wp    ! overflow, category 1 is the only ice
      case (21); a = [0.1_wp, 0.1_wp, 0.1_wp, 0.1_wp, 0.1_wp]; vt = 0.15_wp  ! half-covered, overflow at hi0max
      case (22); a(1) = 0.5_wp; vt = 0.2_wp; hfm = 0.2_wp      ! V/aice0 = 0.4 > hfm 0.2 < hi0max: ai0new = aice0
      case (23); a(1) = 0.5_wp; vt = 0.2_wp; hfm = 0.6_wp      ! hfm above hi0max: overflow branch from the floor
      case (24); a(4) = 0.7_wp; vt = 3.0e-7_wp                 ! tiny frazil
      case (37); a(2) = 0.3_wp; vt = 0.5_wp                    ! nilyr = 1, overflow
      case (38); a(1) = 5.0e-12_wp; vt = 0.9_wp                ! tiny ice: aice0 + puny >= 1, thick new ice in cat 1
      case (39); a(3) = 0.5_wp; vt = 0.4_wp                    ! overflow, category 3 has area but zero volume
      case (40); a = [0.0_wp, 0.4_wp, 0.3_wp, 0.3_wp, 0.0_wp]; vt = 0.05_wp  ! closed, category 2 area but zero volume
      case default
         st = lcg_next(int(c, 8)*104729_8 + 4242_8)
         do n = 1, NCAT
            st = lcg_next(st); u1 = lcg_unit(st)
            if (u1 > 0.3_wp) then
               st = lcg_next(st); a(n) = 0.01_wp + 0.18_wp*lcg_unit(st)
            end if
         end do
         st = lcg_next(st); vt = 10.0_wp**(-3.0_wp + 3.0_wp*lcg_unit(st))
         st = lcg_next(st); dt = 600.0_wp + 2400.0_wp*lcg_unit(st)
         st = lcg_next(st); hfm = 0.01_wp + 0.1_wp*lcg_unit(st)
         st = lcg_next(st); updf = lcg_unit(st) > 0.3_wp
         st = lcg_next(st); sref = 4.0_wp + 2.0_wp*lcg_unit(st)
         st = lcg_next(st); tf = -1.0_wp - 1.0_wp*lcg_unit(st)
         st = lcg_next(st); fresh0 = -1.0e-4_wp*lcg_unit(st)
         st = lcg_next(st); fsalt0 = 1.0e-7_wp*lcg_unit(st)
      end select
      do n = 1, NCAT
         if (a(n) > 0.0_wp) then
            if (c >= 25 .and. c <= 36) then
               st = lcg_next(int(c, 8)*7919_8 + int(n, 8)); v(n) = a(n)*(0.1_wp + 3.0_wp*lcg_unit(st))
            else
               v(n) = a(n)*h(n)
            end if
         end if
         st = lcg_next(int(c, 8)*15485863_8 + int(n, 8)*31_8)
         if (c == 39 .and. n == 3) v(n) = 0.0_wp
         if (c == 40 .and. n == 2) v(n) = 0.0_wp
         if (a(n) > 0.0_wp .and. ts(n) == 0.0_wp) then
            st = lcg_next(st); ts(n) = -30.0_wp*lcg_unit(st) - 0.1_wp
         end if
         do k = 1, nilyr
            st = lcg_next(st); q(k, n) = -4.0e8_wp + 3.0e8_wp*lcg_unit(st)
            st = lcg_next(st); s(k, n) = 0.1_wp + 5.9_wp*lcg_unit(st)
         end do
      end do
   end subroutine build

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

end program oracle_d4_2
