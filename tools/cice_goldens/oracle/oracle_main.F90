! Icepack oracle driver (one-off, NOT part of roundabout).
! Initialises Icepack parameters for one of two constant sets and writes
! reference tables (17 significant digits) for the CICE6 port's unit tests.
!
!   usage:  icepack_oracle <set> [outdir]
!           set    = icepack | cesm      (upstream defaults | CESMCOUPLED overrides)
!           outdir = directory that receives the tables (default out/<set>)
!
! To add a table: write one `subroutine table_xxx`, call it from the main body.
program icepack_oracle
   use icepack_kinds,      only: dbl_kind, int_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_itd,        only: icepack_init_itd, icepack_aggregate, aggregate_area
   use icepack_therm_itd,  only: fit_line
   use icepack_tracers,    only: icepack_init_tracer_indices
   use icepack_therm_shared, only: icepack_sea_freezing_temperature, icepack_ice_temperature, &
        icepack_snow_temperature, icepack_init_salinity, icepack_salinity_profile, &
        icepack_liquidus_temperature
   use icepack_shortwave,  only: compute_albedos, absorbed_solar
   use icepack_therm_shared, only: surface_heat_flux, dsurface_heat_flux_dTsf, adjust_enthalpy
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none

   integer, parameter :: wp = dbl_kind
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: nilyr_run
   logical :: ok

   if (command_argument_count() < 1) then
      write (output_unit, '(a)') 'usage: icepack_oracle <icepack|cesm> [outdir]'
      stop 2
   end if
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))

   nilyr_run = 4
   call init_constants(trim(cset), nilyr_run)

   call table_constants()
   call table_itd_bounds()
   call table_freezing()
   call table_salinity()
   call table_enthalpy()
   call table_shortwave()
   call table_surface_flux()
   call table_adjust_enthalpy()
   call table_itd_d51()
   call icepack_warnings_flush(output_unit)
   if (icepack_warnings_aborted()) then
      write (output_unit, '(a)') 'ICEPACK ABORTED'
      stop 1
   end if
   write (output_unit, '(a)') 'oracle tables written to '//trim(outdir)
   ok = .true.

contains

   !--------------------------------------------------------------------
   subroutine init_constants(set, nilyr)
      character(len=*), intent(in) :: set
      integer, intent(in) :: nilyr
      ! NOTE: set up the column dimensions Icepack reads from icepack_tracers
      call icepack_init_tracer_sizes(ncat_in=5, nilyr_in=nilyr, nslyr_in=1)
      select case (set)
      case ('icepack')
         ! upstream code defaults, plus the one option the plan fixes
         call icepack_init_parameters(tfrz_option_in='linear_salt')
      case ('cesm')
         ! CESMCOUPLED overrides (ice_comp_nuopc.F90, #ifdef CESMCOUPLED), values
         ! of shr_const_mod. Tocnfrz/snowpatch/depressT as in that block.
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

   !--------------------------------------------------------------------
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

   !--------------------------------------------------------------------
   subroutine table_constants()
      integer :: u
      real(wp) :: rhoi, rhos, rhow, cp_ice, cp_ocn, Lfresh, Lsub, Lvap, depressT, Tffresh, &
                  gravit, stefan, snowpatch, albocn, kappav, puny, ref_sal, Tocnfrz, saltmax, &
                  min_salin, hi_min, Timelt
      call icepack_query_parameters(rhoi_out=rhoi, rhos_out=rhos, rhow_out=rhow, &
         cp_ice_out=cp_ice, cp_ocn_out=cp_ocn, Lfresh_out=Lfresh, Lsub_out=Lsub, Lvap_out=Lvap, &
         depressT_out=depressT, Tffresh_out=Tffresh, gravit_out=gravit, &
         stefan_boltzmann_out=stefan, snowpatch_out=snowpatch, albocn_out=albocn, &
         kappav_out=kappav, puny_out=puny, ice_ref_salinity_out=ref_sal, Tocnfrz_out=Tocnfrz, &
         saltmax_out=saltmax, min_salin_out=min_salin, hi_min_out=hi_min, Timelt_out=Timelt)
      u = open_table('constants.txt', 'name value  (icepack_query_parameters after init)')
      call wc(u, 'rhoi', rhoi); call wc(u, 'rhos', rhos); call wc(u, 'rhow', rhow)
      call wc(u, 'cp_ice', cp_ice); call wc(u, 'cp_ocn', cp_ocn); call wc(u, 'Lfresh', Lfresh)
      call wc(u, 'Lsub', Lsub); call wc(u, 'Lvap', Lvap); call wc(u, 'depressT', depressT)
      call wc(u, 'Tffresh', Tffresh); call wc(u, 'gravit', gravit); call wc(u, 'stefan_boltzmann', stefan)
      call wc(u, 'snowpatch', snowpatch); call wc(u, 'albocn', albocn); call wc(u, 'kappav', kappav)
      call wc(u, 'puny', puny); call wc(u, 'ice_ref_salinity', ref_sal); call wc(u, 'Tocnfrz', Tocnfrz)
      call wc(u, 'saltmax', saltmax); call wc(u, 'min_salin', min_salin); call wc(u, 'hi_min', hi_min)
      call wc(u, 'Timelt', Timelt)
      close (u)
   end subroutine table_constants

   subroutine wc(u, n, v)
      integer, intent(in) :: u
      character(len=*), intent(in) :: n
      real(wp), intent(in) :: v
      write (u, '(a,1x,a)') n, f(v)
   end subroutine wc

   !--------------------------------------------------------------------
   subroutine table_itd_bounds()
      ! icepack_init_itd(hin_max): kcatbound -1..3 at ncat=5 (kitd=1: top = 999.9);
      ! kcatbound=0 is also listed for kitd=0 (delta-function ITD limits, hi_min floor).
      integer :: u, kc, kitd, n, nrows
      real(wp) :: hin(0:5)
      u = open_table('itd_bounds.txt', 'kcatbound kitd n hin_max(n)   [icepack_init_itd, ncat=5; '// &
                     'kcatbound=-1 defines only n=0,1]')
      do kitd = 1, 0, -1
         do kc = -1, 3
            if (kitd == 0 .and. kc /= 0) cycle
            call icepack_init_parameters(kcatbound_in=kc, kitd_in=kitd)
            hin = -999.0_wp
            call icepack_init_itd(hin)
            nrows = 5
            if (kc == -1) nrows = 1
            do n = 0, nrows
               write (u, '(i3,1x,i2,1x,i2,1x,a)') kc, kitd, n, f(hin(n))
            end do
         end do
      end do
      call icepack_init_parameters(kcatbound_in=1, kitd_in=1)
      close (u)
   end subroutine table_itd_bounds

   !--------------------------------------------------------------------
   subroutine table_freezing()
      ! icepack_sea_freezing_temperature(sss), tfrz_option='linear_salt' (= -depressT*sss);
      ! icepack_liquidus_temperature(Sin) listed alongside (ktherm=1: -depressT*Sin).
      real(wp), parameter :: sal(*) = [0.0_wp, 0.1_wp, 1.0_wp, 3.2_wp, 4.0_wp, 5.0_wp, 10.0_wp, &
                                       20.0_wp, 30.0_wp, 32.0_wp, 34.0_wp, 34.7_wp, 35.0_wp, 36.0_wp, 40.0_wp]
      integer :: u, i
      u = open_table('freezing.txt', 'S  icepack_sea_freezing_temperature(S)  icepack_liquidus_temperature(S)')
      do i = 1, size(sal)
         write (u, '(a,1x,a,1x,a)') f(sal(i)), f(icepack_sea_freezing_temperature(sal(i))), &
            f(icepack_liquidus_temperature(sal(i)))
      end do
      close (u)
   end subroutine table_freezing

   !--------------------------------------------------------------------
   subroutine table_salinity()
      ! icepack_init_salinity(sprofile) at nilyr=4, saltmax=3.2, min_salin=0.1 (defaults),
      ! and the raw profile function icepack_salinity_profile(zn) on a zn grid.
      real(wp) :: sp(5), zn
      integer :: u, k
      u = open_table('salinity_profile.txt', 'k sprofile(k)  [icepack_init_salinity, nilyr=4, '// &
                     'k=5 is the base value saltmax]')
      call icepack_init_salinity(sp)
      do k = 1, 5
         write (u, '(i3,1x,a)') k, f(sp(k))
      end do
      close (u)
      u = open_table('salinity_profile_fn.txt', 'zn icepack_salinity_profile(zn)  [no min_salin floor]')
      do k = 0, 20
         zn = real(k, wp)/20.0_wp
         write (u, '(a,1x,a)') f(zn), f(icepack_salinity_profile(zn))
      end do
      close (u)
   end subroutine table_salinity

   !--------------------------------------------------------------------
   subroutine table_enthalpy()
      ! BL99 (ktherm=1) forward enthalpy as in icepack_init_enthalpy (Tmlt = -depressT*S):
      !   qin = -rhoi*( cp_ice*(Tmlt-T) + Lfresh*(1-Tmlt/T) - cp_ocn*Tmlt )   [J/m3]
      !   qsn = -rhos*( Lfresh - cp_ice*T )
      ! inverse: icepack_ice_temperature(qin,S), icepack_snow_temperature(qsn).
      real(wp), parameter :: tt(*) = [-40.0_wp, -30.0_wp, -20.0_wp, -10.0_wp, -5.0_wp, -2.0_wp, &
                                      -1.0_wp, -0.5_wp, -0.2_wp, -0.1_wp]
      real(wp), parameter :: ss(*) = [0.1_wp, 1.0_wp, 3.2_wp, 5.0_wp, 8.0_wp, 12.0_wp]
      real(wp) :: rhoi, rhos, cp_ice, cp_ocn, Lfresh, dT, Tm, q, Tback
      integer :: u, i, j
      call icepack_query_parameters(rhoi_out=rhoi, rhos_out=rhos, cp_ice_out=cp_ice, &
                                    cp_ocn_out=cp_ocn, Lfresh_out=Lfresh, depressT_out=dT)
      u = open_table('enthalpy_ice.txt', 'T S Tmlt qin(T,S) icepack_ice_temperature(qin,S)  '// &
                     '[rows with T >= Tmlt skipped]')
      do j = 1, size(ss)
         do i = 1, size(tt)
            Tm = -dT*ss(j)
            if (tt(i) >= Tm) cycle
            q = -(rhoi*(cp_ice*(Tm - tt(i)) + Lfresh*(1.0_wp - Tm/tt(i)) - cp_ocn*Tm))
            Tback = icepack_ice_temperature(q, ss(j))
            write (u, '(5(a,1x))') f(tt(i)), f(ss(j)), f(Tm), f(q), f(Tback)
         end do
      end do
      close (u)
      u = open_table('enthalpy_snow.txt', 'T qsn(T) icepack_snow_temperature(qsn)')
      do i = 1, size(tt)
         q = -rhos*(Lfresh - cp_ice*tt(i))
         write (u, '(3(a,1x))') f(tt(i)), f(q), f(icepack_snow_temperature(q))
      end do
      close (u)
   end subroutine table_enthalpy

   !--------------------------------------------------------------------
   subroutine table_shortwave()
      ! compute_albedos(aicen,vicen,vsnon,Tsfcn, albicev,albicei,albsnowv,albsnowi,ahmax, ...)
      ! then absorbed_solar(aicen,vicen,vsnon, swvdr,swvdf,swidr,swidf, albedos..., ...)
      ! Inputs hi, hs (per ice area) -> vicen=hi*aicen, vsnon=hs*aicen. Albedo parameters
      ! are listed per set: (A) OM3-like 0.86/0.44/0.98/0.70/ahmax 0.1 and (B) the upstream
      ! code defaults. Snow albedos with hs<=puny are UNDEFINED in Icepack (intent(out)
      ! never assigned); printed as -999 here and not used (asnow=0).
      real(wp), parameter :: hh(*) = [0.0_wp, 0.01_wp, 0.05_wp, 0.1_wp, 0.3_wp, 0.5_wp, 1.0_wp, 2.5_wp]
      real(wp), parameter :: hsn(*) = [0.0_wp, 1.0e-12_wp, 0.01_wp, 0.05_wp, 0.2_wp, 1.0_wp]
      real(wp), parameter :: tsf(*) = [-30.0_wp, -5.0_wp, -1.0_wp, -0.5_wp, -0.1_wp, 0.0_wp]
      real(wp), parameter :: aic(*) = [1.0_wp, 0.5_wp]
      real(wp), parameter :: alb_par(5, 2) = reshape([0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp, &
                                                      0.78_wp, 0.36_wp, 0.98_wp, 0.70_wp, 0.3_wp], [5, 2])
      character(len=8), parameter :: pname(2) = ['om3     ', 'upstream']
      ! absorbed-solar flux sets (swvdr, swvdf, swidr, swidf)
      real(wp), parameter :: fl(4, 3) = reshape([ &
         100.0_wp, 50.0_wp, 60.0_wp, 40.0_wp, &
         300.0_wp, 0.0_wp, 200.0_wp, 0.0_wp, &
         0.0_wp, 80.0_wp, 0.0_wp, 70.0_wp], [4, 3])
      real(wp) :: a, vi, vs, ts, albicev, albicei, albsnowv, albsnowi, ahmax
      real(wp) :: alvdrni, alidrni, alvdfni, alidfni, alvdrns, alidrns, alvdfns, alidfns
      real(wp) :: alvdrn, alidrn, alvdfn, alidfn, albin, albsn
      real(wp) :: fswsfc, fswint, fswthru, fvdr, fvdf, fidr, fidf, fuvr, fuvf, fpar, fpaf
      real(wp) :: Iswabs(4), fswpenl(6)
      integer :: u, ip, ia, ih, is, it, ifl, k
      u = open_table('shortwave_ccsm3.txt', &
         'par ahmax aicen hi hs Tsfc swvdr swvdf swidr swidf | alvdfni alidfni alvdfns alidfns '// &
         'alvdfn alidfn albin albsn | fswsfc fswint fswthru fswthru_vdr fswthru_vdf Iswabs(1:4)   '// &
         '[compute_albedos(direct==diffuse), absorbed_solar; par: 1=om3 albicev/i,albsnowv/i=0.86/0.44/0.98/0.70 '// &
         'ahmax=0.1, 2=upstream 0.78/0.36/0.98/0.70 ahmax=0.3]')
      do ip = 1, 2
         albicev = alb_par(1, ip); albicei = alb_par(2, ip)
         albsnowv = alb_par(3, ip); albsnowi = alb_par(4, ip); ahmax = alb_par(5, ip)
         do ia = 1, size(aic)
          do ih = 1, size(hh)
           do is = 1, size(hsn)
            do it = 1, size(tsf)
             do ifl = 1, size(fl, 2)
               a = aic(ia); vi = hh(ih)*a; vs = hsn(is)*a; ts = tsf(it)
               ! hi=0 is outside Icepack's use (aicen>puny but vicen=0 is legal: albedo of open water)
               alvdrns = -999.0_wp; alidrns = -999.0_wp; alvdfns = -999.0_wp; alidfns = -999.0_wp
               call compute_albedos(a, vi, vs, ts, albicev, albicei, albsnowv, albsnowi, ahmax, &
                  alvdrni, alidrni, alvdfni, alidfni, alvdrns, alidrns, alvdfns, alidfns, &
                  alvdrn, alidrn, alvdfn, alidfn, albin, albsn)
               call absorbed_solar(a, vi, vs, fl(1, ifl), fl(2, ifl), fl(3, ifl), fl(4, ifl), &
                  alvdrni, alvdfni, alidrni, alidfni, alvdrns, alvdfns, alidrns, alidfns, &
                  swuvrdr=0.0_wp, swuvrdf=0.0_wp, swpardr=0.0_wp, swpardf=0.0_wp, &
                  fswsfc=fswsfc, fswint=fswint, fswthru=fswthru, fswthru_vdr=fvdr, fswthru_vdf=fvdf, &
                  fswthru_idr=fidr, fswthru_idf=fidf, fswthru_uvrdr=fuvr, fswthru_uvrdf=fuvf, &
                  fswthru_pardr=fpar, fswthru_pardf=fpaf, fswpenl=fswpenl, Iswabs=Iswabs)
               write (u, '(i1,1x,a,1x,a,1x,a,1x,a,1x,a,4(1x,a),*(1x,a))') ip, trim(f(ahmax)), trim(f(a)), &
                  trim(f(hh(ih))), trim(f(hsn(is))), trim(f(ts)), &
                  trim(f(fl(1, ifl))), trim(f(fl(2, ifl))), trim(f(fl(3, ifl))), trim(f(fl(4, ifl))), &
                  trim(f(alvdfni)), trim(f(alidfni)), trim(f(alvdfns)), trim(f(alidfns)), &
                  trim(f(alvdfn)), trim(f(alidfn)), trim(f(albin)), trim(f(albsn)), &
                  trim(f(fswsfc)), trim(f(fswint)), trim(f(fswthru)), trim(f(fvdr)), trim(f(fvdf)), &
                  (trim(f(Iswabs(k))), k = 1, 4)
             end do
            end do
           end do
          end do
         end do
      end do
      close (u)
   end subroutine table_shortwave

   !--------------------------------------------------------------------
   subroutine table_surface_flux()
      ! D2.1: surface_heat_flux + dsurface_heat_flux_dTsf (called directly) and qsat
      ! (qsat = qqqice*exp(-TTTice/TsfK), Qsfc = qsat/rhoa, dQsfc = TTTice/TsfK^2*Qsfc, as in
      ! those routines).  Columns: Tsf fsw rhoa flw potT Qa shcoef lhcoef emissivity |
      ! flwout fsens flat fsurf | dflw dsens dlat dfsurf | Qsfc dQsfc.
      real(wp), parameter :: tsf(8) = [-40.0_wp, -30.0_wp, -20.0_wp, -10.0_wp, -5.0_wp, -2.0_wp, -0.5_wp, 0.0_wp]
      !                                        fsw     rhoa    flw    potT    Qa       shcoef  lhcoef
      real(wp), parameter :: fs(7, 5) = reshape([ &
         50.0_wp, 1.30_wp, 250.0_wp, 255.0_wp, 0.0008_wp, 8.5_wp, 2.4e4_wp, &
         0.0_wp, 1.35_wp, 200.0_wp, 245.0_wp, 0.0003_wp, 3.0_wp, 8.0e3_wp, &
         300.0_wp, 1.25_wp, 320.0_wp, 275.0_wp, 0.0030_wp, 12.0_wp, 3.5e4_wp, &
         100.0_wp, 1.28_wp, 280.0_wp, 268.0_wp, 0.0015_wp, 0.5_wp, 1.2e3_wp, &
         0.0_wp, 1.40_wp, 180.0_wp, 230.0_wp, 0.0001_wp, 20.0_wp, 6.0e4_wp], [7, 5])
      real(wp) :: emis, TTT, qqq, TsfK, qsat, Qs, dQs, flwout, fsens, flat, fsurf, dflw, dsens, dlat, dfs
      integer :: u, i, j
      call icepack_query_parameters(emissivity_out=emis, TTTice_out=TTT, qqqice_out=qqq)
      u = open_table('surface_flux.txt', 'Tsf fsw rhoa flw potT Qa shcoef lhcoef emissivity | '// &
                     'flwout fsens flat fsurf | dflwout dfsens dflat dfsurf | Qsfc dQsfc_dTsf')
      do j = 1, 5
         do i = 1, 8
            call surface_heat_flux(tsf(i), fs(1, j), fs(2, j), fs(3, j), fs(4, j), fs(5, j), fs(6, j), &
                                   fs(7, j), flwout, fsens, flat, fsurf)
            call dsurface_heat_flux_dTsf(tsf(i), fs(2, j), fs(6, j), fs(7, j), dfs, dflw, dsens, dlat)
            TsfK = tsf(i) + 273.15_wp
            qsat = qqq*exp(-TTT*(1.0_wp/TsfK))
            Qs = qsat/fs(2, j)
            dQs = TTT*(1.0_wp/TsfK)*(1.0_wp/TsfK)*(qsat/fs(2, j))
            write (u, '(*(a,1x))') f(tsf(i)), f(fs(1, j)), f(fs(2, j)), f(fs(3, j)), f(fs(4, j)), &
               f(fs(5, j)), f(fs(6, j)), f(fs(7, j)), f(emis), f(flwout), f(fsens), f(flat), f(fsurf), &
               f(dflw), f(dsens), f(dlat), f(dfs), f(Qs), f(dQs)
         end do
      end do
      close (u)
   end subroutine table_surface_flux

   !--------------------------------------------------------------------
   subroutine table_adjust_enthalpy()
      ! D2.1: adjust_enthalpy (called directly), nilyr = 4 equal new layers hlyr = hn/4.
      ! Columns: hn z1(1:5) qin(1:4) | qout(1:4).  Old interfaces are hn times the
      ! cumulative sum of the weight set (z1(1) = 0, z1(5) = hn).
      real(wp), parameter :: hns(6) = [0.05_wp, 0.3_wp, 1.0_wp, 2.5_wp, 5.0e-12_wp, 0.0_wp]
      real(wp), parameter :: w(4, 6) = reshape([ &
         0.25_wp, 0.25_wp, 0.25_wp, 0.25_wp, &
         0.10_wp, 0.20_wp, 0.30_wp, 0.40_wp, &
         0.40_wp, 0.30_wp, 0.20_wp, 0.10_wp, &
         0.05_wp, 0.45_wp, 0.45_wp, 0.05_wp, &
         0.70_wp, 0.10_wp, 0.10_wp, 0.10_wp, &
         0.12_wp, 0.18_wp, 0.31_wp, 0.39_wp], [4, 6])
      real(wp), parameter :: q(4, 3) = reshape([ &
         -2.1e8_wp, -2.4e8_wp, -2.9e8_wp, -3.2e8_wp, &
         -3.0e8_wp, -3.0e8_wp, -3.0e8_wp, -3.0e8_wp, &
         -1.5e8_wp, -3.3e8_wp, -2.2e8_wp, -3.6e8_wp], [4, 3])
      real(wp) :: z1(5), z2(5), qn(4), q0(4), hn, hlyr
      integer :: u, ih, iw, iq, k
      u = open_table('adjust_enthalpy.txt', 'hn z1(1:5) qin(1:4) | qout(1:4)   nilyr=4')
      do ih = 1, 6
         do iw = 1, 6
            do iq = 1, 3
               if (iq > 1 .and. iw > 3) cycle
               hn = hns(ih)
               hlyr = hn/4.0_wp
               z1(1) = 0.0_wp
               do k = 1, 4
                  z1(k + 1) = z1(k) + hn*w(k, iw)
               end do
               z1(5) = hn
               do k = 1, 5
                  z2(k) = hlyr*real(k - 1, wp)
               end do
               q0 = q(:, iq)
               qn = q0
               call adjust_enthalpy(4, z1, z2, hlyr, hn, qn)
               write (u, '(*(a,1x))') f(hn), (f(z1(k)), k=1, 5), (f(q0(k)), k=1, 4), (f(qn(k)), k=1, 4)
            end do
         end do
      end do
      close (u)
   end subroutine table_adjust_enthalpy

   !--------------------------------------------------------------------
   ! D5.1: fit_line rows (inputs + outputs) and icepack_aggregate rows (outputs; the
   ! inputs are regenerated by the identical 48-bit LCG recipe in the test, `gen_col`).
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

   subroutine gen_col(row, aicen, vicen, vsnon, trcrn)
      ! row r: 5 categories, ~25% empty, row 30 entirely empty.  Tracer packing:
      ! 1 Tsfc, 2:5 qice, 6 qsno, 7:10 sice.  Draw order is part of the contract.
      integer, intent(in) :: row
      real(wp), intent(out) :: aicen(5), vicen(5), vsnon(5), trcrn(10, 5)
      integer(8) :: st
      integer :: n, k
      real(wp) :: u1, u2, u3, u4, u5
      st = lcg_next(int(row, 8)*7919_8 + 11_8)
      do n = 1, 5
         st = lcg_next(st); u1 = lcg_unit(st)
         st = lcg_next(st); u2 = lcg_unit(st)
         st = lcg_next(st); u3 = lcg_unit(st)
         st = lcg_next(st); u4 = lcg_unit(st)
         st = lcg_next(st); u5 = lcg_unit(st)
         aicen(n) = 0.02_wp + 0.2_wp*u2
         vicen(n) = aicen(n)*(0.1_wp + 3.0_wp*u3)
         vsnon(n) = 0.0_wp
         if (u4 >= 0.3_wp) vsnon(n) = aicen(n)*0.4_wp*u5
         st = lcg_next(st); trcrn(1, n) = -30.0_wp*lcg_unit(st)
         do k = 2, 5
            st = lcg_next(st); trcrn(k, n) = -4.0e8_wp + 3.0e8_wp*lcg_unit(st)
         end do
         st = lcg_next(st); trcrn(6, n) = -1.2e8_wp + 0.3e8_wp*lcg_unit(st)
         do k = 7, 10
            st = lcg_next(st); trcrn(k, n) = 6.0_wp*lcg_unit(st)
         end do
         if (u1 < 0.25_wp .or. row == 30) then
            aicen(n) = 0.0_wp; vicen(n) = 0.0_wp; vsnon(n) = 0.0_wp
         end if
      end do
   end subroutine gen_col

   subroutine table_itd_d51()
      integer :: u, ic, jf, row, it
      real(wp) :: hb(0:4), fr(8), a, hice, g0, g1, hl, hr
      real(wp) :: aicen(5), vicen(5), vsnon(5), trcrn(10, 5), aice, vice, vsno, aice0, trcr(10), tf
      integer :: depend(10), strata(10), nts(10, 1)
      real(wp) :: base(10, 3), ain, hin, hbl, hbr
      hb = [0.0_wp, 0.6445072168194258_wp, 1.3914334975763036_wp, 2.4701793819598885_wp, &
            4.567287918850491_wp]
      fr = [-0.1_wp, 0.0_wp, 0.15_wp, 1.0_wp/3.0_wp, 0.5_wp, 2.0_wp/3.0_wp, 0.9_wp, 1.0_wp]
      u = open_table('itd_fit_line.txt', 'aicen hice hbL hbR | g0 g1 hL hR   [fit_line, puny=1e-11]')
      row = 0
      do ic = 1, 4
         do jf = 1, size(fr)
            row = row + 1
            a = 0.03_wp + 0.017_wp*real(mod(row*7, 11), wp)
            hbl = hb(ic - 1); hbr = hb(ic)
            hice = hbl + fr(jf)*(hbr - hbl)
            call fit_line(a, hice, hbl, hbr, g0, g1, hl, hr)
            write (u, '(*(1x,a))') trim(f(a)), trim(f(hice)), trim(f(hbl)), trim(f(hbr)), &
               trim(f(g0)), trim(f(g1)), trim(f(hl)), trim(f(hr))
         end do
      end do
      ! edge rows: empty, below puny, tiny bin width, aicen == puny exactly, thick last category
      do jf = 1, 6
         select case (jf)
         case (1); ain = 0.0_wp; hin = 1.0_wp; hbl = 0.6445072168194258_wp; hbr = 1.3914334975763036_wp
         case (2); ain = 5.0e-12_wp; hin = 1.0_wp; hbl = 0.6445072168194258_wp; hbr = 1.3914334975763036_wp
         case (3); ain = 0.3_wp; hin = 1.0_wp; hbl = 1.0_wp; hbr = 1.0_wp + 5.0e-12_wp
         case (4); ain = 1.0e-11_wp; hin = 1.0_wp; hbl = 0.6445072168194258_wp; hbr = 1.3914334975763036_wp
         case (5); ain = 0.2_wp; hin = 3.0_wp; hbl = 2.4701793819598885_wp; hbr = 999.9_wp
         case (6); ain = 0.2_wp; hin = 1.0_wp; hbl = 0.0_wp; hbr = 0.6445072168194258_wp
         end select
         call fit_line(ain, hin, hbl, hbr, g0, g1, hl, hr)
         write (u, '(*(1x,a))') trim(f(ain)), trim(f(hin)), trim(f(hbl)), trim(f(hbr)), &
            trim(f(g0)), trim(f(g1)), trim(f(hl)), trim(f(hr))
      end do
      close (u)

      ! icepack_aggregate: ntrcr = 10 (Tsfc, qice x4, qsno x1, sice x4)
      call icepack_init_tracer_sizes(ncat_in=5, nilyr_in=4, nslyr_in=1, ntrcr_in=10)
      call icepack_init_tracer_indices(nt_Tsfc_in=1, nt_qice_in=2, nt_qsno_in=6, nt_sice_in=7)
      depend = [0, 1, 1, 1, 1, 2, 1, 1, 1, 1]
      strata = 0; nts = 0; base = 0.0_wp
      do it = 1, 10
         base(it, depend(it) + 1) = 1.0_wp
      end do
      tf = -1.86_wp
      u = open_table('itd_aggregate.txt', 'row | aice vice vsno aice0 trcr(1:10)   [icepack_aggregate; '// &
                     'inputs from gen_col(row) (LCG), Tf=-1.86; aggregate_area checked equal to aice/aice0 inside]')
      do row = 0, 30
         call gen_col(row, aicen, vicen, vsnon, trcrn)
         call icepack_aggregate(aicen, trcrn, vicen, vsnon, aice, trcr, vice, vsno, aice0, &
                                depend, base, strata, nts, tf)
         call aggregate_area(aicen, a, hice)
         if (a /= aice .or. hice /= aice0) stop 'aggregate_area mismatch'
         write (u, '(i3,*(1x,a))') row, trim(f(aice)), trim(f(vice)), trim(f(vsno)), trim(f(aice0)), &
            (trim(f(trcr(it))), it = 1, 10)
      end do
      close (u)

   end subroutine table_itd_d51

end program icepack_oracle
