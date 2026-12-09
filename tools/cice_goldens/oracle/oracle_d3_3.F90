! Oracle driver for D3.3: the real upstream thickness_changes and conservation_check_vthermo, called through
! the renamed copy icepack_therm_vertical_d33 (see BUILD_NOTES.md).  ktherm = 1, snwgrain off.
!   usage: oracle_d3_3 <icepack|cesm> [outdir]
program oracle_d3_3
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes
   use icepack_therm_shared, only: l_brine, ferrmax
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush, icepack_warnings_clear, icepack_warnings_setabort
   use icepack_therm_vertical_d33, only: thickness_changes, conservation_check_vthermo
   use, intrinsic :: iso_fortran_env, only: output_unit, int64
   implicit none

   integer, parameter :: wp = dbl_kind
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer(int64) :: seed

   if (command_argument_count() < 1) then
      write (output_unit, '(a)') 'usage: oracle_d3_3 <icepack|cesm> [outdir]'
      stop 2
   end if
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   seed = 20261114_int64
   call init_constants(trim(cset), 4)
   l_brine = .true.

   call table_thick()
   call table_check()
   write (output_unit, '(a)') 'oracle_d3_3 tables written to '//trim(outdir)

contains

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

   !--------------------------------------------------------------------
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

   function urand() result(u)
      ! Park-Miller minimal standard generator, uniform in (0,1)
      real(wp) :: u
      seed = mod(16807_int64*seed, 2147483647_int64)
      u = real(seed, wp)/2147483647.0_wp
   end function urand

   function uni(a, b) result(x)
      real(wp), intent(in) :: a, b
      real(wp) :: x
      x = a + (b - a)*urand()
   end function uni

   subroutine setrow(u, x, n)
      integer, intent(in) :: u, n
      real(wp), intent(in) :: x(n)
      integer :: i
      write (u, '(*(a,1x))') (f(x(i)), i=1, n)
   end subroutine setrow

   integer function nil_of(i)
      integer, intent(in) :: i
      integer, parameter :: g(5) = [4, 7, 1, 2, 8]
      nil_of = g(1 + mod(i - 1, 5))
   end function nil_of

   ! unequal random layer thicknesses summing to htot
   subroutine rand_dz(n, htot, dz)
      integer, intent(in) :: n
      real(wp), intent(in) :: htot
      real(wp), intent(out) :: dz(8)
      real(wp) :: w(8), sw
      integer :: k
      dz = 0.0_wp
      sw = 0.0_wp
      do k = 1, n
         w(k) = uni(0.2_wp, 1.8_wp)
         sw = sw + w(k)
      end do
      do k = 1, n
         dz(k) = htot*w(k)/sw
      end do
   end subroutine rand_dz


   subroutine table_thick()
      ! columns (inputs): nilyr l_brine dt Tbot fbot flatn fsurfn fcondtopn fcondbotn fsnow zSin_bot hin hsn hilyr hslyr
      !   zqin(8) zqsn meltt0 melts0 meltb0 congel0 snoice0 dsnow0
      ! (outputs): hin hsn hilyr hslyr zqin(8) zqsn hsn_new fhocnn evapn evapsn evapin efinal
      !   meltt melts meltb congel snoice dsnow
      integer :: u, ic, k, n, kind
      real(wp) :: dt, Tbot, fbot, flatn, fsurfn, fcondtopn, fcondbotn, fsnow, zsb
      real(wp) :: hin, hsn, hilyr, hslyr, zqin(8), zqsn(1), zsin(8), q0, qs0
      real(wp) :: meltt, melts, meltb, congel, snoice, dsnow
      real(wp) :: i_meltt, i_melts, i_meltb, i_congel, i_snoice, i_dsnow, i_hin, i_hsn, i_hilyr, i_hslyr
      real(wp) :: i_zqin(8), i_zqsn
      real(wp) :: efinal, fhocnn, evapn, evapsn, evapin, hsn_new
      real(wp) :: massice(1), massliq(1), smice(1), smliq(1), rsnw(1)
      real(wp) :: etop, ebot, esub, e_ice, e_snow, depressT, rhoi, rhos, Lfresh, sc, sc2
      logical :: lb
      integer, parameter :: ncase = 66
      call icepack_query_parameters(depressT_out=depressT, rhoi_out=rhoi, rhos_out=rhos, Lfresh_out=Lfresh)
      u = open_table('d33_thick.txt', 'nilyr l_brine dt Tbot fbot flatn fsurfn fcondtopn fcondbotn fsnow zSin_bot hin hsn hilyr hslyr '// &
                     'zqin(8) zqsn meltt0 melts0 meltb0 congel0 snoice0 dsnow0 | hin hsn hilyr hslyr zqin(8) zqsn '// &
                     'hsn_new fhocnn evapn evapsn evapin efinal meltt melts meltb congel snoice dsnow')
      do ic = 1, ncase
         n = nil_of(ic)
         call icepack_init_tracer_sizes(ncat_in=5, nilyr_in=n, nslyr_in=1)
         kind = 1 + mod(ic - 1, 22)
         lb = .true.
         dt = merge(900.0_wp, 1800.0_wp, mod(ic, 3) /= 0)
         Tbot = uni(-1.9_wp, -1.3_wp)
         zsb = uni(1.0_wp, 3.2_wp)
         hin = uni(0.05_wp, 3.0_wp)
         hsn = merge(uni(0.01_wp, 0.5_wp), 0.0_wp, mod(ic, 5) /= 0)
         if (hsn <= 2.0e-11_wp) hsn = 0.0_wp
         hilyr = hin/real(n, wp)
         if (hsn == 0.0_wp .and. (kind == 1 .or. kind == 9 .or. kind == 12)) hsn = 0.1_wp
         hslyr = hsn
         zqin = 0.0_wp
         do k = 1, n
            zqin(k) = uni(-3.0e8_wp, -1.5e8_wp)
         end do
         zqsn(1) = uni(-1.1e8_wp, -0.9e8_wp)
         zsin = 0.0_wp
         zsin(n) = zsb
         e_ice = 0.0_wp
         do k = 1, n
            e_ice = e_ice - hilyr*zqin(k)
         end do
         e_snow = -hsn*zqsn(1)
         fcondtopn = uni(-10.0_wp, 10.0_wp)
         fcondbotn = uni(-20.0_wp, 5.0_wp)
         fbot = fcondbotn
         fsurfn = fcondtopn
         flatn = 0.0_wp
         fsnow = 0.0_wp
         etop = 0.0_wp; ebot = 0.0_wp; esub = 0.0_wp
         select case (kind)
         case (1)   ! snow top melt, partial
            etop = 0.6_wp*e_snow
         case (2)   ! top melt through snow into the ice
            etop = e_snow + uni(0.1_wp, 0.9_wp)*e_ice
         case (3)   ! top melt: complete melt-out, leftover to the ocean
            etop = (e_snow + e_ice)*uni(1.05_wp, 1.6_wp)
         case (4)   ! bottom melt, partial
            ebot = uni(0.1_wp, 0.8_wp)*e_ice
         case (5)   ! bottom melt through ice into the snow
            ebot = e_ice + uni(0.2_wp, 0.9_wp)*e_snow
         case (6)   ! bottom melt, complete melt-out with leftover
            ebot = (e_ice + e_snow)*uni(1.05_wp, 1.5_wp)
         case (7)   ! growth
            ebot = -uni(1.0e4_wp, 4.0e5_wp)
         case (8)   ! growth with Tbot barely below the bottom-layer melting point (qbotmax cap)
            ebot = -uni(1.0e4_wp, 4.0e5_wp)
            Tbot = -zsb*depressT - uni(1.0e-6_wp, 1.0e-4_wp)
         case (9)   ! sublimation of the snow only
            esub = 0.5_wp*hsn*rhos*2.8e6_wp
         case (10)  ! sublimation through the snow into the ice
            esub = hsn*rhos*3.0e6_wp + uni(0.05_wp, 0.5_wp)*hin*rhoi*2.0e6_wp
         case (11)  ! sublimation of bare ice
            esub = uni(0.05_wp, 0.5_wp)*hin*rhoi*2.0e6_wp
            hsn = 0.0_wp
         case (12)  ! condensation on the snow
            esub = -uni(1.0e4_wp, 1.0e6_wp)
         case (13)  ! condensation on bare ice
            esub = -uni(1.0e4_wp, 1.0e6_wp)
            hsn = 0.0_wp
         case (14)  ! snowfall
            fsnow = uni(1.0e-5_wp, 5.0e-4_wp)
         case (15)  ! heavy snowfall onto thin ice: snow-ice formation
            fsnow = uni(1.0e-3_wp, 3.0e-3_wp)
            hin = uni(0.05_wp, 0.4_wp)
            hilyr = hin/real(n, wp)
            hsn = uni(0.0_wp, 0.3_wp)
         case (16)  ! growth + top melt + snowfall
            ebot = -uni(1.0e4_wp, 2.0e5_wp)
            etop = uni(0.05_wp, 0.6_wp)*(e_snow + e_ice)
            fsnow = uni(1.0e-5_wp, 3.0e-4_wp)
         case (17)  ! no flux at all
            fcondtopn = 0.0_wp; fcondbotn = 0.0_wp; fbot = 0.0_wp; fsurfn = 0.0_wp
         case (18)  ! everything at once
            etop = uni(0.0_wp, 0.5_wp)*(e_snow + e_ice)
            ebot = uni(-1.0e5_wp, 0.5_wp*(e_snow + e_ice))
            esub = uni(-3.0e5_wp, 3.0e5_wp)
            fsnow = uni(0.0_wp, 5.0e-4_wp)
         case (19)  ! fresh-ice branch (l_brine false): layers above 0 C, then melt
            lb = .false.
            do k = 1, n
               if (mod(k, 2) == 1) zqin(k) = -rhoi*Lfresh + rhoi*2106.0_wp*uni(0.05_wp, 0.8_wp)
            end do
            if (hsn > 0.0_wp) zqsn(1) = -rhos*Lfresh + rhos*2106.0_wp*uni(0.05_wp, 0.6_wp)
            ebot = uni(0.0_wp, 0.3_wp)*e_ice
            etop = uni(0.0_wp, 0.3_wp)*e_ice
         case (20)  ! l_brine false growth
            lb = .false.
            ebot = -uni(1.0e4_wp, 4.0e5_wp)
         case (21)  ! thin ice, melt-out by bottom melt with snow
            hin = uni(0.001_wp, 0.01_wp); hilyr = hin/real(n, wp)
            hsn = uni(0.005_wp, 0.05_wp)
            ebot = uni(1.0_wp, 3.0_wp)*(hin*2.7e8_wp)
         case (22)  ! near-puny ice thickness with growth (dzi(nilyr) <= puny branch)
            hin = 4.0e-12_wp; hilyr = hin/real(n, wp); hsn = 0.0_wp
            ebot = -uni(0.0_wp, 1.0e-3_wp)
         end select
         hslyr = hsn
         ! energy fluxes -> fluxes
         fsurfn = fcondtopn + etop/dt
         fbot = fcondbotn - ebot/dt
         flatn = -esub/dt
         i_hin = hin; i_hsn = hsn; i_hilyr = hilyr; i_hslyr = hslyr
         i_zqin = zqin; i_zqsn = zqsn(1)
         meltt = uni(0.0_wp, 0.01_wp); melts = uni(0.0_wp, 0.01_wp); meltb = uni(0.0_wp, 0.01_wp)
         congel = uni(0.0_wp, 0.01_wp); snoice = uni(0.0_wp, 0.01_wp); dsnow = uni(-0.01_wp, 0.01_wp)
         i_meltt = meltt; i_melts = melts; i_meltb = meltb; i_congel = congel; i_snoice = snoice; i_dsnow = dsnow
         massice = 0.0_wp; massliq = 0.0_wp; smice = 0.0_wp; smliq = 0.0_wp; rsnw = 0.0_wp
         l_brine = lb
         sc = 0.0_wp; sc2 = 0.0_wp
         call thickness_changes(dt=dt, yday=0.0_wp, efinal=efinal, hin=hin, hilyr=hilyr, hsn=hsn, hslyr=hslyr, &
                                zqin=zqin(1:n), zqsn=zqsn, smice=smice, massice=massice, smliq=smliq, massliq=massliq, &
                                fbot=fbot, Tbot=Tbot, flatn=flatn, fsurfn=fsurfn, fcondtopn=fcondtopn, fcondbotn=fcondbotn, &
                                fsnow=fsnow, hsn_new=hsn_new, fhocnn=fhocnn, evapn=evapn, evapsn=evapsn, evapin=evapin, &
                                meltt=meltt, melts=melts, meltsliq=sc, frain=0.0_wp, meltb=meltb, congel=congel, snoice=snoice, &
                                mlt_onset=sc2, frz_onset=sc2, zSin=zsin(1:n), sss=33.0_wp, sst=-1.0_wp, dsnow=dsnow, rsnw=rsnw, &
                                einex_sfc_flux=0.0_wp, fcondtopn_extra=0.0_wp)
         l_brine = .true.
         if (icepack_warnings_aborted()) then
            write (output_unit, '(a,i0)') 'thickness_changes aborted, case ', ic
            call icepack_warnings_flush(output_unit)
            stop 1
         end if
         write (u, '(*(a,1x))') f(real(n, wp)), f(merge(1.0_wp, 0.0_wp, lb)), f(dt), f(Tbot), f(fbot), f(flatn), f(fsurfn), &
            f(fcondtopn), f(fcondbotn), f(fsnow), f(zsb), f(i_hin), f(i_hsn), f(i_hilyr), f(i_hslyr), (f(i_zqin(k)), k=1, 8), &
            f(i_zqsn), f(i_meltt), f(i_melts), f(i_meltb), f(i_congel), f(i_snoice), f(i_dsnow), &
            f(hin), f(hsn), f(hilyr), f(hslyr), (f(zqin(k)), k=1, 8), f(zqsn(1)), f(hsn_new), f(fhocnn), f(evapn), f(evapsn), &
            f(evapin), f(efinal), f(meltt), f(melts), f(meltb), f(congel), f(snoice), f(dsnow)
      end do
      close (u)
   end subroutine table_thick

   subroutine table_check()
      ! columns: dt fsurfn flatn fhocnn fswint fsnow einit efinal fcondtopn fcondbotn fbot | aborted(1/0)
      integer :: u, ic
      real(wp) :: dt, fsurfn, flatn, fhocnn, fswint, fsnow, einit, einter, efinal, fcondtopn, fcondbotn, fbot, einp, resid, Lf
      real(wp), parameter :: rs(10) = [0.0_wp, 0.3e-3_wp, 0.9e-3_wp, 1.0999e-3_wp, 1.1001e-3_wp, 1.5e-3_wp, -0.9e-3_wp, &
                                       -1.0999e-3_wp, -1.1001e-3_wp, 5.0e-2_wp]
      call icepack_query_parameters(Lfresh_out=Lf)
      u = open_table('d33_check.txt', 'dt fsurfn flatn fhocnn fswint fsnow einit efinal fcondtopn fcondbotn fbot | aborted')
      do ic = 1, 20
         dt = merge(900.0_wp, 1800.0_wp, mod(ic, 2) == 0)
         fsurfn = uni(-100.0_wp, 100.0_wp); flatn = uni(-30.0_wp, 30.0_wp); fhocnn = uni(-200.0_wp, 5.0_wp)
         fswint = uni(0.0_wp, 20.0_wp); fsnow = uni(0.0_wp, 1.0e-4_wp)
         fcondtopn = uni(-10.0_wp, 10.0_wp); fcondbotn = uni(-20.0_wp, 5.0_wp); fbot = uni(-100.0_wp, 0.0_wp)
         einit = uni(-3.0e8_wp, -1.0e8_wp)
         einter = einit
         einp = (fsurfn - flatn + fswint - fhocnn - fsnow*Lf)*dt
         resid = rs(1 + mod(ic - 1, 10))*dt
         efinal = einit + einp + resid
         call icepack_warnings_clear()
         call icepack_warnings_setabort(.false.)
         call conservation_check_vthermo(dt, fsurfn, flatn, fhocnn, fswint, fsnow, einit, einter, efinal, fcondtopn, fcondbotn, &
                                         0.0_wp, fbot, 0.0_wp, 0.0_wp)
         write (u, '(*(a,1x))') f(dt), f(fsurfn), f(flatn), f(fhocnn), f(fswint), f(fsnow), f(einit), f(efinal), f(fcondtopn), &
            f(fcondbotn), f(fbot), f(merge(1.0_wp, 0.0_wp, icepack_warnings_aborted()))
         call icepack_warnings_clear()
         call icepack_warnings_setabort(.false.)
      end do
      close (u)
   end subroutine table_check

end program oracle_d3_3
