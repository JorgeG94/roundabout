! Oracle driver for D3.4: the real upstream icepack_step_therm1 (public), ktherm = 1, calc_Tsfc, calc_strair.
!   usage: oracle_d3_4 <icepack|cesm> [outdir]
! Tables out/<set>/d34_therm1_{a,b,c}.txt, one row per cell: inputs then outputs (see headers).
!   a: nilyr 7, highfreq F, sw_redist F (12 cells)   b: nilyr 7, highfreq T, sw_redist T (6)   c: nilyr 4, F, T (6)
program oracle_d3_4
   use icepack_kinds,      only: dbl_kind
   use icepack_parameters, only: icepack_init_parameters, icepack_query_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush, icepack_warnings_clear
   use icepack_therm_vertical, only: icepack_step_therm1
   use icepack_therm_shared, only: l_brine
   use, intrinsic :: iso_fortran_env, only: output_unit, int64
   implicit none

   integer, parameter :: wp = dbl_kind
   integer, parameter :: NC = 5
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer(int64) :: seed

   if (command_argument_count() < 1) then
      write (output_unit, '(a)') 'usage: oracle_d3_4 <icepack|cesm> [outdir]'
      stop 2
   end if
   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   seed = 20261115_int64

   call group('d34_therm1_a.txt', 7, 12, .false., .false., 100)
   call group('d34_therm1_b.txt', 7, 6, .true., .true., 200)
   call group('d34_therm1_c.txt', 4, 6, .false., .true., 300)
   write (output_unit, '(a)') 'oracle_d3_4 tables written to '//trim(outdir)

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


   subroutine group(name, nilyr, ncell, hf, swr, row0)
      character(len=*), intent(in) :: name
      integer, intent(in) :: nilyr, ncell, row0
      logical, intent(in) :: hf, swr
      integer :: u, ic
      call init_constants(trim(cset), nilyr)
      call icepack_init_parameters(highfreq_in=hf, sw_redist_in=swr)
      l_brine = .true.
      u = open_table(name, 'inputs: dt potT uatm vatm wind Qa rhoa flw fsnow uvel vvel Tf sst frzmlt taux tauy | per cat '// &
                     '(aicen vicen vsnon Tsfc q(nilyr) S(nilyr) qsn fswsfc fswint fswthru Iswabs(nilyr) Sswabs) x5 | outputs: per cat '// &
                     '(aicen vicen vsnon Tsfc q(nilyr) qsn melttn meltbn congeln snoicen fsensn flatn) x5, fresh fsalt fhocn evap '// &
                     'fsens flat flwout fswabs meltt meltb congel snoice strairxT strairyT fbot rside1 wlat')
      do ic = 1, ncell
         call one_cell(u, row0 + ic, nilyr, hf)
      end do
      close (u)
      call icepack_warnings_flush(output_unit)
      if (icepack_warnings_aborted()) then
         write (output_unit, '(a)') 'ICEPACK ABORTED'
         stop 1
      end if
   end subroutine group

   subroutine one_cell(u, row, nilyr, hf)
      integer, intent(in) :: u, row, nilyr
      logical, intent(in) :: hf
      integer :: n, k, nnz
      real(wp) :: dt, potT, uatm, vatm, wind, Qa, rhoa, flw, fsnow, uvel, vvel, Tf, sst, frzmlt, taux, tauy
      real(wp) :: Tair, w, u1, u2, ssum, rsum, asum, zlvl, zlvs
      real(wp) :: puny, rhoi, rhos, cp_ice, cp_ocn, Lfresh, depressT
      real(wp) :: r(NC), aicen(NC), vicen(NC), vsnon(NC), Tsfc(NC), hin, hsn
      real(wp) :: Sn(8, NC), Tn(8), qn(8, NC), qsn(1, NC), Tm, Tsn, fsw(NC), fswi(NC), fswt(NC), Isw(8, NC), Ssw(1, NC)
      real(wp) :: zqin(8, NC), zqsn(1, NC), zSin(8, NC), Iswabsn(8, NC), Sswabsn(1, NC)
      ! outputs / scratch for the call
      real(wp) :: aice, vice, vsno, aicen_init(NC), vicen_init(NC), vsnon_init(NC)
      real(wp) :: alvl(NC), vlvl(NC), apnd(NC), hpnd(NC), ipnd(NC), iage(NC), FY(NC), rsiden(NC)
      real(wp) :: fsurfn(NC), fcondtopn(NC), fcondbotn(NC), flatn(NC), fsensn(NC), fsurfn_f(NC), fcondtopn_f(NC)
      real(wp) :: flatn_f(NC), fsensn_f(NC), fswsfcn(NC), fswintn(NC), fswthrun(NC), dhsn(NC), ffracn(NC)
      real(wp) :: meltsn(NC), melttn(NC), meltbn(NC), congeln(NC), snoicen(NC), faero_atm(1), faero_ocn(1)
      real(wp) :: aerosno(1, 2, NC), aeroice(1, 2, NC)
      real(wp) :: Tair_s, Tref, Qref, Uref, Cdn_atm_ratio, Cdn_ocn, Cdn_ocn_skin, Cdn_ocn_floe, Cdn_ocn_keel
      real(wp) :: Cdn_atm, Cdn_atm_skin, Cdn_atm_floe, Cdn_atm_pond, Cdn_atm_rdg, hfreebd, hdraft, hridge, distrdg
      real(wp) :: hkeel, dkeel, lfloe, dfloe, strax, stray, strairxT, strairyT, strocnxT, strocnyT
      real(wp) :: fbot, Tbot, Tsnice, sss, frain, fpond, fsurf, fcondtop, fcondbot
      real(wp) :: fresh, fsalt, fhocn, fswthru, fswabs, flwout, fsens, flat, evap, evaps, evapi
      real(wp) :: meltt, melts, meltb, congel, snoice, mlt_onset, frz_onset, wlat, yday, fsloss
      real(wp) :: chk
      logical :: summer
      integer :: nlist
      real(wp) :: vin(400), vout(400)
      integer :: ni, no

      call icepack_query_parameters(puny_out=puny, rhoi_out=rhoi, rhos_out=rhos, cp_ice_out=cp_ice, cp_ocn_out=cp_ocn, &
                                    Lfresh_out=Lfresh, depressT_out=depressT)
      ! ---------------- inputs (recipe) ----------------
      seed = mod(int(row, int64)*7919_int64 + 13_int64, 2147483647_int64)
      dt = uni(600.0_wp, 3000.0_wp)
      summer = urand() < 0.4_wp
      Tair = merge(uni(271.5_wp, 285.0_wp), uni(245.0_wp, 275.0_wp), summer)
      potT = Tair + uni(-1.0_wp, 1.0_wp)
      Qa = uni(5.0e-4_wp, 4.0e-3_wp)
      rhoa = uni(1.15_wp, 1.35_wp)
      w = uni(0.5_wp, 14.0_wp)
      u1 = uni(-1.0_wp, 1.0_wp)
      u2 = uni(-1.0_wp, 1.0_wp)
      uatm = w*u1
      vatm = w*u2
      wind = sqrt(uatm**2 + vatm**2)
      flw = uni(150.0_wp, 320.0_wp)
      fsnow = merge(uni(0.0_wp, 3.0e-4_wp), 0.0_wp, urand() > 0.35_wp)
      uvel = uni(-0.4_wp, 0.4_wp)
      vvel = uni(-0.4_wp, 0.4_wp)
      Tf = uni(-1.9_wp, -1.6_wp)
      sst = Tf + uni(0.0_wp, 0.4_wp)
      frzmlt = merge(-uni(0.0_wp, 150.0_wp), uni(0.0_wp, 30.0_wp), urand() < 0.5_wp)
      taux = uni(-0.3_wp, 0.3_wp)
      tauy = uni(-0.3_wp, 0.3_wp)
      zlvl = 10.0_wp
      zlvs = 10.0_wp
      rsum = 0.0_wp
      do n = 1, NC
         u1 = urand()
         if (u1 < 0.2_wp) then
            r(n) = 0.0_wp
         else if (u1 < 0.3_wp) then
            r(n) = -1.0_wp          ! tiny: aicen = 0.5*puny
         else
            r(n) = 0.2_wp + 0.8_wp*urand()
            rsum = rsum + r(n)
         end if
      end do
      if (rsum == 0.0_wp) then
         r(2) = 1.0_wp
         rsum = 1.0_wp
      end if
      do n = 1, NC
         if (r(n) < 0.0_wp) then
            aicen(n) = 0.5_wp*puny
         else if (r(n) == 0.0_wp) then
            aicen(n) = 0.0_wp
         else
            aicen(n) = 0.92_wp*r(n)/rsum
         end if
         u1 = urand()
         hin = 0.03_wp + 3.5_wp*u1*u1
         hsn = merge(0.45_wp*urand(), 0.0_wp, urand() > 0.35_wp)
         vicen(n) = aicen(n)*hin
         vsnon(n) = aicen(n)*hsn
         Tsfc(n) = -0.05_wp - 34.0_wp*urand()
         do k = 1, nilyr
            Sn(k, n) = 0.3_wp + 5.5_wp*urand()
         end do
         do k = 1, nilyr
            Tm = -0.054_wp*Sn(k, n)
            Tn(k) = Tm - 1.0e-3_wp + (min(Tsfc(n), Tm) - Tm)*0.9_wp*urand()
            ! BL99 enthalpy (brine form): q = -rhoi*(cp_ice*(Tm - T) + Lfresh*(1 - Tm/T) - cp_ocn*Tm)
            Tm = -depressT*Sn(k, n)
            qn(k, n) = -rhoi*(cp_ice*(Tm - Tn(k)) + Lfresh*(1.0_wp - Tm/Tn(k)) - cp_ocn*Tm)
         end do
         Tsn = min(Tsfc(n)*(0.2_wp + 0.8_wp*urand()), -0.01_wp)
         qsn(1, n) = rhos*(cp_ice*Tsn - Lfresh)
         fsw(n) = merge(120.0_wp + 140.0_wp*urand(), 90.0_wp*urand(), summer)
         fswt(n) = merge(25.0_wp, 15.0_wp, summer)*urand()
         ssum = 0.0_wp
         do k = 1, nilyr
            Isw(k, n) = 10.0_wp*urand()*0.5_wp**k
            ssum = ssum + Isw(k, n)
         end do
         Ssw(1, n) = merge(5.0_wp*urand(), 0.0_wp, hsn > 1.0e-3_wp)
         fswi(n) = ssum + Ssw(1, n)
      end do
      ! ---------------- pack inputs ----------------
      ni = 0
      call put(vin, ni, [dt, potT, uatm, vatm, wind, Qa, rhoa, flw, fsnow, uvel, vvel, Tf, sst, frzmlt, taux, tauy])
      do n = 1, NC
         call put(vin, ni, [aicen(n), vicen(n), vsnon(n), Tsfc(n)])
         call put(vin, ni, qn(1:nilyr, n))
         call put(vin, ni, Sn(1:nilyr, n))
         call put(vin, ni, [qsn(1, n), fsw(n), fswi(n), fswt(n)])
         call put(vin, ni, Isw(1:nilyr, n))
         call put(vin, ni, [Ssw(1, n)])
      end do
      ! ---------------- call upstream ----------------
      zqin = 0.0_wp; zSin = 0.0_wp; zqsn = 0.0_wp; Iswabsn = 0.0_wp; Sswabsn = 0.0_wp
      do n = 1, NC
         zqin(1:nilyr, n) = qn(1:nilyr, n)
         zSin(1:nilyr, n) = Sn(1:nilyr, n)
         zqsn(1, n) = qsn(1, n)
         Iswabsn(1:nilyr, n) = Isw(1:nilyr, n)
         Sswabsn(1, n) = Ssw(1, n)
      end do
      aicen_init = aicen
      vicen_init = vicen
      vsnon_init = vsnon
      aice = sum(aicen)
      vice = sum(vicen)
      vsno = sum(vsnon)
      alvl = 1.0_wp; vlvl = 1.0_wp; apnd = 0.0_wp; hpnd = 0.0_wp; ipnd = 0.0_wp; iage = 0.0_wp; FY = 0.0_wp
      rsiden = 0.0_wp; fsurfn = 0.0_wp; fcondtopn = 0.0_wp; fcondbotn = 0.0_wp; flatn = 0.0_wp; fsensn = 0.0_wp
      fsurfn_f = 0.0_wp; fcondtopn_f = 0.0_wp; flatn_f = 0.0_wp; fsensn_f = 0.0_wp
      fswsfcn = fsw; fswintn = fswi; fswthrun = fswt
      dhsn = 0.0_wp; ffracn = 0.0_wp; meltsn = 0.0_wp; melttn = 0.0_wp; meltbn = 0.0_wp; congeln = 0.0_wp; snoicen = 0.0_wp
      faero_atm = 0.0_wp; faero_ocn = 0.0_wp; aerosno = 0.0_wp; aeroice = 0.0_wp
      Tair_s = Tair
      Tref = 0.0_wp; Qref = 0.0_wp; Uref = 0.0_wp; Cdn_atm_ratio = 1.0_wp; Cdn_ocn = 0.0_wp; Cdn_ocn_skin = 0.0_wp
      Cdn_ocn_floe = 0.0_wp; Cdn_ocn_keel = 0.0_wp; Cdn_atm = 0.0_wp; Cdn_atm_skin = 0.0_wp; Cdn_atm_floe = 0.0_wp
      Cdn_atm_pond = 0.0_wp; Cdn_atm_rdg = 0.0_wp; hfreebd = 0.0_wp; hdraft = 0.0_wp; hridge = 0.0_wp; distrdg = 0.0_wp
      hkeel = 0.0_wp; dkeel = 0.0_wp; lfloe = 0.0_wp; dfloe = 0.0_wp; strax = 0.0_wp; stray = 0.0_wp
      strairxT = 0.0_wp; strairyT = 0.0_wp
      strocnxT = taux; strocnyT = tauy
      fbot = 0.0_wp; Tbot = Tf; Tsnice = 0.0_wp; sss = 34.0_wp; frain = 0.0_wp; fpond = 0.0_wp; fsloss = 0.0_wp
      fsurf = 0.0_wp; fcondtop = 0.0_wp; fcondbot = 0.0_wp
      fresh = 0.0_wp; fsalt = 0.0_wp; fhocn = 0.0_wp; fswthru = 0.0_wp; fswabs = 0.0_wp; flwout = 0.0_wp
      fsens = 0.0_wp; flat = 0.0_wp; evap = 0.0_wp; evaps = 0.0_wp; evapi = 0.0_wp
      meltt = 0.0_wp; melts = 0.0_wp; meltb = 0.0_wp; congel = 0.0_wp; snoice = 0.0_wp
      mlt_onset = 0.0_wp; frz_onset = 0.0_wp; wlat = 0.0_wp; yday = 100.0_wp
      call icepack_step_therm1(dt=dt, aicen_init=aicen_init, vicen_init=vicen_init, vsnon_init=vsnon_init, &
                               aice=aice, aicen=aicen, vice=vice, vicen=vicen, vsno=vsno, vsnon=vsnon, &
                               uvel=uvel, vvel=vvel, Tsfc=Tsfc, zqsn=zqsn(1:1, :), zqin=zqin(1:nilyr, :), &
                               zSin=zSin(1:nilyr, :), alvl=alvl, vlvl=vlvl, apnd=apnd, hpnd=hpnd, ipnd=ipnd, &
                               iage=iage, FY=FY, aerosno=aerosno, aeroice=aeroice, &
                               uatm=uatm, vatm=vatm, wind=wind, zlvl=zlvl, zlvs=zlvs, Qa=Qa, rhoa=rhoa, Tair=Tair_s, &
                               Tref=Tref, Qref=Qref, Uref=Uref, Cdn_atm_ratio=Cdn_atm_ratio, &
                               Cdn_ocn=Cdn_ocn, Cdn_ocn_skin=Cdn_ocn_skin, Cdn_ocn_floe=Cdn_ocn_floe, &
                               Cdn_ocn_keel=Cdn_ocn_keel, Cdn_atm=Cdn_atm, Cdn_atm_skin=Cdn_atm_skin, &
                               Cdn_atm_floe=Cdn_atm_floe, Cdn_atm_pond=Cdn_atm_pond, Cdn_atm_rdg=Cdn_atm_rdg, &
                               hfreebd=hfreebd, hdraft=hdraft, hridge=hridge, distrdg=distrdg, hkeel=hkeel, &
                               dkeel=dkeel, lfloe=lfloe, dfloe=dfloe, strax=strax, stray=stray, &
                               strairxT=strairxT, strairyT=strairyT, potT=potT, sst=sst, sss=sss, Tf=Tf, &
                               strocnxT=strocnxT, strocnyT=strocnyT, fbot=fbot, Tbot=Tbot, Tsnice=Tsnice, &
                               frzmlt=frzmlt, rsiden=rsiden, wlat=wlat, fsnow=fsnow, frain=frain, fpond=fpond, &
                               fsloss=fsloss, fsurf=fsurf, fsurfn=fsurfn, fcondtop=fcondtop, fcondtopn=fcondtopn, &
                               fcondbot=fcondbot, fcondbotn=fcondbotn, fswsfcn=fswsfcn, fswintn=fswintn, &
                               fswthrun=fswthrun, fswabs=fswabs, flwout=flwout, &
                               Sswabsn=Sswabsn(1:1, :), Iswabsn=Iswabsn(1:nilyr, :), flw=flw, fsens=fsens, &
                               fsensn=fsensn, flat=flat, flatn=flatn, evap=evap, evaps=evaps, evapi=evapi, &
                               fresh=fresh, fsalt=fsalt, fhocn=fhocn, fswthru=fswthru, &
                               flatn_f=flatn_f, fsensn_f=fsensn_f, fsurfn_f=fsurfn_f, fcondtopn_f=fcondtopn_f, &
                               faero_atm=faero_atm, faero_ocn=faero_ocn, dhsn=dhsn, ffracn=ffracn, &
                               meltt=meltt, melttn=melttn, meltb=meltb, meltbn=meltbn, melts=melts, meltsn=meltsn, &
                               congel=congel, congeln=congeln, snoice=snoice, snoicen=snoicen, &
                               lmask_n=.true., lmask_s=.false., mlt_onset=mlt_onset, frz_onset=frz_onset, yday=yday)
      if (icepack_warnings_aborted()) then
         call icepack_warnings_flush(output_unit)
         write (output_unit, '(a,i0)') 'ICEPACK ABORTED in row ', row
         stop 1
      end if
      no = 0
      do n = 1, NC
         call put(vout, no, [aicen(n), vicen(n), vsnon(n), Tsfc(n)])
         call put(vout, no, zqin(1:nilyr, n))
         call put(vout, no, [zqsn(1, n), melttn(n), meltbn(n), congeln(n), snoicen(n), fsensn(n), flatn(n)])
      end do
      call put(vout, no, [fresh, fsalt, fhocn, evap, fsens, flat, flwout, fswabs, meltt, meltb, congel, snoice, &
                          strairxT, strairyT, fbot, rsiden(1), wlat])
      chk = sum(vin(1:ni))
      write (u, '(a)') trim(f(real(row, wp)))//' '//trim(f(real(ni, wp)))//' '//trim(f(real(no, wp)))//' '// &
         trim(f(chk))//' | '//join(vin, ni)//' | '//join(vout, no)
   end subroutine one_cell

   subroutine put(v, n, x)
      real(wp), intent(inout) :: v(:)
      integer, intent(inout) :: n
      real(wp), intent(in) :: x(:)
      v(n + 1:n + size(x)) = x
      n = n + size(x)
   end subroutine put

   function join(v, n) result(s)
      real(wp), intent(in) :: v(:)
      integer, intent(in) :: n
      character(len=:), allocatable :: s
      integer :: k
      s = ''
      do k = 1, n
         s = s//trim(f(v(k)))//' '
      end do
   end function join

end program oracle_d3_4
