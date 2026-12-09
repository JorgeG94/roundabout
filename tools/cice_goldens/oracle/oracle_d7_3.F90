! Oracle driver for D7.3: icepack_step_radiation (ccsm3 branch), multi-category cells, plus the
! CICE-style grid-box aggregate (alvdr = sum_n alvdrn*aicen over aicen > puny).
!   usage: oracle_d7_3 <icepack|cesm> [outdir]
! Table out/<set>/d7_3_radiation.txt, one row per cell:
!   albicev albicei albsnowv albsnowi ahmax sw | aicen(5) vicen(5) vsnon(5) Tsfcn(5)
!   | alvdrn(5) alidrn(5) fswsfcn(5) fswintn(5) fswthrun(5) Iswabsn(7x5, k fastest) | alvdr alidr
program oracle_d7_3
   use icepack_kinds,      only: dbl_kind, int_kind, char_len
   use icepack_parameters, only: icepack_init_parameters
   use icepack_tracers,    only: icepack_init_tracer_sizes
   use icepack_warnings,   only: icepack_warnings_aborted, icepack_warnings_flush
   use icepack_shortwave,  only: icepack_step_radiation
   use, intrinsic :: iso_fortran_env, only: output_unit
   implicit none
   integer, parameter :: wp = dbl_kind, nc = 5, nl = 7, ncell = 10
   character(len=16)  :: cset
   character(len=512) :: outdir, arg
   integer :: u, ic
   real(wp), parameter :: puny = 1.0e-11_wp
   real(wp) :: par(5, ncell), sw(ncell), a(nc, ncell), vi(nc, ncell), vs(nc, ncell), ts(nc, ncell)

   call get_command_argument(1, cset)
   outdir = 'out/'//trim(cset)
   if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      outdir = trim(arg)
   end if
   call execute_command_line('mkdir -p '//trim(outdir))
   call icepack_init_tracer_sizes(ncat_in=nc, nilyr_in=nl, nslyr_in=1)
   if (trim(cset) == 'cesm') then
      call icepack_init_parameters(snowpatch_in=0.005_wp, tfrz_option_in='linear_salt', &
                                   shortwave_in='ccsm3', albedo_type_in='ccsm3', calc_Tsfc_in=.true.)
   else
      call icepack_init_parameters(tfrz_option_in='linear_salt', shortwave_in='ccsm3', &
                                   albedo_type_in='ccsm3', calc_Tsfc_in=.true.)
   end if
   ! cells: OM3-like and default albedo sets; mixed categories, empty ones, snow, melting, thin ice
   par(:, 1) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   par(:, 2) = [0.78_wp, 0.36_wp, 0.98_wp, 0.70_wp, 0.3_wp]
   par(:, 3) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   par(:, 4) = [0.78_wp, 0.36_wp, 0.98_wp, 0.70_wp, 0.3_wp]
   par(:, 5) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   par(:, 6) = [0.78_wp, 0.36_wp, 0.98_wp, 0.70_wp, 0.3_wp]
   par(:, 7) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   par(:, 8) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   par(:, 9) = [0.78_wp, 0.36_wp, 0.98_wp, 0.70_wp, 0.3_wp]
   par(:, 10) = [0.86_wp, 0.44_wp, 0.98_wp, 0.70_wp, 0.1_wp]
   sw = [250.0_wp, 120.0_wp, 5.0_wp, 0.0_wp, 400.0_wp, 80.0_wp, 310.0_wp, 60.0_wp, 180.0_wp, 33.0_wp]
   ! areas / thickness (volume = a*hi) / snow depth / Tsfc
   a(:, 1) = [0.10_wp, 0.20_wp, 0.30_wp, 0.20_wp, 0.10_wp]
   vi(:, 1) = a(:, 1)*[0.2_wp, 0.8_wp, 1.8_wp, 3.2_wp, 5.5_wp]
   vs(:, 1) = a(:, 1)*[0.0_wp, 0.05_wp, 0.2_wp, 0.4_wp, 0.8_wp]
   ts(:, 1) = [-12.0_wp, -8.0_wp, -3.0_wp, -1.0_wp, -20.0_wp]
   a(:, 2) = [0.05_wp, 0.15_wp, 0.25_wp, 0.15_wp, 0.05_wp]
   vi(:, 2) = a(:, 2)*[0.1_wp, 0.5_wp, 1.2_wp, 2.5_wp, 4.0_wp]
   vs(:, 2) = a(:, 2)*[0.01_wp, 0.0_wp, 0.1_wp, 0.0_wp, 0.3_wp]
   ts(:, 2) = [-0.5_wp, -0.1_wp, 0.0_wp, -2.0_wp, -5.0_wp]
   a(:, 3) = [0.0_wp, 0.0_wp, 0.6_wp, 0.0_wp, 0.3_wp]
   vi(:, 3) = a(:, 3)*[0.0_wp, 0.0_wp, 1.5_wp, 0.0_wp, 4.5_wp]
   vs(:, 3) = a(:, 3)*[0.0_wp, 0.0_wp, 0.15_wp, 0.0_wp, 0.5_wp]
   ts(:, 3) = [0.0_wp, 0.0_wp, -15.0_wp, 0.0_wp, -25.0_wp]
   a(:, 4) = [0.3_wp, 0.3_wp, 0.2_wp, 0.1_wp, 0.05_wp]
   vi(:, 4) = a(:, 4)*[0.3_wp, 1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
   vs(:, 4) = a(:, 4)*[0.05_wp, 0.1_wp, 0.2_wp, 0.3_wp, 0.4_wp]
   ts(:, 4) = [-10.0_wp, -10.0_wp, -10.0_wp, -10.0_wp, -10.0_wp]
   a(:, 5) = [0.02_wp, 0.08_wp, 0.12_wp, 0.4_wp, 0.38_wp]
   vi(:, 5) = a(:, 5)*[0.06_wp, 0.45_wp, 1.1_wp, 2.2_wp, 3.8_wp]
   vs(:, 5) = a(:, 5)*[0.0_wp, 0.02_wp, 0.5_wp, 0.01_wp, 0.0_wp]
   ts(:, 5) = [-1.5_wp, -0.7_wp, -0.3_wp, -4.0_wp, -30.0_wp]
   a(:, 6) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   vi(:, 6) = 0.0_wp
   vs(:, 6) = 0.0_wp
   ts(:, 6) = 0.0_wp
   a(:, 7) = [0.15_wp, 0.15_wp, 0.15_wp, 0.15_wp, 0.15_wp]
   vi(:, 7) = a(:, 7)*[0.5_wp, 1.0_wp, 1.5_wp, 2.0_wp, 8.0_wp]
   vs(:, 7) = a(:, 7)*[0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
   ts(:, 7) = [-9.0_wp, -0.8_wp, -0.2_wp, 0.0_wp, -1.0_wp]
   a(:, 8) = [1.0e-12_wp, 0.4_wp, 1.0e-3_wp, 0.2_wp, 0.1_wp]
   vi(:, 8) = a(:, 8)*[1.0_wp, 0.9_wp, 1.4_wp, 2.4_wp, 3.3_wp]
   vs(:, 8) = a(:, 8)*[0.1_wp, 0.0_wp, 0.03_wp, 0.12_wp, 0.0_wp]
   ts(:, 8) = [-5.0_wp, -6.0_wp, -7.0_wp, -8.0_wp, -9.0_wp]
   a(:, 9) = [0.0_wp, 0.5_wp, 0.4_wp, 0.0_wp, 0.1_wp]
   vi(:, 9) = a(:, 9)*[0.0_wp, 0.7_wp, 1.9_wp, 0.0_wp, 6.0_wp]
   vs(:, 9) = a(:, 9)*[0.0_wp, 0.0_wp, 0.25_wp, 0.0_wp, 0.9_wp]
   ts(:, 9) = [0.0_wp, -0.9_wp, -2.5_wp, 0.0_wp, -14.0_wp]
   a(:, 10) = [0.2_wp, 0.2_wp, 0.2_wp, 0.2_wp, 0.2_wp]
   vi(:, 10) = a(:, 10)*[0.15_wp, 0.35_wp, 0.65_wp, 1.35_wp, 2.9_wp]
   vs(:, 10) = a(:, 10)*[0.005_wp, 0.015_wp, 0.025_wp, 0.06_wp, 0.2_wp]
   ts(:, 10) = [-0.05_wp, -0.4_wp, -1.2_wp, -6.0_wp, -11.0_wp]

   u = open_table('d7_3_radiation.txt', 'albicev albicei albsnowv albsnowi ahmax sw | aicen(5) vicen(5) vsnon(5) Tsfcn(5) | '// &
                  'alvdrn(5) alidrn(5) fswsfcn(5) fswintn(5) fswthrun(5) Iswabsn(7x5,k fastest) | alvdr alidr')
   do ic = 1, ncell
      call one(ic)
   end do
   close (u)
   call icepack_warnings_flush(output_unit)
   if (icepack_warnings_aborted()) then
      write (output_unit, '(a)') 'ICEPACK ABORTED'
      stop 1
   end if
   write (output_unit, '(a,i0,a)') 'oracle_d7_3: ', ncell, ' cells written to '//trim(outdir)

contains

   subroutine one(ic)
      integer, intent(in) :: ic
      real(wp) :: alvdrn(nc), alidrn(nc), alvdfn(nc), alidfn(nc), fsfc(nc), fint(nc), fthru(nc)
      real(wp) :: fbri(nc), alvl(nc), apnd(nc), hpnd(nc), ipnd(nc), albi(nc), albs(nc), albp(nc), apeff(nc)
      real(wp) :: snowf(nc), dhs(nc), ffrac(nc), aer(1, nc), bgc(1, nc), zaer(1, nc), trsw(1, nc)
      real(wp) :: fswpenl(nl + 1, nc), isw(nl, nc), ssw(1, nc), coszen, avdr, aidr
      character(len=char_len) :: cal
      integer :: n
      call icepack_init_parameters(albicev_in=par(1, ic), albicei_in=par(2, ic), albsnowv_in=par(3, ic), &
                                   albsnowi_in=par(4, ic), ahmax_in=par(5, ic))
      fbri = 0.0_wp; alvl = 0.0_wp; apnd = 0.0_wp; hpnd = 0.0_wp; ipnd = 0.0_wp
      aer = 0.0_wp; bgc = 0.0_wp; zaer = 0.0_wp; trsw = 0.0_wp
      albi = 0.0_wp; albs = 0.0_wp; albp = 0.0_wp; apeff = 0.0_wp; snowf = 0.0_wp; dhs = 0.0_wp; ffrac = 0.0_wp
      alvdrn = 0.0_wp; alidrn = 0.0_wp; alvdfn = 0.0_wp; alidfn = 0.0_wp; fsfc = 0.0_wp; fint = 0.0_wp
      fthru = 0.0_wp; fswpenl = 0.0_wp; isw = 0.0_wp; ssw = 0.0_wp; coszen = 0.0_wp
      cal = 'noleap'
      ! forcing fractions of a standalone CICE run: vis dir/dif 0.28/0.24, nir dir/dif 0.31/0.17
      call icepack_step_radiation(dt=3600.0_wp, fbri=fbri, aicen=a(:, ic), vicen=vi(:, ic), vsnon=vs(:, ic), &
                                  Tsfcn=ts(:, ic), alvln=alvl, apndn=apnd, hpndn=hpnd, ipndn=ipnd, aeron=aer, &
                                  bgcNn=bgc, zaeron=zaer, trcrn_bgcsw=trsw, TLAT=0.0_wp, TLON=0.0_wp, &
                                  calendar_type=cal, days_per_year=365, nextsw_cday=1.0_wp, yday=1.0_wp, sec=0, &
                                  swvdr=sw(ic)*0.28_wp, swvdf=sw(ic)*0.24_wp, swidr=sw(ic)*0.31_wp, &
                                  swidf=sw(ic)*0.17_wp, coszen=coszen, fsnow=0.0_wp, &
                                  alvdrn=alvdrn, alvdfn=alvdfn, alidrn=alidrn, alidfn=alidfn, &
                                  fswsfcn=fsfc, fswintn=fint, fswthrun=fthru, fswpenln=fswpenl, &
                                  Sswabsn=ssw, Iswabsn=isw, albicen=albi, albsnon=albs, albpndn=albp, &
                                  apeffn=apeff, snowfracn=snowf, dhsn=dhs, ffracn=ffrac, l_print_point=.false.)
      avdr = 0.0_wp; aidr = 0.0_wp
      do n = 1, nc
         if (a(n, ic) > puny) then
            avdr = avdr + alvdrn(n)*a(n, ic)
            aidr = aidr + alidrn(n)*a(n, ic)
         end if
      end do
      call wr(par(:, ic), 5); call wr([sw(ic)], 1); call bar()
      call wr(a(:, ic), nc); call wr(vi(:, ic), nc); call wr(vs(:, ic), nc); call wr(ts(:, ic), nc); call bar()
      call wr(alvdrn, nc); call wr(alidrn, nc); call wr(fsfc, nc); call wr(fint, nc); call wr(fthru, nc)
      call wr(reshape(isw, [nl*nc]), nl*nc); call bar()
      call wr([avdr, aidr], 2)
      write (u, '(a)') ''
   end subroutine one

   subroutine wr(x, n)
      integer, intent(in) :: n
      real(wp), intent(in) :: x(n)
      integer :: i
      write (u, '(*(a,1x))', advance='no') (f(x(i)), i=1, n)
   end subroutine wr

   subroutine bar()
      write (u, '(a)', advance='no') '| '
   end subroutine bar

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

end program oracle_d7_3
