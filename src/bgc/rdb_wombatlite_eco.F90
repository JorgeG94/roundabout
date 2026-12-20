!! WOMBAT-lite ecosystem: the cell-local source-minus-sink step of the 13 tracers (no transport).
module rdb_wombatlite_eco
   !! Adapted from WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0,
   !! see LICENSES/CC-BY-4.0-WOMBAT-lite.txt).
   !! The biology of WOMBAT-lite (Buchanan et al., 2025, model description): nutrient limitation
   !! (Wickman et al., 2024; Droop quota), Eppley temperature factors, light limitation and chlorophyll
   !! synthesis (Geider et al., 1997), iron uptake and chemistry (Liu & Millero, 2002; Aumont et al.,
   !! 2015; Tagliabue et al., 2023), mortality, grazing with prey switching (Gentleman et al., 2003),
   !! CaCO3 production and dissolution (Lehmann & Bach, 2025; Kwon et al., 2024), nitrogen fixation.
   !! Light and carbonate are computed once per source step and held over the sub-steps (OM3 parity).
   !!
   !! Time stepping (the description gives the tendencies, not the scheme): `nint(dt/dt_npzd)` (>= 1)
   !! sub-steps, each a pool-by-pool semi-implicit (Patankar, 1980; Burchard et al., 2003) update:
   !! production explicit from the sub-step-start state, a loss in the pool itself implicit,
   !! `B_new = B*/(1 + dt k)`. Pool order: phy, pchl, zoo, zoofe, det, no3, dFe, phyfe, detfe, o2, caco3,
   !! dic, alk; later pools use the rates back-calculated from earlier pools' NEW values. Negative
   !! pools are carried through (never clipped); rates use the pools floored at 0.
   !!
   !! Where the description is silent or disagrees with the reference the REFERENCE is followed (OM3
   !! parity); each place is marked `Parity` at the code: chlorophyll
   !! target, ligand constants and scavenging, coagulation, PIC:POC, O2:C = 164/122, the dissolved-iron
   !! floor on every level of columns deeper than 200 m, fixation adding nitrate but not alkalinity, and
   !! total iron not conserved while CaCO3 > 0. Dead layers are skipped, where the reference runs them.
   !! A cell with a non-finite input leaves with all 13 pools NaN. Device contract: `wl_eco_cell` is
   !! `pure`, `!$acc routine seq`; kernels are explicit-shape `do concurrent`; transcendentals via
   !! `rdb_safe_math`; the parameter bundle is passed by value.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use rdb_constants, only: wp, H_VANISHED
   use rdb_safe_math, only: safe_exp, safe_log, safe_pow, safe_tanh
#ifdef LFORTRAN_PASSING
   use rdb_wombatlite_types, only: wl_params_t, WL_NAN, WL_NO3, WL_PHY, WL_PHYFE, WL_O2, &
                                   WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, WL_ALK, WL_FE, &
                                   WL_PCHL
#else
   use rdb_wombatlite_types, only: wl_params_t, WL_NAN, WL_NTRACER, WL_NO3, WL_PHY, WL_PHYFE, WL_O2, &
                                   WL_ZOO, WL_ZOOFE, WL_DET, WL_DETFE, WL_CACO3, WL_DIC, WL_ALK, WL_FE, &
                                   WL_PCHL
#endif
   implicit none

#ifdef LFORTRAN_PASSING
   integer, parameter :: WL_NTRACER = 13
      !! LFortran 0.64 workaround (an imported parameter used as an explicit-shape dummy bound
      !! inside a PURE call becomes an impure getter): `rdb_wombatlite_types :: WL_NTRACER`, the
      !! `x` bound of `wl_eco_cell`. Keep in sync (=13).
#endif
   private

   public :: wl_eco_cell
   public :: wl_eco_impl
   public :: wl_dfe_floor_impl
   public :: wl_nsub

   real(wp), parameter :: WL_EPSI = 1.0e-30_wp
      !! Pure 1/0 armour of the reference (denominators of the limitation, quota and scavenging terms).
   real(wp), parameter :: WL_HP_PH79 = 1.25893e-8_wp
      !! Total-scale [H+] (mol kg-1) of pH 7.9 (= 10**-7.9, rounded as the reference writes it): the
      !! value used where the carbonate solve gave no positive [H+].
   real(wp), parameter :: WL_GRAZ_MIN = 1.0e-10_wp
      !! Prey-capture sum (m3 mmol-1 s-1 scale of `Xzoo`) at or below which grazing is switched off.
   real(wp), parameter :: WL_TRI_TMIN = 15.8_wp
      !! Temperature (degC) above which nitrogen fixation can grow (the fit below is positive only there).
   real(wp), parameter :: WL_DFE_DEPTH = 200.0_wp
      !! Live column thickness (m) above which the dissolved-iron floor applies (on every level).
   real(wp), parameter :: WL_LOG10E = 1.0_wp/2.302585092994045684018_wp
      !! `log10(x) = ln(x) * WL_LOG10E`.

contains

   pure function wl_nsub(dt, dt_npzd) result(n)
      !! Ecosystem sub-steps of one source call: `max(1, nint(dt/dt_npzd))` (round half away from zero).
      real(wp), intent(in) :: dt, dt_npzd
      integer :: n
      n = max(1, nint(dt/dt_npzd))
   end function wl_nsub

   pure subroutine wl_eco_cell(p, dtsb, nsub, temp, salt, in_ml, radbio, radmld, hp_in, co3, co2s, omc, &
                               oma, x, nfix_dt, fe_leak_dt)
      !! Advance the 13 pools `x` (mol kg-1, order `WL_NO3` ... `WL_PCHL`) of one cell through `nsub`
      !! sub-steps of `dtsb` seconds. `in_ml` is true when the lower interface of the layer is at or
      !! above the boundary-layer depth. `radbio`, `radmld` are the PARs of the start-of-step light
      !! sweep, `hp_in`, `co3`, `co2s`, `omc`, `oma` the start-of-step carbonate system. `nfix_dt` is
      !! the nitrate added by nitrogen fixation over the call (mol kg-1) and `fe_leak_dt` the iron
      !! scavenged onto CaCO3 and so lost from the closed column (total iron is not conserved while CaCO3 > 0, as in the reference): the two terms the
      !! conservation identities need (`dN = nfix_dt`, `dFe = -fe_leak_dt`).
      !$acc routine seq
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dtsb
      integer, intent(in) :: nsub
      real(wp), intent(in) :: temp, salt, radbio, radmld, hp_in, co3, co2s, omc, oma
      logical, intent(in) :: in_ml
      real(wp), intent(inout) :: x(WL_NTRACER)
      real(wp), intent(out) :: nfix_dt, fe_leak_dt
      integer :: isub, n
      real(wp) :: cm, cu, d
      real(wp) :: fbc, mumax, tk, itk, i_s, si, f1, f2, f3, f4, f5, hp, fe3sol, lig1, lh
      real(wp) :: phy_p, phyfe_p, pchl_p, zoo_p, det_p, phy_m, zoo_m, det_m, o2_m, no3_m, fe_u, caco3_m
      real(wp) :: phy_chlc, phy_fe2c, zoo_fe2c, det_fe2c
      real(wp) :: sizef, kni, kfe, lnit, minqfe, lfer, o2lim_r, reminr
      real(wp) :: pisl, lpar, mu, phygrow, theta, pchl_mu
      real(wp) :: maxqfe, up, ratio, down, feupreg, fedoreg, k_dfeupt
      real(wp) :: colloid, fe_sfe, biodoc, ligk_s, ligk_w, ligk, zq, feiii, partic
      real(wp) :: fescaven_u, fescadet_u, biof, fcol, agg, hm, zcoag, k_coag, coag_off, fescaven, fescadet
      real(wp) :: phymorl, zoo_slmor, zoomorl
      real(wp) :: pref_p, pref_d, wzp, wzd, phi_p, phi_d, zv1, zv2, xzoo, o2lim_z, g_zoo
      real(wp) :: grazphy, grazdet, egesphy, egesdet, assiphy, assidet, excrphy, excrdet
      real(wp) :: egesphyfe, egesdetfe, assiphyfe, assidetfe, excrphyfe, excrdetfe
      real(wp) :: hco3, pic2poc, dr_cal, dr_ara, dr_poc, k_zoodiss
      real(wp) :: tri_mumax, tri_lfer, tri_lpar, nitrfix
      real(wp) :: z, z1, z2, k_loss, phymorq, zoomorq, detremi, fecoag, dfeupt, pp, kd, zc, diss, prod, ddic
      logical :: graz_on, have_phy, floor_regime

      ! A non-finite input must not reach max/min (under -fast they return the bound): the cell
      ! leaves NaN, so the failure is seen by the model's non-finite check.
      if (.not. (ieee_is_finite(temp) .and. ieee_is_finite(salt) .and. ieee_is_finite(radbio) &
                 .and. ieee_is_finite(radmld) .and. ieee_is_finite(hp_in) .and. ieee_is_finite(co3) &
                 .and. ieee_is_finite(co2s) .and. ieee_is_finite(omc) .and. ieee_is_finite(oma))) then
         x = WL_NAN
         nfix_dt = WL_NAN
         fe_leak_dt = WL_NAN
         return
      end if
      do n = 1, WL_NTRACER
         if (.not. ieee_is_finite(x(n))) then
            x = WL_NAN
            nfix_dt = WL_NAN
            fe_leak_dt = WL_NAN
            return
         end if
      end do
      nfix_dt = 0.0_wp
      fe_leak_dt = 0.0_wp

      cm = 1.0e-3_wp/p%Rho_0
      cu = 1.0e-3_wp*cm
      d = dtsb

      ! ---- fixed over the step: temperature factors, iron solubility and the constant ligand terms
      fbc = safe_pow(p%bbioh, temp)
      mumax = p%abioa*safe_pow(p%bbioa, temp)
      tk = max(5.0_wp, temp) + 273.15_wp
      itk = 1.0_wp/tk
      i_s = 19.924_wp*salt/(1000.0_wp - 1.005_wp*salt)
      si = sqrt(i_s)
      f1 = safe_pow(10.0_wp, -13.486_wp - 0.1856_wp*si + 0.3073_wp*i_s + 5254.0_wp*itk)
      f2 = safe_pow(10.0_wp, 2.517_wp - 0.8885_wp*si + 0.2139_wp*i_s - 1320.0_wp*itk)
      f3 = safe_pow(10.0_wp, 0.4511_wp - 0.3305_wp*si - 1996.0_wp*itk)
      f4 = safe_pow(10.0_wp, -0.2965_wp - 0.7881_wp*si - 4086.0_wp*itk)
      f5 = safe_pow(10.0_wp, 4.4466_wp - 0.8505_wp*si - 7980.0_wp*itk)
      ! Parity (reference): a non-positive [H+] falls back to pH 7.9
      hp = merge(hp_in, WL_HP_PH79, hp_in > 0.0_wp)
      fe3sol = f1*(hp**3 + f2*hp**2 + f3*hp + f4 + f5/hp)*1.0e9_wp
      lig1 = safe_pow(10.0_wp, (17.27_wp - 1565.7_wp*itk) - 0.7_wp*radbio/(radbio + 10.0_wp))
      lh = -(safe_log(hp)*WL_LOG10E)

      do isub = 1, nsub
         ! Parity (reference): rates use the pools floored at 0; negatives are carried through
         phy_p = max(0.0_wp, x(WL_PHY))
         phyfe_p = max(0.0_wp, x(WL_PHYFE))
         pchl_p = max(0.0_wp, x(WL_PCHL))
         zoo_p = max(0.0_wp, x(WL_ZOO))
         det_p = max(0.0_wp, x(WL_DET))
         phy_m = phy_p/cm
         zoo_m = zoo_p/cm
         det_m = det_p/cm
         o2_m = max(0.0_wp, x(WL_O2))/cm
         no3_m = max(0.0_wp, x(WL_NO3))/cm
         fe_u = max(0.0_wp, x(WL_FE))/cu
         caco3_m = max(0.0_wp, x(WL_CACO3))/cm
         phy_chlc = 0.0_wp
         phy_fe2c = 0.0_wp
         if (phy_p > 0.0_wp) then
            phy_chlc = pchl_p/phy_p
            phy_fe2c = phyfe_p/phy_p
         end if
         zoo_fe2c = 0.0_wp
         if (zoo_p > 0.0_wp) zoo_fe2c = max(0.0_wp, x(WL_ZOOFE))/zoo_p
         det_fe2c = 0.0_wp
         if (det_p > 0.0_wp) det_fe2c = max(0.0_wp, x(WL_DETFE))/det_p

         ! ---- nutrient limitation
         sizef = max(0.1_wp, safe_pow(max(0.0_wp, phy_m - p%phybiot), 0.37_wp))
         kni = p%phykn*sizef
         kfe = p%phykf*sizef
         lnit = no3_m/(no3_m + kni + WL_EPSI)
         minqfe = 0.00167_wp/55.85_wp*max(p%phyminqc, phy_chlc)*12.0_wp &
                  + 1.21e-5_wp*14.0_wp/55.85_wp/7.625_wp*0.5_wp*1.5_wp*lnit &
                  + 1.15e-4_wp*14.0_wp/55.85_wp/7.625_wp*0.5_wp*lnit
         lfer = min(1.0_wp, max(0.0_wp, (phy_fe2c - minqfe)/p%phyoptqf))

         ! ---- heterotrophy: temperature and oxygen
         o2lim_r = min(1.0_wp, max(0.0_wp, 1.0_wp - safe_exp(-o2_m)))
         reminr = p%detlrem*fbc*o2lim_r

         ! ---- light limitation, growth
         pisl = max(phy_chlc, p%phyminqc)*p%alphabio
         lpar = 1.0_wp - safe_exp(-pisl*radbio)
         mu = mumax*lpar*min(lnit, lfer)
         phygrow = 0.0_wp
         if (x(WL_NO3) > WL_EPSI) phygrow = mu*phy_p   ! Parity: growth is zero unless the unfloored nitrate exceeds epsi

         ! ---- chlorophyll synthesis. Parity: the reference target uses alphabio, mumax per day, a 0.01 floor
         ! on the limitation and max(Qmin, Q*); the description differs (its min(Q*, Qmin) collapses Q*)
         theta = p%phymaxqc/(1.0_wp + p%alphabio*radmld*p%phymaxqc &
                             /(WL_EPSI + 2.0_wp*mumax*86400.0_wp*max(0.01_wp, min(lnit, lfer))))
         theta = max(p%phyminqc, theta)
         pchl_mu = mu*pchl_p + (theta - phy_chlc)/p%phytauqc*phy_p

         ! ---- iron uptake. Parity: semi-implicit, Monod numerator implicit, denominator explicit
         maxqfe = phy_m*p%phymaxqf
         have_phy = phy_p > WL_EPSI
         up = 4.0_wp - 4.5_wp*lfer/(lfer + 0.5_wp)
         ratio = 0.0_wp
         down = 0.0_wp
         if (have_phy) then
            ratio = (phyfe_p/cm)/maxqfe
            down = max(0.0_wp, (1.0_wp - ratio)/abs(1.05_wp - ratio))
         end if
         feupreg = merge(up, 1.0_wp, have_phy)
         fedoreg = merge(down, 1.0_wp, have_phy)
         k_dfeupt = (mumax*maxqfe*sqrt(max(0.01_wp, lpar))*feupreg*fedoreg*cm)/((fe_u + kfe)*cu)

         ! ---- iron chemistry
         colloid = 0.0_wp
         if (p%do_colloidal_shunt) colloid = max(0.1_wp*fe_u, fe_u - fe3sol)
         fe_sfe = max(0.0_wp, fe_u - colloid)
         biodoc = 40.0_wp + (1.0_wp - lnit)*40.0_wp
         ! Parity: the temperature/light and pH/DOC powers of ten are ADDED (the description reads as a product)
         ligk_s = 1.0e-9_wp*(lig1 + safe_pow(10.0_wp, (-2.0e-4_wp*biodoc + 0.034_wp)*biodoc - 1.67_wp*lh + 24.36_wp))
         ligk_w = ligk_s*safe_pow(10.0_wp, -1.5_wp)
         ! Parity: the bulk ligand K is the concentration-weighted mean of the strong and weak classes
         ligk = (ligk_s*p%ligS + ligk_w*p%ligW)/(p%ligS + p%ligW)
         zq = 1.0_wp + (p%ligS + p%ligW)*ligk - fe_sfe*ligk
         feiii = (-zq + sqrt(zq*zq + 4.0_wp*ligk*fe_sfe))/(2.0_wp*ligk + WL_EPSI)
         feiii = max(0.0_wp, min(feiii, fe_sfe))
         ! Parity: scavenging acts on detritus AND CaCO3, only the detrital share goes to detrital iron (total
         ! iron leaks while CaCO3 > 0); the background rate 1e-7 is per day
         partic = det_m*2.0_wp + caco3_m*8.3_wp
         fescaven_u = feiii*(1.0e-7_wp/86400.0_wp + p%kscav_dfe*partic)
         fescadet_u = fescaven_u*det_m*2.0_wp/(partic + WL_EPSI)
         biof = max(1.0_wp/3.0_wp, phy_m/(phy_m + 0.03_wp))   ! Parity: the 1/3 floor of F_coag (absent in the description)
         fcol = colloid
         agg = p%kagg_col*fcol**4/(fcol**4 + p%kagg_kcol**4)
         hm = merge(1.0_wp, 0.01_wp, in_ml)
         ! Parity: only the particle/DOC terms are multiplied by kcoag_dfe; the aggregation term is added outside
         zcoag = ((hm*(12.0_wp*biof*biodoc + 9.05_wp*det_m) + 2.49_wp*det_m + 127.8_wp*biof*biodoc &
                   + 725.7_wp*det_m)*p%kcoag_dfe + agg)
         k_coag = 0.0_wp
         coag_off = 0.0_wp
         if (p%do_colloidal_shunt) then
            ! The two linear branches of max(0.1 fe, fe - fe3sol)
            floor_regime = 0.9_wp*fe_u <= fe3sol
            if (floor_regime) then
               k_coag = 0.1_wp*zcoag
            else
               k_coag = zcoag
               coag_off = zcoag*fe3sol*cu
            end if
         end if
         fescaven = fescaven_u*cu
         fescadet = fescadet_u*cu

         ! ---- mortality
         phymorl = p%phylmor*fbc*phy_p
         zoo_slmor = zoo_m/(zoo_m + p%zookz)
         zoomorl = p%zoolmor*fbc*zoo_p*zoo_slmor

         ! ---- grazing: Holling III with prey switching
         if (p%zprefphy + p%zprefdet > 0.0_wp) then
            pref_p = p%zprefphy/(p%zprefphy + p%zprefdet)
            pref_d = p%zprefdet/(p%zprefphy + p%zprefdet)
         else
            pref_p = 0.5_wp
            pref_d = 0.5_wp
         end if
         wzp = safe_pow(pref_p*phy_m, p%zoopreyswitch)
         wzd = safe_pow(pref_d*det_m, p%zoopreyswitch)
         phi_p = wzp/(wzp + wzd + WL_EPSI)
         phi_d = wzd/(wzp + wzd + WL_EPSI)
         zv1 = (phi_p*phy_m)**2
         zv2 = (phi_d*det_m)**2
         xzoo = p%zooepsphy*zv1 + p%zooepsdet*zv2
         o2lim_z = min(1.0_wp, max(0.0_wp, 1.0_wp - safe_exp(-o2_m/10.0_wp)))
         g_zoo = p%zoogmax*fbc*o2lim_z*xzoo/(p%zoogmax*fbc + xzoo)
         graz_on = xzoo > WL_GRAZ_MIN   ! Parity: prey capture and grazing are zero when Xzoo is at or below the floor
         grazphy = 0.0_wp
         grazdet = 0.0_wp
         if (graz_on) then
            grazphy = g_zoo*zoo_p*(p%zooepsphy*zv1/xzoo)
            grazdet = g_zoo*zoo_p*(p%zooepsdet*zv2/xzoo)
         end if
         egesphy = grazphy*(1.0_wp - p%zooCingest)
         egesdet = grazdet*(1.0_wp - p%zooCingest)
         assiphy = grazphy*p%zooCingest*p%zooCassim
         assidet = grazdet*p%zooCingest*p%zooCassim
         excrphy = grazphy*p%zooCingest*(1.0_wp - p%zooCassim)
         excrdet = grazdet*p%zooCingest*(1.0_wp - p%zooCassim)
         egesphyfe = grazphy*phy_fe2c*(1.0_wp - p%zooFeingest)
         egesdetfe = grazdet*det_fe2c*(1.0_wp - p%zooFeingest)
         assiphyfe = grazphy*phy_fe2c*p%zooFeingest*p%zooFeassim
         assidetfe = grazdet*det_fe2c*p%zooFeingest*p%zooFeassim
         excrphyfe = grazphy*phy_fe2c*p%zooFeingest*(1.0_wp - p%zooFeassim)
         excrdetfe = grazdet*det_fe2c*p%zooFeingest*(1.0_wp - p%zooFeassim)

         ! ---- CaCO3 production and dissolution
         if (p%do_caco3_dynamics) then
            hco3 = x(WL_DIC) - co3 - co2s   ! Parity: bicarbonate from the DIC of THIS sub-step, co3 and co2* held from the step start
            pic2poc = min(0.3_wp, (p%f_inorg + safe_pow(10.0_wp, min(2.0_wp, -3.0_wp + 4.31e-6_wp*hco3/hp))) &
                          *(0.55_wp + 0.45_wp*safe_tanh(temp - 4.0_wp)))
            dr_cal = p%disscal*safe_pow(max(0.0_wp, 1.0_wp - omc), 2.2_wp)
            dr_ara = p%dissara*safe_pow(max(0.0_wp, 1.0_wp - oma), 1.5_wp)
            dr_poc = p%dissdet*reminr*det_m**2   ! Parity: the explicit form, detritus from the sub-step start
         else
            pic2poc = p%f_inorg + 0.025_wp
            dr_cal = p%caco3lrem
            dr_ara = 0.0_wp
            dr_poc = 0.0_wp
         end if
         k_zoodiss = 0.0_wp
         if (det_p > WL_EPSI) k_zoodiss = max(0.0_wp, grazdet*p%fgutdiss/det_p)

         ! ---- implicit nitrogen fixation. Parity: it raises nitrate but not alkalinity
         nitrfix = 0.0_wp
         if (p%do_nitrogen_fixation) then
            tri_mumax = 0.0_wp
            if (temp > WL_TRI_TMIN) then
               tri_mumax = max(0.0_wp, -3.99e-4_wp*temp**3 + 0.02685_wp*temp**2 - 0.555_wp*temp + 3.633_wp)/86400.0_wp
            end if
            tri_lfer = max(0.0_wp, min(1.0_wp, fe_u/(fe_u + p%trikf)))
            tri_lpar = max(0.0_wp, min(1.0_wp, 1.0_wp - safe_exp(-p%alphabio_tri*p%trichlc*radbio)))
            nitrfix = tri_mumax*(1.0_wp - lnit)*min(tri_lfer, tri_lpar)*p%trin2c*1.0e-6_wp
         end if

         ! ---- tendencies, pool by pool in the fixed order
         pp = phygrow - phymorl - grazphy
         z = x(WL_PHY) + d*pp
         z1 = max(0.0_wp, z)
         z2 = min(0.0_wp, z)
         k_loss = p%phyqmor/cm*z1
         x(WL_PHY) = z2 + z1/(1.0_wp + d*k_loss)
         phymorq = k_loss*x(WL_PHY)
         x(WL_PCHL) = x(WL_PCHL) + d*(pchl_mu - phymorl*phy_chlc - phymorq*phy_chlc - grazphy*phy_chlc)
         nfix_dt = nfix_dt + d*nitrfix
         fe_leak_dt = fe_leak_dt + d*(fescaven - fescadet)

         pp = assiphy + assidet - zoomorl
         z = x(WL_ZOO) + d*pp
         z1 = max(0.0_wp, z)
         z2 = min(0.0_wp, z)
         k_loss = p%zooqmor/cm*z1
         x(WL_ZOO) = z2 + z1/(1.0_wp + d*k_loss)
         zoomorq = k_loss*x(WL_ZOO)
         x(WL_ZOOFE) = x(WL_ZOOFE) + d*(assiphyfe + assidetfe - zoomorl*zoo_fe2c - zoomorq*zoo_fe2c)

         pp = egesphy + egesdet + phymorq + zoomorq - grazdet
         z = x(WL_DET) + d*pp
         z1 = max(0.0_wp, z)
         z2 = min(0.0_wp, z)
         k_loss = reminr/cm*z1
         x(WL_DET) = z2 + z1/(1.0_wp + d*k_loss)
         detremi = k_loss*x(WL_DET)

         x(WL_NO3) = x(WL_NO3) + d*16.0_wp/122.0_wp*(detremi + zoomorl + excrphy + excrdet + phymorl - phygrow)
         if (p%do_nitrogen_fixation) x(WL_NO3) = x(WL_NO3) + d*nitrfix

         ! Parity: coagulation and uptake use the pre-update dFe for their non-implicit factors
         pp = detremi*det_fe2c + zoomorl*zoo_fe2c + excrphyfe + excrdetfe + phymorl*phy_fe2c &
              - fescaven + coag_off
         x(WL_FE) = (x(WL_FE) + d*pp)/(1.0_wp + d*(k_coag + k_dfeupt))
         fecoag = k_coag*x(WL_FE) - coag_off
         dfeupt = k_dfeupt*x(WL_FE)

         x(WL_PHYFE) = x(WL_PHYFE) + d*(dfeupt - phymorl*phy_fe2c - phymorq*phy_fe2c - grazphy*phy_fe2c)
         x(WL_DETFE) = x(WL_DETFE) + d*(egesphyfe + egesdetfe + phymorq*phy_fe2c + zoomorq*zoo_fe2c &
                                        - grazdet*det_fe2c - detremi*det_fe2c + fescadet + fecoag)
         ! Parity: O2:C = 164/122 in the water column (the description says 172/122)
         x(WL_O2) = x(WL_O2) - 164.0_wp/122.0_wp*d*(detremi + zoomorl + excrphy + excrdet + phymorl - phygrow)

         pp = phymorq*pic2poc + zoomorq*pic2poc + grazphy*(1.0_wp - p%fgutdiss)*pic2poc
         kd = dr_cal + dr_ara + dr_poc + k_zoodiss
         z = x(WL_CACO3) + d*pp
         z1 = max(0.0_wp, z)
         z2 = min(0.0_wp, z)
         zc = z1/(1.0_wp + d*kd)
         x(WL_CACO3) = z2 + zc
         diss = ((k_zoodiss*zc + dr_cal*zc) + dr_ara*zc) + dr_poc*zc
         prod = grazphy*(1.0_wp - p%fgutdiss)*pic2poc + phymorq*pic2poc + zoomorq*pic2poc
         ddic = (detremi + zoomorl + excrphy + excrdet + phymorl - phygrow - prod + diss)
         x(WL_DIC) = x(WL_DIC) + d*ddic
         x(WL_ALK) = x(WL_ALK) + d*16.0_wp/122.0_wp*(phygrow - detremi - zoomorl - excrphy - excrdet - phymorl) &
                     + d*2.0_wp*(diss - prod)
      end do
   end subroutine wl_eco_cell

   subroutine wl_eco_impl(nx, ny, nz, p, dtsb, nsub, h, temp, salt, hbl, zw, radbio, radmld, htotal, co3, &
                          co2s, omega_c, omega_a, no3, phy, phyfe, o2, zoo, zoofe, det, detfe, caco3, dic, &
                          alk, fe, pchl)
      !! One source step of the ecosystem for every LIVE cell of `(1:nx, 1:ny, 1:nz)`: `nsub`
      !! sub-steps of `dtsb`. Dead cells (`h <= H_VANISHED`) are not read and not written. `zw` is the
      !! lower-interface depth of the light sweep, `hbl` the boundary-layer depth; `radbio`/`radmld`
      !! and the carbonate fields are those of the start of the step. The 13 pools are updated in
      !! place.
      integer, intent(in) :: nx, ny, nz, nsub
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: dtsb
      real(wp), intent(in) :: h(nx, ny, nz), temp(nx, ny, nz), salt(nx, ny, nz), hbl(nx, ny)
      real(wp), intent(in) :: zw(nx, ny, nz), radbio(nx, ny, nz), radmld(nx, ny, nz)
      real(wp), intent(in) :: htotal(nx, ny, nz), co3(nx, ny, nz), co2s(nx, ny, nz)
      real(wp), intent(in) :: omega_c(nx, ny, nz), omega_a(nx, ny, nz)
      real(wp), intent(inout) :: no3(nx, ny, nz), phy(nx, ny, nz), phyfe(nx, ny, nz), o2(nx, ny, nz)
      real(wp), intent(inout) :: zoo(nx, ny, nz), zoofe(nx, ny, nz), det(nx, ny, nz), detfe(nx, ny, nz)
      real(wp), intent(inout) :: caco3(nx, ny, nz), dic(nx, ny, nz), alk(nx, ny, nz), fe(nx, ny, nz)
      real(wp), intent(inout) :: pchl(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: xc(WL_NTRACER)
      real(wp) :: nfix, leak

      do concurrent(k=1:nz, j=1:ny, i=1:nx) local(xc, nfix, leak)
         if (rdb_vl_is_live(h(i, j, k))) then
            xc(WL_NO3) = no3(i, j, k)
            xc(WL_PHY) = phy(i, j, k)
            xc(WL_PHYFE) = phyfe(i, j, k)
            xc(WL_O2) = o2(i, j, k)
            xc(WL_ZOO) = zoo(i, j, k)
            xc(WL_ZOOFE) = zoofe(i, j, k)
            xc(WL_DET) = det(i, j, k)
            xc(WL_DETFE) = detfe(i, j, k)
            xc(WL_CACO3) = caco3(i, j, k)
            xc(WL_DIC) = dic(i, j, k)
            xc(WL_ALK) = alk(i, j, k)
            xc(WL_FE) = fe(i, j, k)
            xc(WL_PCHL) = pchl(i, j, k)
            call wl_eco_cell(p, dtsb, nsub, temp(i, j, k), salt(i, j, k), zw(i, j, k) <= hbl(i, j), &
                             radbio(i, j, k), radmld(i, j, k), htotal(i, j, k), co3(i, j, k), co2s(i, j, k), &
                             omega_c(i, j, k), omega_a(i, j, k), xc, nfix, leak)
            no3(i, j, k) = xc(WL_NO3)
            phy(i, j, k) = xc(WL_PHY)
            phyfe(i, j, k) = xc(WL_PHYFE)
            o2(i, j, k) = xc(WL_O2)
            zoo(i, j, k) = xc(WL_ZOO)
            zoofe(i, j, k) = xc(WL_ZOOFE)
            det(i, j, k) = xc(WL_DET)
            detfe(i, j, k) = xc(WL_DETFE)
            caco3(i, j, k) = xc(WL_CACO3)
            dic(i, j, k) = xc(WL_DIC)
            alk(i, j, k) = xc(WL_ALK)
            fe(i, j, k) = xc(WL_FE)
            pchl(i, j, k) = xc(WL_PCHL)
         end if
      end do
   end subroutine wl_eco_impl

   subroutine wl_dfe_floor_impl(nx, ny, nz, p, h, fe)
      !! Dissolved-iron floor `dfefloor` (umol m-3) on EVERY live level of a column whose live
      !! thickness exceeds 200 m (OM3 parity: the description says "below 200 m"). A
      !! non-finite value is left as it is.
      integer, intent(in) :: nx, ny, nz
      type(wl_params_t), intent(in) :: p
      real(wp), intent(in) :: h(nx, ny, nz)
      real(wp), intent(inout) :: fe(nx, ny, nz)
      integer :: i, j, k
      real(wp) :: depth, flr

      flr = p%dfefloor*1.0e-6_wp/p%Rho_0
      do concurrent(j=1:ny, i=1:nx) local(k, depth)
         depth = 0.0_wp
         do k = 1, nz
            if (rdb_vl_is_live(h(i, j, k))) depth = depth + h(i, j, k)
         end do
         if (depth > WL_DFE_DEPTH) then
            do k = 1, nz
               if (rdb_vl_is_live(h(i, j, k))) then
                  if (ieee_is_finite(fe(i, j, k))) fe(i, j, k) = max(fe(i, j, k), flr)
               end if
            end do
         end if
      end do
   end subroutine wl_dfe_floor_impl

#include "rdb_vanished_layer.inc"

end module rdb_wombatlite_eco
