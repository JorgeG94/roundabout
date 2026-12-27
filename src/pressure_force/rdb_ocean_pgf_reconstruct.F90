!! Generic 5-point Boole density integrals for the FV pressure-gradient force.
module rdb_ocean_pgf_reconstruct
   !! The 5-point Boole-quadrature density integrals, through the generic `eos_t` handle, that feed
   !! the FV pressure-gradient force (FV_MOM6 variant of `rdb_ocean_pressure_force`): the in-layer
   !! vertical rule over a PCM / PLM / PPM sub-layer T/S profile (`boole_dpa_intz_layer`) and the
   !! cross-face rules (`boole_dpa_face`, `boole_dpa_face_pcm`). They are the REFERENCE the per-EOS
   !! fast paths are tested against, and the rule the kernel runs for an EOS without a twin (the
   !! linear EOS). The PLM / PPM edge reconstruction and the Wright / Roquet twins live in
   !! `rdb_ocean_pressure_force`.
   !!
   !! References: Adcroft, Hallberg & Harrison (2008), Ocean Modelling 24: analytic FV pressure
   !! gradient (`dpa`, `intz_dpa`). White, Adcroft & Hallberg (2009), J. Comput. Phys. 228:
   !! high-order in-layer T/S reconstruction. Reconstruction matters because the PCM layer-mean
   !! density integral is exact only for in-layer-uniform density; on thick sloped layers the moment
   !! error does not cancel in the PGF difference.
   !!
   !! Conventions: bottom-up k (k=1 bed); within a layer `_t` (top) is SHALLOWER and `_b` (bottom)
   !! DEEPER. z is surface-relative and negative below; Boussinesq `p = -g*rho0*z = g*rho0*depth`.
   use rdb_constants, only: wp, GRAVITY
   use rdb_eos, only: eos_t, eos_density_point
   implicit none
   private

   public :: boole_dpa_intz_layer
   public :: boole_dpa_face
   public :: boole_dpa_face_pcm

   ! Reconstruction-scheme tags (mirror MOM6 Recon_Scheme; read only when
   ! reconstruct_for_pressure is on).
   integer, parameter, public :: PGF_RECON_PLM = 1
      !! Piecewise-linear sub-layer T/S (two-stage h-weighted slope).
   integer, parameter, public :: PGF_RECON_PPM = 2
      !! Piecewise-parabolic sub-layer T/S (implicit-h4 edges + CW limiter
      !! + parabolic s6 integrand).

   integer, parameter :: N_BOOLE = 5
      !! Number of evenly-spaced sub-points in the closed Newton-Cotes (Boole, 5th-order)
      !! quadrature of the in-layer density anomaly.

contains

   pure subroutine boole_dpa_intz_layer(eos, rho0, rho_ref, &
                                        e_top, dz, &
                                        t_t, t_b, t_mean, &
                                        s_t, s_b, s_mean, &
                                        parabolic, dpa, intz_dpa)
      !$acc routine seq
      !! 5-point Boole-quadrature density-anomaly integral over one layer (Adcroft, Hallberg &
      !! Harrison 2008; White, Adcroft & Hallberg 2009). Returns `dpa = g * int rho' dz` and its
      !! first moment from the layer TOP edge inward, `intz_dpa = 0.5 * g * dz^2 * bracket`.
      !!
      !! T/S vary linearly in fractional depth from the top edge `_t` to the bottom edge `_b` (PLM);
      !! for PPM the curvature `q6 = 3*(2*q_mean - (q_t + q_b))` is added. Sub-points run top to
      !! bottom: `rho' = EOS(T,S,p) - rho_ref`, `p = -g*rho0*z`.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density used in the pressure estimate.
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the EOS density.
      real(wp), intent(in)  :: e_top
         !! Surface-relative height of the SHALLOWER interface (<= 0).
      real(wp), intent(in)  :: dz
         !! Layer thickness (m), dz >= 0.  Marches down from e_top.
      real(wp), intent(in)  :: t_t, t_b, t_mean
         !! Temperature: top edge, bottom edge, layer mean.
      real(wp), intent(in)  :: s_t, s_b, s_mean
         !! Salinity: top edge, bottom edge, layer mean.
      logical, intent(in)  :: parabolic
         !! .true. -> add the PPM curvature (s6/t6) term.
      real(wp), intent(out) :: dpa
         !! g * int rho' dz over the layer (Pa).
      real(wp), intent(out) :: intz_dpa
         !! 0.5 * g * dz^2 * bracket (Pa*m), first moment from the top.

      real(wp) :: gxrho, wt_t, wt_b, t6, s6
      real(wp) :: t5, s5, z5, p5, rho_anom
      real(wp) :: r5(N_BOOLE)
      integer  :: n

      ! Sub-points and weights are written out in place (the per-EOS twins live in
      ! `rdb_ocean_pressure_force`, see the module docstring).
      gxrho = GRAVITY*rho0

      ! PPM curvature (zero for PLM).
      t6 = 0.0_wp
      s6 = 0.0_wp
      if (parabolic) then
         t6 = 3.0_wp*(2.0_wp*t_mean - (t_t + t_b))
         s6 = 3.0_wp*(2.0_wp*s_mean - (s_t + s_b))
      end if

      do n = 1, N_BOOLE
         wt_t = 0.25_wp*real(N_BOOLE - n, wp)   ! 1, .75, .5, .25, 0
         wt_b = 1.0_wp - wt_t
         ! Linear blend + parabolic correction: the parabola through (_t at wt_t=1, _b at
         ! wt_t=0, mean) is
         t5 = wt_t*t_t + wt_b*t_b + t6*wt_t*wt_b
         s5 = wt_t*s_t + wt_b*s_b + s6*wt_t*wt_b
         z5 = e_top - 0.25_wp*real(n - 1, wp)*dz   ! marches DOWN from top
         p5 = -gxrho*z5
         r5(n) = eos_density_point(eos, t5, s5, p5) - rho_ref
      end do

      rho_anom = (1.0_wp/90.0_wp)*(7.0_wp*(r5(1) + r5(5)) &
                                   + 32.0_wp*(r5(2) + r5(4)) + 12.0_wp*r5(3))
      dpa = GRAVITY*dz*rho_anom
      intz_dpa = 0.5_wp*GRAVITY*dz*dz*(rho_anom &
                                       - (1.0_wp/90.0_wp)*(16.0_wp*(r5(4) - r5(2)) + 7.0_wp*(r5(5) - r5(1))))
   end subroutine boole_dpa_intz_layer

   pure subroutine boole_dpa_face(eos, rho0, rho_ref, &
                                  e_top_l, e_top_r, dz_l, dz_r, &
                                  t_t_l, t_b_l, t_m_l, t_t_r, t_b_r, t_m_r, &
                                  s_t_l, s_b_l, s_m_l, s_t_r, s_b_r, s_m_r, &
                                  dpa_l, dpa_r, parabolic, dpa_face)
      !$acc routine seq
      !! HORIZONTAL (cross-face) Boole quadrature of `dpa = g * int rho' dz` for the FV PGF contour
      !! (Adcroft, Hallberg & Harrison 2008 §3). A two-column mean is a trapezoid, exact only if `p`
      !! is linear along the edge; a tilted interface under linear stratification leaves a curvature
      !! residual (Haney 1991; Mellor, Ezer & Oey 1994).
      !!
      !! Five sub-columns are sampled across the face with one interpolation parameter, so the rule
      !! is exact for linear T/S and the PGF vanishes on a resting linear-EOS column. The ends `w =
      !! 0, 1` reuse the caller's `dpa_l`/`dpa_r`; three interior sub-columns are integrated (15 EOS
      !! calls per face per layer, opt-in via `reconstruct_for_pressure`).
      type(eos_t), intent(in) :: eos
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density used in the pressure estimate.
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the EOS density.
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Shallower-interface heights of the layer in the LEFT and
         !! RIGHT columns (m, surface-relative, <= 0).
      real(wp), intent(in)  :: dz_l, dz_r
         !! Layer thicknesses in the left / right columns (m, >= 0).
      real(wp), intent(in)  :: t_t_l, t_b_l, t_m_l
         !! Left column temperature: top edge, bottom edge, layer mean.
      real(wp), intent(in)  :: t_t_r, t_b_r, t_m_r
         !! Right column temperature triple.
      real(wp), intent(in)  :: s_t_l, s_b_l, s_m_l
         !! Left column salinity triple.
      real(wp), intent(in)  :: s_t_r, s_b_r, s_m_r
         !! Right column salinity triple.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The left / right columns' own `g * int rho' dz` over the layer
         !! (Pa) -- the `w = 0` / `w = 1` end points of the rule.
      logical, intent(in)  :: parabolic
         !! .true. -> the sub-column profiles carry the PPM curvature.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      do m = 2, N_BOOLE - 1
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         call boole_dpa_intz_layer(eos, rho0, rho_ref, &
                                   wl*e_top_l + wr*e_top_r, &
                                   wl*dz_l + wr*dz_r, &
                                   wl*t_t_l + wr*t_t_r, &
                                   wl*t_b_l + wr*t_b_r, &
                                   wl*t_m_l + wr*t_m_r, &
                                   wl*s_t_l + wr*s_t_r, &
                                   wl*s_b_l + wr*s_b_r, &
                                   wl*s_m_l + wr*s_m_r, &
                                   parabolic, dpa_m, intz_m)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine boole_dpa_face

   pure subroutine boole_dpa_face_pcm(eos, rho0, rho_ref, &
                                      e_top_l, e_top_r, dz_l, dz_r, &
                                      t_l, t_r, s_l, s_r, dpa_l, dpa_r, &
                                      hwt_ll, hwt_lr, hwt_rr, hwt_rl, dpa_face)
      !$acc routine seq
      !! The cross-face Boole quadrature of `boole_dpa_face` for a CONSTANT-BY-LAYER (PCM) T/S
      !! column, with MOM6's near-bottom mass-weighting of the interpolated T/S (MOM6
      !! `int_density_dz_generic_pcm`, `intx_dpa`).
      !!
      !! The end points are the columns' own vertical integrals `dpa_l` / `dpa_r` (the caller's
      !! `boole_dpa_intz_layer` results).  The three interior sub-columns interpolate the
      !! interface height and thickness LINEARLY in the cross-face fraction, and T/S with the
      !! mass-weighted fractions `wtT_L = wl*hwt_ll + wr*hwt_rl`, `wtT_R = wl*hwt_lr + wr*hwt_rr`
      !! (`hwt_ll = hwt_rr = 1`, `hwt_lr = hwt_rl = 0` is plain linear interpolation).  Each
      !! sub-column is integrated in the vertical at its own in-situ pressure `p = -g*rho0*z`.
      type(eos_t), intent(in) :: eos
      real(wp), intent(in)  :: rho0
         !! Boussinesq reference density used in the pressure estimate.
      real(wp), intent(in)  :: rho_ref
         !! Anomaly reference subtracted from the EOS density.
      real(wp), intent(in)  :: e_top_l, e_top_r
         !! Height of the SHALLOWER interface of the layer in the left /
         !! right column (m, geopotential, negative below the datum).
      real(wp), intent(in)  :: dz_l, dz_r
         !! Layer thicknesses in the left / right columns (m, >= 0).
      real(wp), intent(in)  :: t_l, t_r, s_l, s_r
         !! Layer-mean temperature / salinity in the left / right column.
      real(wp), intent(in)  :: dpa_l, dpa_r
         !! The columns' own `g * int rho' dz` over the layer (Pa).
      real(wp), intent(in)  :: hwt_ll, hwt_lr, hwt_rr, hwt_rl
         !! MOM6 `hWt_LL/LR/RR/RL` mass-weighting fractions.
      real(wp), intent(out) :: dpa_face
         !! Along-face mean of `g * int rho' dz` over the layer (Pa).

      real(wp) :: wr, wl, wtt_l, wtt_r, tm, sm, dpa_m, intz_m, ends, inner, centre
      integer  :: m

      ! Left and right enter alike: the inner pair is summed before the centre is added.
      ends = 7.0_wp*dpa_l + 7.0_wp*dpa_r
      inner = 0.0_wp
      centre = 0.0_wp
      do m = 2, N_BOOLE - 1
         wr = 0.25_wp*real(m - 1, wp)   ! 0 at the left column .. 1 at the right
         wl = 1.0_wp - wr
         wtt_l = wl*hwt_ll + wr*hwt_rl
         wtt_r = wl*hwt_lr + wr*hwt_rr
         tm = wtt_l*t_l + wtt_r*t_r
         sm = wtt_l*s_l + wtt_r*s_r
         call boole_dpa_intz_layer(eos, rho0, rho_ref, &
                                   wl*e_top_l + wr*e_top_r, &
                                   wl*dz_l + wr*dz_r, &
                                   tm, tm, tm, sm, sm, sm, &
                                   .false., dpa_m, intz_m)
         if (m == 3) then
            centre = dpa_m
         else
            inner = inner + dpa_m
         end if
      end do
      dpa_face = ((ends + 32.0_wp*inner) + 12.0_wp*centre)/90.0_wp
   end subroutine boole_dpa_face_pcm

end module rdb_ocean_pgf_reconstruct
