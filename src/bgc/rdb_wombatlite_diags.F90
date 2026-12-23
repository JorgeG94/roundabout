!! WOMBAT-lite diagnostics: the catalogue of the 32 OM3 fields beyond the 13 tracers.
module rdb_wombatlite_diags
   !! Names, units and meanings of the WOMBAT-lite diagnostics ACCESS-OM3 writes (its diag table lists
   !! 13 tracers, handled by the tracer registry, plus the 32 fields below), after the diagnostic
   !! registrations of WOMBAT-lite (Buchanan et al., CSIRO; ACCESS-NRI GFDL-generic-tracers, CC-BY-4.0,
   !! see LICENSES/CC-BY-4.0-WOMBAT-lite.txt) and the model description (Buchanan et al., 2025). The
   !! names are OM3's. No dependencies, so the config validator, the state set-up and the diagnostic
   !! registry read ONE catalogue.
   !!
   !! The fields are OPT-IN: one exists only when `[ocean.diag] diags` names it (not `:off`) and the part
   !! of `[ocean.wombatlite]` that computes it (`needs`: `sources`, `sinking`, `gas_exchange`) is on;
   !! otherwise it is refused at configure time, never answered with a plane of zeros.
   !!
   !! Fields the model already keeps (`slab = 0`) are copied out by the fill. The 18 process rates
   !! (`slab = 1 .. WL_NDG`) are published by the ecosystem kernel into the slab `wl%dg(nx, ny, nz,
   !! nslab)`, slot `wl%dg_slot(slab)`, `0` when not requested (the kernel then writes nothing);
   !! `nslab` = the number requested. The slab is allocated with the work fields only when
   !! `nslab > 0`, so with nothing requested it costs nothing.
   !!
   !! Conventions (the table is in `docs/REFERENCE.md`): rates are per kg of seawater and per second,
   !! positive magnitudes of the budget terms; `stf` is positive into the ocean; sinking speeds are
   !! positive downward; the sediment pools are mol m-2. The reference's sub-step sums (`npp3d`,
   !! `zsp3d`, `fesources`, `fesinks`) are published as the MEAN RATE over the source call; every other
   !! slab field is the LAST sub-step's value, as the reference sends it. No water reads as missing.
   implicit none
   private

   public :: N_WL_DIAG, WL_NDG
   public :: WLD_NPP3D, WLD_ZSP3D, WLD_PHY_MU, WLD_PCHL_MU, WLD_PHYGROW, WLD_PHYMORL, &
             WLD_PHYMORQ, WLD_PHY_LPAR, WLD_PHY_LNIT, WLD_PHY_LFER, WLD_PHY_DFEUPT, WLD_ZOOEPS, &
             WLD_ZOOGRAZPHY, WLD_ZOOGRAZDET, WLD_DETREMI, WLD_PIC2POC, WLD_FESOURCES, WLD_FESINKS, &
             WLD_HTOTAL, WLD_OMEGA_CAL, WLD_OMEGA_ARA, WLD_RADBIO, WLD_DET_VMOVE, WLD_CACO3_VMOVE, &
             WLD_PCO2, WLD_DIC_STF, WLD_O2_STF, WLD_DIC_CSURF, WLD_ZEUPHOT, WLD_DET_SEDIMENT, &
             WLD_DETFE_SEDIMENT, WLD_CACO3_SEDIMENT
   public :: WL_DIAG_NAME, WL_DIAG_UNITS, WL_DIAG_LONG, WL_DIAG_NEEDS, WL_DIAG_SLAB, WL_DIAG_NDIM
   public :: WL_NEEDS_SOURCES, WL_NEEDS_SINKING, WL_NEEDS_GAS
   public :: N_WL_TRACER_NAME, WL_TRACER_NAME
   public :: wl_diag_scan, wl_name_scan, wl_diag_index, wl_diag_needs_name

   integer, parameter :: N_WL_DIAG = 32
      !! Number of WOMBAT-lite diagnostics beyond the 13 tracers.
   integer, parameter :: WL_NDG = 18
      !! Number of process-rate diagnostics published into the slab (catalogue entries `1 .. WL_NDG`).
   ! Catalogue indices by name, so the fills and the kernels never carry a bare number (the test pins each to
   ! its name in `WL_DIAG_NAME`). The first 18 are the slab ordinals too.
   integer, parameter :: WLD_NPP3D = 1
      !! Catalogue index and slab ordinal of `npp3d`.
   integer, parameter :: WLD_ZSP3D = 2
      !! Catalogue index and slab ordinal of `zsp3d`.
   integer, parameter :: WLD_PHY_MU = 3
      !! Catalogue index and slab ordinal of `phy_mu`.
   integer, parameter :: WLD_PCHL_MU = 4
      !! Catalogue index and slab ordinal of `pchl_mu`.
   integer, parameter :: WLD_PHYGROW = 5
      !! Catalogue index and slab ordinal of `phygrow`.
   integer, parameter :: WLD_PHYMORL = 6
      !! Catalogue index and slab ordinal of `phymorl`.
   integer, parameter :: WLD_PHYMORQ = 7
      !! Catalogue index and slab ordinal of `phymorq`.
   integer, parameter :: WLD_PHY_LPAR = 8
      !! Catalogue index and slab ordinal of `phy_lpar`.
   integer, parameter :: WLD_PHY_LNIT = 9
      !! Catalogue index and slab ordinal of `phy_lnit`.
   integer, parameter :: WLD_PHY_LFER = 10
      !! Catalogue index and slab ordinal of `phy_lfer`.
   integer, parameter :: WLD_PHY_DFEUPT = 11
      !! Catalogue index and slab ordinal of `phy_dfeupt`.
   integer, parameter :: WLD_ZOOEPS = 12
      !! Catalogue index and slab ordinal of `zooeps`.
   integer, parameter :: WLD_ZOOGRAZPHY = 13
      !! Catalogue index and slab ordinal of `zoograzphy`.
   integer, parameter :: WLD_ZOOGRAZDET = 14
      !! Catalogue index and slab ordinal of `zoograzdet`.
   integer, parameter :: WLD_DETREMI = 15
      !! Catalogue index and slab ordinal of `detremi`.
   integer, parameter :: WLD_PIC2POC = 16
      !! Catalogue index and slab ordinal of `pic2poc`.
   integer, parameter :: WLD_FESOURCES = 17
      !! Catalogue index and slab ordinal of `fesources`.
   integer, parameter :: WLD_FESINKS = 18
      !! Catalogue index and slab ordinal of `fesinks`.
   integer, parameter :: WLD_HTOTAL = 19
      !! Catalogue index of `htotal`.
   integer, parameter :: WLD_OMEGA_CAL = 20
      !! Catalogue index of `omega_cal`.
   integer, parameter :: WLD_OMEGA_ARA = 21
      !! Catalogue index of `omega_ara`.
   integer, parameter :: WLD_RADBIO = 22
      !! Catalogue index of `radbio`.
   integer, parameter :: WLD_DET_VMOVE = 23
      !! Catalogue index of `det_vmove`.
   integer, parameter :: WLD_CACO3_VMOVE = 24
      !! Catalogue index of `caco3_vmove`.
   integer, parameter :: WLD_PCO2 = 25
      !! Catalogue index of `pco2`.
   integer, parameter :: WLD_DIC_STF = 26
      !! Catalogue index of `dic_stf`.
   integer, parameter :: WLD_O2_STF = 27
      !! Catalogue index of `o2_stf`.
   integer, parameter :: WLD_DIC_CSURF = 28
      !! Catalogue index of `dic_csurf`.
   integer, parameter :: WLD_ZEUPHOT = 29
      !! Catalogue index of `zeuphot`.
   integer, parameter :: WLD_DET_SEDIMENT = 30
      !! Catalogue index of `det_sediment`.
   integer, parameter :: WLD_DETFE_SEDIMENT = 31
      !! Catalogue index of `detfe_sediment`.
   integer, parameter :: WLD_CACO3_SEDIMENT = 32
      !! Catalogue index of `caco3_sediment`.
   integer, parameter :: WL_NEEDS_SOURCES = 1
      !! The diagnostic needs `[ocean.wombatlite] sources`.
   integer, parameter :: WL_NEEDS_SINKING = 2
      !! The diagnostic needs `[ocean.wombatlite] sinking`.
   integer, parameter :: WL_NEEDS_GAS = 3
      !! The diagnostic needs `[ocean.wombatlite] gas_exchange`.

   character(len=16), parameter :: WL_DIAG_NAME(N_WL_DIAG) = [character(len=16) :: &
                                   "npp3d", "zsp3d", "phy_mu", "pchl_mu", "phygrow", "phymorl", "phymorq", "phy_lpar", "phy_lnit", &
                                "phy_lfer", "phy_dfeupt", "zooeps", "zoograzphy", "zoograzdet", "detremi", "pic2poc", "fesources", &
                                                              "fesinks", &
                                                         "htotal", "omega_cal", "omega_ara", "radbio", "det_vmove", "caco3_vmove", &
                            "pco2", "dic_stf", "o2_stf", "dic_csurf", "zeuphot", "det_sediment", "detfe_sediment", "caco3_sediment"]
      !! OM3 names. Entries `1 .. WL_NDG` are the slab fields in slab order.

   character(len=16), parameter :: WL_DIAG_UNITS(N_WL_DIAG) = [character(len=16) :: &
                                            "mol kg-1 s-1", "mol kg-1 s-1", "s-1", "mol kg-1 s-1", "mol kg-1 s-1", "mol kg-1 s-1", &
                                   "mol kg-1 s-1", "1", "1", "1", "mol kg-1 s-1", "m6 mmol-2 s-1", "mol kg-1 s-1", "mol kg-1 s-1", &
                                                               "mol kg-1 s-1", "1", "mol kg-1 s-1", "mol kg-1 s-1", &
                                                               "mol kg-1", "1", "1", "W m-2", "m s-1", "m s-1", &
                                             "uatm", "mol m-2 s-1", "mol m-2 s-1", "mol kg-1", "m", "mol m-2", "mol m-2", "mol m-2"]
      !! Units (OM3's `mol/kg/s` etc. spelt in the UDUNITS style of the other diagnostics).

   character(len=72), parameter :: WL_DIAG_LONG(N_WL_DIAG) = [character(len=72) :: &
                                                              "Net primary productivity (mean over the source call)", &
                                                              "Zooplankton secondary productivity (mean over the source call)", &
                                                              "Realised growth rate of phytoplankton", &
                                                              "Realised growth rate of phytoplankton chlorophyll", &
                                                              "Growth of phytoplankton", &
                                                              "Linear mortality of phytoplankton", &
                                                              "Quadratic mortality of phytoplankton", &
                                                              "Limitation of phytoplankton by light", &
                                                              "Limitation of phytoplankton by nitrogen", &
                                                              "Limitation of phytoplankton by iron", &
                                                              "Uptake of dFe by phytoplankton", &
                                                              "Zooplankton community-wide prey capture rate coefficient", &
                                                              "Grazing rate of zooplankton on phytoplankton", &
                                                              "Grazing rate of zooplankton on detritus", &
                                                              "Remineralisation of detritus", &
                                                              "Inorganic (CaCO3) to organic carbon ratio", &
                                                              "Total source of dFe in water column (mean over the source call)", &
                                                              "Total sink of dFe in water column (mean over the source call)", &
                                                              "H+ concentration", &
                                                              "Saturation state of calcite", &
                                                              "Saturation state of aragonite", &
                                                         "Photosynthetically active radiation available for phytoplankton growth", &
                                                              "Sinking speed of detritus and detrital iron (positive downward)", &
                                                              "Sinking speed of CaCO3 (positive downward)", &
                                                              "Surface aqueous partial pressure of CO2", &
                                                           "Air-sea flux of dissolved inorganic carbon (positive into the ocean)", &
                                                              "Air-sea flux of oxygen (positive into the ocean)", &
                                                              "Surface CO2* concentration in the air-sea flux law", &
                                                              "Depth of the euphotic zone (1% incident light)", &
                                                              "Detritus carbon in the sediment", &
                                                              "Detrital iron in the sediment", &
                                                              "CaCO3 in the sediment"]
      !! Long names (the reference's, with the normalisation of the accumulated rates stated).

   integer, parameter :: WL_DIAG_NEEDS(N_WL_DIAG) = [ &
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! npp3d .. pchl_mu
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! phygrow .. phy_lpar
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! phy_lnit .. zooeps
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! zoograzphy .. pic2poc
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! fesources, fesinks
                         WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, WL_NEEDS_SOURCES, &  ! htotal .. radbio
                         WL_NEEDS_SINKING, WL_NEEDS_SINKING, &  ! det_vmove, caco3_vmove
                         WL_NEEDS_GAS, WL_NEEDS_GAS, WL_NEEDS_GAS, WL_NEEDS_GAS, &  ! pco2, dic_stf, o2_stf, dic_csurf
                         WL_NEEDS_SOURCES, &  ! zeuphot
                         WL_NEEDS_SINKING, WL_NEEDS_SINKING, WL_NEEDS_SINKING]  ! det/detfe/caco3_sediment
      !! The `[ocean.wombatlite]` part a diagnostic needs (`WL_NEEDS_SOURCES`, `WL_NEEDS_SINKING`, `WL_NEEDS_GAS`).

   integer, parameter :: WL_DIAG_SLAB(N_WL_DIAG) = [ &
                         1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, &
                         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
      !! Slab ordinal (`1 .. WL_NDG`) of a slab field, `0` for a field the model already stores.

   integer, parameter :: WL_DIAG_NDIM(N_WL_DIAG) = [ &
                         3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, &
                         2, 2, 2, 2, 2, 2, 2, 2]
      !! 3 for a layered field, 2 for a surface / column field.

   integer, parameter :: N_WL_TRACER_NAME = 13
      !! Number of WOMBAT-lite tracers (`rdb_wombatlite_types :: WL_NTRACER`).
   character(len=8), parameter :: WL_TRACER_NAME(N_WL_TRACER_NAME) = [character(len=8) :: &
                                                                      "no3", "phy", "phyfe", "o2", "zoo", "zoofe", &
                                                                      "det", "detfe", "caco3", "dic", "alk", "fe", "pchl"]
      !! The 13 tracer names as the registry registers them (and as `[ocean.diag] diags` names them), for the
      !! configuration validator, which cannot see the kernel-side `rdb_wombatlite_types :: WL_NAME`. The two
      !! lists are pinned equal by `test_wombatlite_diags :: test_catalogue`.

contains

   pure function wl_diag_index(name) result(n)
      !! Catalogue index of `name`, `0` when it is not a WOMBAT-lite diagnostic.
      character(len=*), intent(in) :: name
      integer :: n, i
      n = 0
      do i = 1, N_WL_DIAG
         if (trim(WL_DIAG_NAME(i)) == trim(name)) then
            n = i
            return
         end if
      end do
   end function wl_diag_index

   pure function wl_diag_needs_name(needs) result(s)
      !! The `[ocean.wombatlite]` key a `WL_DIAG_NEEDS` code stands for.
      integer, intent(in) :: needs
      character(len=16) :: s
      select case (needs)
      case (WL_NEEDS_SINKING)
         s = "sinking"
      case (WL_NEEDS_GAS)
         s = "gas_exchange"
      case default
         s = "sources"
      end select
   end function wl_diag_needs_name

   pure subroutine wl_diag_scan(spec, want)
      !! Which catalogue diagnostics the `[ocean.diag] diags` string `spec` requests: `wl_name_scan` over
      !! `WL_DIAG_NAME` (`test_wombatlite_diags :: test_scan` pins it to the registry's first-entry rule).
      character(len=*), intent(in) :: spec
      logical, intent(out) :: want(N_WL_DIAG)

      call wl_name_scan(spec, WL_DIAG_NAME, want)
   end subroutine wl_diag_scan

   pure subroutine wl_name_scan(spec, names, want)
      !! Which of `names` the `[ocean.diag] diags` string `spec` requests: `want(i)` is true when the FIRST entry
      !! that names `names(i)` (exact case) has no `:`-separated attribute reading `off` (case-insensitive); a later
      !! entry for the same name does not matter: the registry refuses `:off` beside another entry of its field, so a
      !! repeat (`:as=`) is on when the first entry is. Entries are separated
      !! by commas and/or blanks; other attributes are ignored here (their syntax is checked by the diagnostic
      !! manager's own parser, `parse_diag_spec`).
      character(len=*), intent(in) :: spec
      character(len=*), intent(in) :: names(:)
      logical, intent(out) :: want(size(names))
      integer :: i, j, n, c, m, q
      logical :: off
      logical :: seen(size(names))
      character(len=len(spec)) :: tok

      want = .false.
      seen = .false.
      n = len_trim(spec)
      i = 1
      do while (i <= n)
         if (spec(i:i) == " " .or. spec(i:i) == ",") then
            i = i + 1
            cycle
         end if
         j = i
         do while (j <= n)
            if (spec(j:j) == " " .or. spec(j:j) == ",") exit
            j = j + 1
         end do
         tok = spec(i:j - 1)
         m = len_trim(tok)
         c = index(tok(1:m), ":")
         off = .false.
         if (c > 0) off = has_off_attr(tok(c + 1:m))
         if (c == 0) c = m + 1
         m = 0
         do q = 1, size(names)
            if (trim(names(q)) == tok(1:c - 1)) then
               m = q
               exit
            end if
         end do
         if (m > 0) then
            if (.not. seen(m)) want(m) = .not. off
            seen(m) = .true.
         end if
         i = j + 1
      end do
   end subroutine wl_name_scan

   pure function has_off_attr(attrs) result(yes)
      !! True when one of the `:`-separated fields of `attrs` reads `off` in any case.
      character(len=*), intent(in) :: attrs
      logical :: yes
      integer :: p, q, n
      yes = .false.
      n = len_trim(attrs)
      p = 1
      do while (p <= n)
         q = index(attrs(p:n), ":")
         if (q == 0) q = n - p + 2
         if (q - 1 == 3) then
            if (to_lower3(attrs(p:p + 2)) == "off") yes = .true.
         end if
         p = p + q
      end do
   end function has_off_attr

   pure function to_lower3(s) result(r)
      !! Lower-case a 3-character string (ASCII).
      character(len=3), intent(in) :: s
      character(len=3) :: r
      integer :: i, ic
      r = s
      do i = 1, 3
         ic = iachar(s(i:i))
         if (ic >= iachar("A") .and. ic <= iachar("Z")) r(i:i) = achar(ic + 32)
      end do
   end function to_lower3

end module rdb_wombatlite_diags
