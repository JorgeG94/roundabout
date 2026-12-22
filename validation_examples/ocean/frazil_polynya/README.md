# Coastal polynya with suspended frazil, and its controls

`[ocean.ice_frazil]` lets supercooled water carry frazil crystals that grow, drift, mix down,
rise and turn into sea ice where they surface. Before a difference between a run with crystals
and a run without them is read as an effect of the crystals, the controls below say how much of
it other choices produce on their own.

`frazil_polynya.toml` is a 64 x 48 km box, 200 m deep (40 layers), coast in the south, steady offshore
wind stress (0.3 Pa), the same heat loss from the ocean everywhere (400 W/m2), five days, started at the
surface freezing point. One script writes the whole set, from this base or from any other input with
`[ocean.ice] scheme = "cice"` (for instance a regional production run):

```bash
cd validation_examples/ocean/frazil_polynya
python3 make_frazil_cases.py frazil_polynya.toml ../../../tmp_local_artifacts/frazil
cd ../../../tmp_local_artifacts/frazil
for f in *.toml; do ../../build_gfortran/rdb "$f"; done
```

| Case | Change from the base | Question it answers |
|---|---|---|
| `clamp` | none | reference: surface water is held at its freezing point |
| `column` | `frazil_column`, `pressure_dependent_frazil` | effect of the freezing criterion alone, without crystals |
| `hfrazil010`, `020`, `030` | `[ocean.ice_thermo] hfrazilmin` = 0.1, 0.2, 0.3 m (base: 0.05) | effect of the new-ice thickness, the usual tuning knob for polynyas |
| `passive` | `n_load_tracers = 1` | an extra tracer alone changes no answer |
| `frazil_r05`, `frazil_r02` | `[ocean.ice_frazil]`, radius 0.5 mm and 0.2 mm | the crystals, one size per run |

## Results (serial CPU build, gfortran 15.3, 2026-12-22)

Means over the box; "coast" is the southern quarter (12 km). Times are 6-hour means ending at the
time shown.

| Case | Ice, day 1 (m) | Ice, day 5 (m) | Cover near the coast, day 5 | Ice in suspension, day 5 (kg/m2) | Mean salinity, day 5 |
|---|---|---|---|---|---|
| `clamp` | 0.151 | 0.803 | 0.36 | - | 34.409 |
| `column` | 0.150 | 0.801 | 0.36 | - | 34.409 |
| `hfrazil010` | 0.122 | 0.708 | 0.17 | - | 34.396 |
| `hfrazil020` | 0.104 | 0.639 | 0.78 | - | 34.386 |
| `hfrazil030` | 0.098 | 0.610 | 0.68 | - | 34.382 |
| `frazil_r05` | 0.133 | 0.775 | 0.34 | 5.7 | 34.405 |
| `frazil_r02` | 0.082 | 0.666 | 0.26 | 54.2 | 34.390 |

- `passive` equals `clamp`: temperature, salinity, ice thickness, cover and velocity are identical.
- The freezing criterion (`column`) moves the ice volume by less than 1%.

**The crystals do not reduce ice production for good here: they delay it.** No ice melts or leaves the
box, so the missing volume at day 5 is accounted for (m of ice):

| Part of the difference from `clamp` | `frazil_r05` | `frazil_r02` |
|---|---|---|
| Ice still in suspension | 0.006 | 0.059 |
| Colder ocean | 0.015 | 0.062 |
| The rest: less loss through the ice, ice of other salt and heat content | 0.006 | 0.015 |
| Total | 0.028 (3.5%) | 0.136 (17%) |

- The ocean ends colder because crystals mixed down melt at the freezing point of their depth, which is
  lower by 7.5e-4 K per metre. Both stores fill up. In 15-day runs of an earlier version of this set-up
  (20 layers) the difference stopped growing, and production ended 0.4% (0.5 mm) and 1.6% (0.2 mm)
  below `clamp`.
- Mean crystal fractions above 1e-5 reach 25 m (0.5 mm) and 70 m (0.2 mm) at day 5, and deeper later.
- The crystal size acts through the rise speed: exchanging the two rise speeds exchanges the results.

## This box has the polynya feedback the wrong way round

In nature open water loses much more heat than ice-covered water, so a wider polynya makes more ice.
Here the ocean loses 400 W/m2 with or without ice, and the ice loses heat to a cold atmosphere on top
of that: more open water means LESS total loss. **Do not read the sign of an ice-volume change from
this set**, for the crystals or for `hfrazilmin`.

The same box (20 layers) with bulk fluxes from a constant atmosphere (-25 degC, 15 m/s,
`[ocean.atm_forcing]` + `[ocean.bulk_flux]`, `q_heat = 0`) gave, relative to `clamp`:

| Case | Total heat loss, day 5 / day 15 | Ice volume, day 5 / day 15 | Ice production, day 15 |
|---|---|---|---|
| `frazil_r05` | +2.5% / +1.6% | -0.6% / 0.0% | +2% |
| `frazil_r02` | +12% / +6.9% | -2.1% / +0.7% | +9% |
| `hfrazil030` | not evaluated | +13% / not run | not evaluated |

Crystals keep more water open and raise the heat loss, but the extra heat first fills the two stores
above, so ice volume lags production by about two weeks. `hfrazilmin` changes the ice volume as much as
the crystals do in either set-up. A comparison against observations has to separate the two, through
the profile and the timing of the ice, not its volume.

## What limits these numbers

- **Crystals have no buoyancy in the model.** With 0.2 mm the top layer holds 2e-3 kg/kg, which in nature
  would lower its density by about 0.28 kg/m3, more than the salt contrast of the mixed layer. The ice
  would stop the convection that carries it down. The depth and the inventory of `frazil_r02` are outside
  what the scheme can be trusted for; `frazil_r05` (5e-4 kg/kg, 0.07 kg/m3) is borderline.
- **Layer thickness.** The rise is first-order upwind and spreads crystals like a diffusivity `w h/2`. With
  10 m layers the 0.5 mm deficit is 5% instead of 3.5%. Use layers thinner than `K/w`.
- **Water colder than the surface freezing point.** Crystals melting at depth leave water up to 0.05 K
  (0.2 mm) below it, and down to 0.08 K by day 15. The mechanism is real but its size depends on the
  two points above. Such water is usually read as a sign of melting ice shelves.
- **Supercooling left** in the mixed layer is 3e-3 K (0.5 mm) and below 1e-5 K (0.2 mm), less than the few
  hundredths of a kelvin reported in polynyas. It scales as one over `nusselt * growth_factor` and one over
  the crystal mass. The lowering of the freezing point by the crystals' own curvature, a few 1e-3 K, is
  left out and is as large. Ice volume hardly depends on the growth rate.
