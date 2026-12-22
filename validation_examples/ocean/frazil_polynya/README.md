# Coastal polynya with suspended frazil, and its controls

`[ocean.ice_frazil]` lets supercooled water carry frazil crystals that grow, drift, mix down,
rise and turn into sea ice where they surface. Before a difference between a run with crystals
and a run without them is read as an effect of the crystals, the controls below say how much of
it other choices produce on their own.

`frazil_polynya.toml` is a 64 x 48 km box, 200 m deep, coast in the south, steady offshore wind
stress (0.3 Pa), uniform heat loss (400 W/m2), five days. One script writes the whole set, from
this base or from any other input with `[ocean.ice] scheme = "cice"` (for instance a regional
production run):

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
| `clamp` | 0.171 | 0.834 | 0.51 | - | 34.413 |
| `column` | 0.168 | 0.828 | 0.50 | - | 34.412 |
| `hfrazil010` | 0.141 | 0.749 | 0.29 | - | 34.401 |
| `hfrazil020` | 0.119 | 0.674 | 0.83 | - | 34.391 |
| `hfrazil030` | 0.113 | 0.645 | 0.77 | - | 34.387 |
| `frazil_r05` | 0.144 | 0.790 | 0.46 | 8.9 | 34.407 |
| `frazil_r02` | 0.083 | 0.660 | 0.30 | 74.6 | 34.390 |

- **`passive` equals `clamp` in every output value.**
- The freezing criterion (`column`) moves the ice volume by less than 1%.
- Crystals of 0.5 mm take 5% off the ice volume, crystals of 0.2 mm 21%. Part of the second number
  is ice still in suspension: 75 kg/m2 is 0.08 m of ice, about half of the 0.17 m difference; most of the
  rest is water at depth that ends colder.
- Mean crystal fractions above 1e-5 reach 30 m (0.5 mm) and 80 m (0.2 mm). The 0.2 mm crystals stop there
  because the freezing point falls with pressure: water at the surface freezing point is too warm for
  ice further down.
- **`hfrazilmin` moves the ice volume as much as the crystals do** (10 to 23%). A comparison against
  observations has to separate the two, through the profile and the timing of the ice, not its volume.

## What this set does not show

- The heat loss is prescribed and the same under ice as in open water, so more open water does not
  cool the ocean more. That feedback, probably the larger effect in nature, needs the prescribed
  atmosphere (`[ocean.atm_forcing]` + `[ocean.bulk_flux]`), as in a regional run.
- Once crystals are plentiful the supercooling left is 1e-3 K or less, below the few hundredths of a
  kelvin reported in polynyas. It scales as one over `nusselt * growth_factor` and one over the crystal mass;
  the salt rejected at a growing crystal slows growth and can be represented with `nusselt < 1`. Ice
  volume is much less sensitive to this than to the radius.
