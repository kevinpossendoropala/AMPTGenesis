# Physics checks

```bash
python3 tests/physics/run_check.py --exe build/AMPT-Genesis.exe --work /tmp/ag-physics --all
```

Each check runs AMPT-Genesis on the O+O event of `tests/data/oo200_b2` on the grid of
`checks.yaml` (61 x 61 x 81 cells of 0.2, sigma = 0.6, tau0 = 0.4; about 20 s in all) and
compares the result with something that does not come from AMPT-Genesis. `--capped` uses a
coarser grid and judges nothing; the coverage workflow uses it.

| Check | Compares |
|---|---|
| `energy` | energy on the grid against the energy of the partons kept on the tau0 surface: raw tensor, Landau-matched tensor, with and without back-propagation, and with the legacy `milne_momentum = parton` |
| `charges` | net B, Q, S on the grid against the partons of AMPT's file (all kept: back-propagation); net B of the partons against Npart |
| `deposit_center` | totals of energy and charges for the three `eta_deposit_center` settings, in the file and over every cell |
| `eccentricities` | eps_2..eps_5 written in the output header against the same recomputed from the cells of the file |

Requires numpy and PyYAML. Results go to `<work>/<check>/result.json`, the report to
standard output or `--report`.

Nothing is judged yet: `tolerances.yaml` is empty, so a check fails only if a run fails or
an output is missing or malformed. A tolerance is written as
`<check>: {<quantity>: <largest allowed value>}`, with `a.b` for a value inside `a`.

Measured on Delta (GCC 13.3, ROOT 6.32.02), 2026-12-11:

- energy: grid and kept partons agree to the 6 digits AMPT-Genesis prints them with, for the
  raw and the Landau-matched tensor; the grid has 6% more with `milne_momentum = parton` (the
  reason `grid` is the default). Back-propagation keeps 99.9%
  of the event's parton energy, without it 98.3%.
- charges: B 22.9999 against 23 (= Npart), Q 12.0002 against 12, S -2e-5 against 0: the
  transverse kernel's grid sum differs from one by about 2e-6 at sigma / spacing = 3.
- deposit_center: `rapidity_charge` loses 0.46 of the 23 baryons from the file, because the
  raw output writes only cells with T^{tau tau} above 1e-6 and part of the charge then sits
  where there is almost no energy. Over every cell, the totals are those of `eta_s`.
- eccentricities: the written values agree with the recomputed ones to 2e-6 (6 printed digits).
