# Tests

```bash
cmake -S . -B build -DAMPTGENESIS_TESTING=ON
cmake --build build -j
ctest --test-dir build -LE quarantine     # must all pass
ctest --test-dir build -L quarantine      # known issues: expected to fail
```

Needs CMake 3.22 or newer, ROOT and Boost as for the program itself. GoogleTest is taken from
the system if CMake finds it, otherwise downloaded. The Python tests need pytest, numpy and
PyYAML and are skipped without them. The option is off by default: without it the build is
the same as before (same compiler and link lines, byte-identical program).

The code is one translation unit (`src/main.cpp` includes the other `.cpp` files), so each
test program includes `src/AMPTGenesis.cpp` in the same way; nothing in `src/` is changed.

| Program | Tests | What they check |
|---|---|---|
| `parton_test` | 5 | proper time, space-time rapidity, and the Milne momentum of a parton (it gives back E, p_z and the mass shell) |
| `streaming_test` | 7 | reading AMPT's files; which collision record is used; free streaming onto tau0 (hyperbolic) or t = tau0 (Cartesian); back-propagation of partons formed after tau0 |
| `deposit_test` | 25 | one parton gives the kernel, cell by cell; the longitudinal kernel sums to exactly one when sigma is a whole number of cells; T^{mu nu} = K p^mu p^nu / p^tau x kernel; trace = mass term; energy and charges deposited with the same weight; a shift in rapidity by k cells moves the deposit by k cells; the three `eta_deposit_center` settings; (B, Q, S) of every flavour; SMASH charges |
| `landau_test` | 6 | Landau matching of an ideal fluid at rest and moving, of a shear stress, of an empty cell and of one parton (dust); the energy rebuilt from the decomposition equals that of the tensor |
| `output_test` | 3 | the grid line of the output, the cutoff, and the eccentricities of an elliptic Gaussian against their closed form |
| `cli_test` | 12 | the program as a user runs it on `tests/data/oo200_b2`: standard, diffusion and raw outputs, SMASH input, `test_particles` in raw mode, the same input twice gives the same file, `debug.root` only when asked, errors that must stop the run, the eccentricity scan |
| pytest | `tests/python` | the helpers of the physics checks |

Comparisons are exact or at round-off (1e-12; 1e-5 where ROOT's single-precision matrices
are used). Nothing is compared with stored output files.

## Known issues

A test of the GoogleTest suite `KnownIssue` states the behaviour expected where the code
does something else. These problems are reported, not fixed; CI runs them without blocking
(label `quarantine`). When one is fixed, rename its suite so it joins the others.

- `AcceptedPartonCountersAddUpToThePartonsKept`: a parton whose collisions all happen before
  tau0 is kept through a branch that increments neither printed counter.
- `MissingCollisionHistoryStopsWithAnError`, `MissingAmptDatStopsWithAnError`: a missing
  input file crashes `parse_history` (ROOT then prints a stack trace and exits with 139).
- `UnknownPdgCodeDoesNotCrash`: a code ROOT's PDG table does not know is dereferenced as null.
- `TestParticlesAlsoScaleTheStandardOutput`: `input.test_particles` divides only the
  `raw_tmunu` output, although its help says it divides T^{mu nu} and all currents.
- `UnknownEtaDepositCenterIsRefused`, `UnknownMilneMomentumIsRefused`: a misspelt value is
  silently taken as the other setting.
- `EccentricityScanHonoursBackpropagate`, `AnalyticEccentricityHonoursBackpropagate`,
  `MomentumAnisotropyHonoursBackpropagate`: the three eccentricity modes never pass
  `smearing.backpropagate` to their smearer (`ecc_analytic` not `milne_momentum` and
  `eta_deposit_center` either).
- `EccentricityScanReadsSmashInput`: the eccentricity modes always read AMPT files, so
  `input.format = smash` crashes them.

## Physics checks

`tests/physics/README.md`.
