# AMPTGenesis

Builds an initial condition for hydrodynamics from the partons of one AMPT event (or the
hadrons of a SMASH initial-condition list). Each parton is free-streamed onto the surface
tau = tau0 (or t = tau0 in Cartesian coordinates), its energy-momentum and its baryon number,
electric charge and strangeness are spread on a grid with a cubic B-spline kernel of widths
`sigma_r` and `sigma_eta`, and the tensor is Landau-matched cell by cell (energy density,
flow, shear and bulk), or written as it is.

## Build

Needs a C++17 compiler, CMake, ROOT (6.32 is used on Delta and in CI) and Boost
(`program_options`, `multi_array`).

```bash
cmake -S . -B build
cmake --build build -j
```

The program is `build/AMPT-Genesis.exe`.

## Run

```bash
build/AMPT-Genesis.exe config_grid.cfg
build/AMPT-Genesis.exe --help        # every option and its default
```

The configuration file has sections `[npoints]`, `[side_size]`, `[smearing]`, `[paths]`,
`[sample_radius]`, `[coordinates]`, `[input]` and `[output]`; `config_grid.cfg` is an example
(its paths are those of one user and must be changed). The AMPT input is the folder holding
`ampt.dat`, `parton-initial-afterPropagation.dat` and `parton-collisionsHistory.dat`, which
AMPT writes with `ioscar 3`. With `input.format = smash`, it is a `SMASH_IC.oscar` file or the
folder that holds one.

The default grid (281 x 281 x 121) needs 12-15 GB of memory.

Output: one line per cell above `output.energy_density_cutoff`, after a line with the grid
spacing and origin and comment lines with the eccentricities:
`x y eta e rhoB rhoS rhoQ ux uy ueta P_eff pixx pixy pixeta piyy piyeta pietaeta`,
followed by the diffusion currents with `output.output_diffusion = true`. With
`output.raw_tmunu = true`, the ten components of T^{mu nu} and the three charge currents
instead.

## Tests

```bash
cmake -S . -B build -DAMPTGENESIS_TESTING=ON
cmake --build build -j
ctest --test-dir build -LE quarantine
```

See `tests/README.md` for what is tested, the known issues and the physics checks. CI
(`.github/workflows`) builds with GCC 13 and Clang 18 and runs the tests on every pull
request; the physics checks run nightly.
