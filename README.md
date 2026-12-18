# Nitrogen dynamics and bubble growth during recreational scuba diving

## Project description

Decompression sickness is the main medical risk of scuba diving, and it is
largely an ascent problem. Under pressure, nitrogen dissolves into the body
tissues; on the way up the ambient pressure falls and the tissues must release
that nitrogen again. If the pressure drops faster than the gas can be
eliminated, the tissues become supersaturated and bubbles may form and grow.

This program answers the question: How do ascent speed, dive depth and a safety stop affect tissue nitrogen supersaturation and the growth of a theoretical gas bubble in recreational scuba diving?

It couples two models:

1. **Dissolved gas** - the 16 tissue compartments of the Buhlmann ZH-L16C
   model, updated with the Haldane equation at constant depth and with the
   Schreiner equation while the depth changes. The indicator is the gradient
   factor `gf_max`, the supersaturation of the most loaded compartment divided
   by the supersaturation it tolerates (`gf = 1` means the M-value is reached).
2. **Free gas** - a single spherical bubble driven by the quasi-stationary
   Epstein-Plesset equation, sitting in the most supersaturated compartment at
   each instant. The indicator is the maximum radius reached.

Both models are written in C. Python generates the dive profiles, runs the C programs, collects the results and draws the figures.

### Input files

Both input files are located in `data/` and are read by `src/tissues.c`:

- `zhl16c_n2.csv`: contains the nitrogen half-times and coefficients `a` and `b` of the 16 ZH-L16C compartments.
- `profile_example.csv`: contains an example dive profile used by the tests and the validation script.

A dive profile is a list of waypoints `time_min,depth_m` joined by straight lines. The 32 profiles studied in the report are generated directly by the program in `profiles/` and are therefore not stored in the repository.


### Output files

All output files are written to `results/` and regenerated at every run:

- `summary.csv`: contains one line per scenario with its parameters and all indicators.
- `speed_sweep.csv`: contains results for ascent speeds ranging from 3 to 60 m/min, for each depth and stop configuration.
- `threshold_speeds.csv`: provides the ascent speeds at which `gf_max` reaches 0.80 and 0.85.
- `sensitivity_r0.csv`: describes the effect of the initial nucleus radius on the bubble.
- `scenarios/*_tissues.csv`: contains the full time series of the 16 compartments for each scenario.
- `scenarios/*_bubble.csv`: contains the evolution of the bubble radius over time for each scenario.
- `figures/synthesis.png`: provides a six-panel summary figure of the entire study.
- `figures/scenario_d*.png`: shows supersaturation and bubble radius for each depth.
- `figures/gf_max_vs_speed.png`: shows both indicators as a function of ascent speed.



### Report

The report is written in `docs/report.md` and built to `docs/report.pdf` with
pandoc, using the LaTeX template provided with the project:

```bash
pandoc docs/report.md --template=docs/skeleton.latex -o docs/report.pdf
```

The figures it includes are the ones produced in `results/figures/`, so the
report has to be built after `python src/main.py`. Templates for `.tex` and
`.odt` are also provided in `docs/`.

## Running the program

### Dependencies

Developed and tested on the SIE Linux VDI and on Windows 11 (MSYS2 toolchain).

| Requirement | Version used | Needed for |
| --- | --- | --- |
| `gcc` | 16.1.0 (any C99 compiler) | building the two C programs |
| Python | 3.12.7 (3.8 or later) | running the simulations and writing the tables |
| `matplotlib` | 3.11.1 | figures only - without it the CSV tables are still produced |
| `decotengu` | 0.14.1 | validation script only (`python -m pip install decotengu`) |

No other external package is used: the standard library is enough.

### Build

The C programs are compiled automatically by the main script. To build them by
hand:

```bash
gcc -O2 -Wall -Wextra -o bin/tissues src/tissues.c -lm
gcc -O2 -Wall -Wextra -o bin/bubble  src/bubble.c  -lm
```

Both programs take all their file names as arguments, so they can also be run
on their own:

```bash
bin/tissues <profile.csv> <coefficients.csv> <output.csv> <summary.csv>
bin/bubble  <tissues_output.csv> <output.csv> <summary.csv> [initial_radius_um]
```

Each program writes two files: the full time series, and a one-line summary
holding the indicators of the whole dive (worst supersaturation, leading
compartment, ceiling, largest bubble radius). All the physics, including these
indicators, is computed in C; the Python layer only assembles and plots them.

### Execute

Every table and every figure of the report is produced by a single command, run
from the root of the repository:

```bash
python src/main.py
```

It compiles the C programs, computes the no-decompression limit of the model at
each depth, simulates the 32 reference scenarios, sweeps the ascent speed,
runs the sensitivity analysis on the initial bubble radius, and writes
everything to `results/`. It takes about 30 seconds.

Options: `--no-build` skips the compilation, `--no-plots` skips the figures.

### Tests and validation

```bash
python tests/test_tissues.py        # 9 tests against exact solutions
python src/compare_decotengu.py     # cross-check against an independent model
```

The tests compare the C code with the closed-form Haldane solution, with a
fine Runge-Kutta integration of the Schreiner case, and check the internal
consistency of the leading compartment and of the bubble model.

`compare_decotengu.py` runs the same profile through DecoTengu, an independent
published implementation of ZH-L16C. With our coefficients and our nitrogen
fraction, the two implementations agree to better than 1e-5 bar on all 16
compartments.

## Repository structure

```
data/      input files (coefficients, example profile)
src/       source code - two C programs and the Python layer
tests/     tests of the C programs
docs/      report templates, final report
bin/       built executables      (not in the repository)
profiles/  generated dive profiles (not in the repository)
results/   tables and figures      (not in the repository)
```

Following the submission rules, the repository contains no executables and no
outputs: `bin/`, `profiles/` and `results/` are rebuilt by the commands above.

| File | Role |
| --- | --- |
| `src/tissues.c` | the 16 compartments, M-values, gradient factor, ceiling |
| `src/bubble.c` | growth and dissolution of one spherical bubble |
| `src/constants.py` | paths and physical constants shared by the Python layer |
| `src/dive_profiles.py` | construction of the square dive profiles |
| `src/runner.py` | compilation and execution of the C programs |
| `src/ndl.py` | no-decompression limit of the model, per depth |
| `src/analysis.py` | the three analyses and the summary tables |
| `src/figures.py` | all figures |
| `src/main.py` | entry point - runs everything |
| `src/compare_decotengu.py` | validation against an independent implementation |

## Contributors

- Julie Jacquet - tissue compartment model
- Floriane Lonchamp - bubble model

Model design, validation and writing were shared; each member reviewed the
other's code.

Most of the work was done side by side on a single computer, so the commit
history does not reflect this division: a session worked on by both of us is
committed from whichever account was logged in on that machine. The list above
is the accurate record of who did what.

## Acknowledgments

### Data sources

`data/zhl16c_n2.csv`: nitrogen half-times and `a`, `b` coefficients of the 16
compartments of the Buhlmann ZH-L16C model.
Source: Buhlmann, A. A., Vollm, E. B., Nussberger, P. (2002). *Tauchmedizin*,
5th ed. Springer, Berlin. Coefficients tabulated as in Baker, E. C. (1998),
*Understanding M-values*.

### Models

- Haldane and Schreiner equations: Schreiner, H. R., Kelley, P. L. (1971).
  A pragmatic view of decompression. In *Underwater Physiology IV*,
  Academic Press, 205-219.
- M-values and gradient factors: Baker, E. C. (1998). *Understanding M-values*.
- Bubble dynamics: Epstein, P. S., Plesset, M. S. (1950). On the stability of
  gas bubbles in liquid-gas solutions. *J. Chem. Phys.* 18(11), 1505-1509.
- Bubble parameters (surface tension, diffusion, solubility, nucleus radius):
  Gernhardt, M. L. (1985), SAE Technical Paper 851337; Van Liew, H. D.,
  Burkard, M. E. (1993), *J. Appl. Physiol.* 75(5), 2293-2301.

Each source is also cited in the header of the file that implements it.

### Code

No third-party code is included in this repository. DecoTengu
(https://pypi.org/project/decotengu/) is used only by
`src/compare_decotengu.py`, as an external reference to validate our own
implementation; it is not part of the model.

### Use of AI

We used Claude (Anthropic) during this project:

- `src/tissues.c`: Claude explained the decompression equations and the C
  constructs we were unfamiliar with, and helped us find errors in our code.
- An early version of the Buhlmann model, fully generated by Claude, was used
  only as a reference to check our results. It gave the same tissue pressures
  on the example profile and was then removed from the repository.
- Claude was used to restructure the repository to the submission rules, to
  move the indicator calculations from Python into C, to connect the bubble
  model to the leading compartment, and to write the test suite, the figures,
  this README and a first draft of `docs/report.md`.

All equations, parameters and modelling choices were decided by us, and every
result in the report was produced by the code in this repository.
