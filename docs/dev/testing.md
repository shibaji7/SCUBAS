# Testing and the compatibility suite

`make test` runs everything; `make qa` runs every gate before a commit (lint, format, SPDX, release check, tests with coverage,
strict docs build). The same checks run in GitHub Actions (`tests`, `build`, `docs`, `security`).

## The compatibility suite (`tests/compat/`)

SCUBAS 0.1.9 is on PyPI and cited in papers, so its public API, file formats and numbers are pinned *before* anything else changes.
A change is accepted only if these tests stay unchanged and green.

| File | What it pins |
|---|---|
| `test_api_surface.py` | every module, class, method signature and the 19 `PROFILES` (snapshot in `baseline/api_surface.json`); new names are allowed, removals and changes fail |
| `test_behaviour.py` | numbers: the three conductivity tutorial cables, the March 1989 TAT-8 event, transfer functions, IAGA and CSV readers, the current source, FFT and distance helpers, the LITHO1.0 profile code on a synthetic grid (`baseline/behaviour.npz`, relative tolerance 1e-9) |
| `test_file_formats.py` | IAGA-2002 and CSV B-field input, gap handling, the two files `Cable.save` writes |
| `test_analytic.py` | closed forms from the tutorials: long and short cable end potentials, half-space impedance, equivalent-pi branch |
| `test_known_defects.py` | the known defects, below |
| `test_import_paths.py` | the import paths of the docs and examples, and that `import scubas` stays light and writes nothing |
| `test_litho_loader.py` | the LITHO1.0 loader without the network (a synthetic netCDF, `urlopen` mocked) |
| `test_examples_smoke.py` | the example scripts that make the tutorial figures still run (from a temporary copy) |

Regenerate the baselines **only** on the unchanged legacy code or for an approved change of a number or signature:
`make compat-baseline`, then review the diff and explain it in `CHANGELOG.md`. A real `LITHO1.0.nc` is not needed; a test that uses
one is marked `litho` and runs with `SCUBAS_LITHO1_PATH=/path/to/LITHO1.0.nc pytest -m litho`.

The suite runs on Python 3.11 to 3.13 with pandas 2 and pandas 3, and `build.yml` runs it against the installed wheel
(`SCUBAS_TEST_INSTALLED=1`, so it does not test the checkout by accident).

## Known defects

Behaviour of 0.1.9 that looks wrong but that users or published results may depend on is **recorded, not fixed**. Each is pinned in
`test_known_defects.py` as it is:

- `Direction.enumerate_key` cannot be called (it compares the class with a member, so no branch matches).
- `Current.compute_B_field` rescales the caller's array in place.
- `Cable._pot_end_cable_` and the other end-potential helpers round to 0.01 V, and `Vt(v)` is computed from the rounded values.
- The `unit` argument of those helpers is `"V"` or anything else, which means millivolts.
- Layer thicknesses are in metres although the `Site` docstrings say km.
- The LITHO1.0 model is downloaded over plain HTTP, without an integrity check, into `.scubas_config/` of the working directory the first time `ConductivityProfile` is used (see `SECURITY.md`).
- Two guards (`add_active_termination` before the E-field exists, `_pot_alongCS_` before the nodal solution) behave differently from what their messages suggest.
- `Preprocess.get_tapering_function` builds the cosine ramp from the elapsed time in seconds divided by the number of samples: a smooth ramp for one-second data only; for one-minute data it oscillates over the first and last tenth of the record.

One defect of 0.1.9 has been fixed in place, by exception: the scale of `scubas.utils.ifft`, which doubled every field computed from
a magnetic record ([ADR 0011](adr/0011-inverse-fft-scale-is-corrected.md)).

A fix is a separate pull request that you approve one by one; an output-changing fix goes behind a new function or option, never
silently, and updates the one test here and the changelog.

## Tests you add

A new or changed piece of physics gets an analytic test (a closed form, a limit, a symmetry such as "splitting a uniform cable
does not change the end potentials"), not a snapshot. Tests never use the network or random numbers without a fixed seed.

The documentation is tested too. `tests/test_docs_tables.py` checks the transmission-line table of the conduct tutorial against the code, and `tests/test_docs_model.py` checks the [Models pages](../model/index.md): every equation, written again from the papers in `scripts/model_reference.py`, against the code; the tables and spot values printed in the papers against the code; the numbers the pages quote (`docs/model/figures/numbers.json`) against what the scripts compute now; and that the code shown on the pages runs. After a change to the code or the scripts, run `make model-figures` and commit the new figures and numbers.

## Coverage

CI fails below 90% overall and below a floor per module (`[tool.scubas.coverage-floors]` in `pyproject.toml`). A floor only goes up.
