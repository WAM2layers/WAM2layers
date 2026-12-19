# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

WAM2layers is an atmospheric moisture tracking model: it determines where precipitation originally evaporated (backward tracking) or where evaporated moisture ends up (forward tracking), using a two-layer representation of the atmosphere.

## Commands

```sh
pip install -e .[dev]          # extras: viz (cartopy), arco (zarr, gcsfs), docs, complete

pytest tests/                  # run from the repo root: tests use relative paths
pytest tests/test_workflow.py  # end-to-end regression tests
pytest tests/test_workflow.py::TestBacktrack::test_backtrack_result

black . && isort .             # or: pre-commit run
mypy src/ --install-types --ignore-missing-imports

sphinx-build -nW --keep-going -b html docs docs/_build/html
```

CI only runs pytest (Python 3.11-3.13), not the linters or mypy.

If several checkouts exist, check that `python -c "import wam2layers; print(wam2layers.__file__)"` points at this one. Otherwise pytest silently tests the other copy; prefix commands with `PYTHONPATH=src` to force this source.

Typical model run:

```sh
wam2layers download example-input-eiffel
cd example-input-eiffel
wam2layers preprocess era5 config-eiffel.yaml   # or cmip, arco-era5
wam2layers track config-eiffel.yaml
wam2layers visualize output config-eiffel.yaml
```

## Architecture

`cli.py` (Click) is the entry point. Preprocessing, tracking and visualization are separate stages that communicate only through a shared YAML config and netCDF files on disk.

**Config** (`config.py`): one Pydantic model covers all stages. Loading a config has side effects: it creates `preprocessed_data_folder` and `output_folder`. The docstring below each field is the user documentation, pulled into Sphinx by autodoc. `to_string()` handles the date fields separately, so a new date option must be added there and in `convert_dates`.

**Preprocessing** (`preprocessing/`): each source module (`era5.py`, `cmip.py`, `arco.py`) provides `get_input_data(datetime, config)`, returning a dataset with standardized names (plus global attributes, except for CMIP). `input_validation.py` defines that contract; it differs between `model_levels` (needs `dp`) and `pressure_levels` (needs surface `qs`, `us`, `vs`). `shared.py` dispatches to the source and integrates vertically into two layers, writing one `YYYY-MM-DD_fluxes_storages.nc` per day. A new source needs a module, a branch in `shared.get_input_data`, and a CLI command.

**Tracking** (`tracking/`): `backtrack.py` and `forwardtrack.py` are deliberately parallel implementations of `initialize`, the time loop (`run_experiment`) and a single step, sharing numerics from `core.py`. A change to one usually needs its mirror in the other.
- Each step uses states `S0` and `S1` at times `t0 < t1` and fluxes `F` at the midpoint `th`. This ordering also holds when backtracking; time then steps down and the fluxes change sign.
- `io.load_data` interpolates linearly from `input_frequency` to `timestep`. Slices are cached, and `load_slice` returns a deep copy because the time loop modifies fluxes in place.
- The vertical flux is not an input: `calculate_fz` computes it as the closure term of the moisture balance. `stabilize_fluxes` first limits horizontal fluxes to satisfy the CFL criterion.
- Accumulated output fields are reset after each write; the `s_track_*_restart` fields carry the state on. `losses` and `gains` keep account of water removed or added by boundaries and clipping.

## Conventions

- Latitude is decreasing and longitude runs from -180 to 180. A bounding box is `[west, south, east, north]`; `west > east` means it crosses the antimeridian and the data gets rolled.
- Precipitation and evaporation are both positive; vertical flux is positive downward.
- Model times are cftime objects, to support non-standard calendars. Use the helpers in `utils/calendar.py` instead of pandas or datetime equivalents.
- Every output variable needs an entry in `reference/variables.py`, or writing fails.
- `preprocessed_data_folder` can be a URL (OPeNDAP), so don't assume it is a `Path` in tracking code.
- Add user-visible changes to `CHANGELOG.md` under "Unreleased", and new dependencies to `pyproject.toml`.

## Tests

`tests/test_workflow.py` runs the CLI through session-scoped fixtures and compares results with `tests/test_data/verify_output/` (rtol 1e-5). On a mismatch, the failure message gives the `cp` command to update the reference data; only do that when the numerical change is intended.

The `TestVisualize` image comparisons are sensitive to the environment: with some dependency versions they fail only because the colorbar label differs (`e_track` instead of the long name and units). Compare the images before assuming a regression.

## Working towards upstream

Work is prepared in a fork (`Peter9192/WAM2layers`) and goes to `WAM2layers/WAM2layers` in small PRs. `PLAN.md` lists what comes next.

- `main` mirrors upstream; never commit to it or merge fork PRs into it.
- `develop` (fork only) starts with this file and `PLAN.md`, and collects batches of work so they can be used together before upstream has them. Never open an upstream PR from `develop`: it would include these two files.
- Start each batch on its own branch from `develop`, so it can build on batches that are already there, and merge it back when it is ready.
- To send a batch upstream, first copy it onto `main`, which leaves out `CLAUDE.md`, `PLAN.md` and the other batches: `git switch -c <batch>-upstream <batch>`, then `git rebase --onto main <commit where the batch started>`. Run the tests again there. A batch that needs another one has to wait until that one is upstream.
- Upstream only allows squash merging, so one PR becomes one commit there. Give each PR one purpose that fits in its title, and split anything whose separate steps should stay visible.
- After upstream merges a batch: sync `main` and merge it into `develop`.
- Let contributors' own PRs be merged instead of copying their commits into ours. If CI fails for another reason, fix that in a separate PR first, then update their branch from `main`.
- The core maintainers have little time: keep PRs quick to review and add no recurring chores.
- Opening, changing or merging anything upstream, or pushing to a contributor's branch, needs explicit approval.
- CI only runs on PRs to `main`. To test a branch on GitHub, open a PR to `main` inside the fork and close it without merging.
