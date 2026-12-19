# WAM2layers: staged improvement plan

**Approach:** most of this fits in v3.x. Work goes upstream in small batches as soon as it is ready, and v4 only holds what really breaks users: new file formats and a new config layout.

## Code style: what every commit is held to
- The smallest diff that solves the problem. No reformatting, renaming or tidying along the way; that gets its own commit.
- A one-liner beats a helper. Add a function only if it is used twice, or names a step a scientist would recognise.
- Add an abstraction only when a second case needs it. Plain functions and arrays by default; a dataclass only if it clearly shortens signatures; one class for the simulation itself; no hierarchies, registries or wrappers.
- Prefer deleting. A refactor should normally end with fewer lines in `src/` than it started with; if not, the commit message says why.
- Use what numpy, xarray and pydantic already do before writing our own.
- The main loop stays readable from top to bottom, with docstrings explaining the physics, not the syntax.

## The four boundaries we are working towards
- **Reader:** dataset-specific files in, standard variables out.
- **Integration:** 3D fields in, two-layer states and fluxes out.
- **Solver:** `step(state, fluxes, source, sink, dt)`, numpy arrays in and out; no config, files or logging.
- **Simulation:** the only place that knows about time, config, logging and output.

## How we work
- The fork's `main` mirrors upstream. Each batch is one short branch of atomic commits that passes all tests, reviewed in the fork and then sent upstream as one PR, merged without squashing.
- The next batch builds on the previous one while that is in review, with at most two waiting upstream. No `v4` branch until "Zarr and new config".
- Explore uncertain ideas in a throwaway script first; only commit code once we know the path works and stays clean.
- Commits either keep results identical or change them on purpose, never both.

## v3.x: no breaking changes, in this order

**Green CI** (#535)
- Pin first: commit a `uv.lock` (exact versions with hashes) and let CI install with `uv sync --locked --extra dev`. `pip install wam2layers` stays unpinned for users.
- Pin every GitHub Action to a full commit hash, with the version in a comment (`uses: actions/checkout@<hash>  # v4.x.y`). Tags like `@v4` can be moved to malicious code. This matters most in `publish.yaml`, which can release to PyPI. Give the test workflow read-only permissions.
- Let Dependabot propose monthly updates of both the actions and `uv.lock`, so pinned doesn't become outdated.
- Then replace the two reference figures, generated from that lockfile. With the newest packages only these two tests fail; the maps look the same, the differences I see are small shifts in text and lines. The lockfile gives Python 3.11 an older xarray than 3.12 and 3.13, so check all three in your fork's CI.
- The lockfile hides problems with newer dependencies, which users do get through pip. So add a **separate weekly workflow** that runs the same tests with the newest versions (`uv sync --upgrade --extra dev`). It never blocks a PR; a failure there means "a dependency changed", a failure in normal CI means "we broke something".
- Last commit: take over PR #536 (xarray deprecations).

**Clean development setup**
- `uv sync --extra dev` creates a fresh `.venv` for this checkout. Your current install points to your other clone, so tests here silently run the wrong code. Document this as the standard setup; plain pip keeps working. Your uv (0.5.11) is old, so update it first.
- Linters, my proposal: **ruff only**, replacing black, isort and flake8. One tool, one short section in `pyproject.toml`.
- pre-commit stays, but only as the way to run ruff: the same pinned version locally (optional) and in CI (required).
- I tried it: the formatter changes about 30 lines in 4 files, and basic lint rules give 24 findings. One formatting commit, one for lint fixes.
- Drop mypy from the dev tools for now: it reports 21 errors and nobody runs it. Reconsider after "One simulation object".

**Vertical flux fix** (#539)
- Apply the division by cell area only to the divergence (two expressions), add the single-column test from the issue, and update the reference data.
- In a trial on one-day cases, total `e_track` changed by +0.25% and `p_track` by -1.4% (upper) and -3.0% (lower).
- Check first with @mullenkamp, whom you invited to make this PR. Then propose a release.

**Sturdier tests**
- Compare the plotted data instead of PNGs, so a package update no longer means new reference figures. Check all output variables by parametrizing the existing tests.
- Add regression cases where little code is needed: periodic, moving tagging region, restart.

**Physical tests** (#357)
I tried your idea of tracking forward and then backward, in a throwaway script:
- **Round trip works, with a limit.** With constant wind and no rain or evaporation, a blob moves to the right place and returns exactly to its starting point with all its mass. It doesn't return to its starting shape: upwind smearing happens in both directions, leaving half the peak after 48 hours each way. So test centre and mass, not the field. This also covers the plain advection case.
- **A stronger test for real data:** rain in B that came from A must be the same whether tracked forward from A or backward from B. On the Volta day the two agree within 1%, for two choices of regions. This checks both directions against each other, including rain, evaporation and vertical exchange.
- Add these two, each about 20 lines and without new helpers. Try the dateline and a resting atmosphere afterwards; skip solid-body rotation unless it turns out simple.

**Known bugs**, one commit each
- NaN fluxes at zero wind, cell area on non-square grids, restart (#309), `~` in paths, `levels: all`, and dew in CMIP, which seems to be subtracted from precipitation (not tested yet). Delete unused code.

**Reliable OPeNDAP** (#506)
- Likely cause, from the code: every hour of data opens the remote file twice and never closes it, and you found that a second open of the same file fails. The retry only catches `IndexError`, while users report `RuntimeError`.
- Proposed fix: open each daily file once, read the subdomain for the whole day in one go, and close it. That should also remove most of the waiting, and perhaps the retry code. Keep hourly reads for large local files if memory requires it.
- Try this in a short script against the 4TU server first; I couldn't connect to it today. If the server itself is the problem, stop, and recommend downloading first; then fix the cropping there (#513).

**One simulation object** (#361, #260)
- The two directions are nearly the same calculation: backward flips the fluxes and swaps source and sink. Forward, evaporation is the source and rain the sink; backward, the reverse. So one `step` function can serve both, given source, sink and the sign of time.
- First move numpy conversion, logging and file writing out of the numerics, then merge. Small steps, with identical results after each commit.
- On top, one small class that holds only config, time and state:
  `sim = Simulation(config)`, `sim.step()`, `sim.run()`, with the current fields available for plotting.
- The command line becomes `Simulation(config).run()`, replacing both `run_experiment` functions.
- `sim.step(backward=True)` is possible, but reversing halfway only makes sense for pure transport. With rain and evaporation, the tracked water means something different in each direction: "came from A" or "will rain in B".

**Pluggable input data**
- Split `preprocess()` into compute and write. On-the-fly preprocessing then means calling the compute part from the loop.
- CMIP7, with table and variable names as settings (#423).
- NextGEMS: integrate on healpix, then regrid only the 2D results to lat-lon, so the solver doesn't change.

**Faster solver**
- Try numba on the isolated `step`, and keep it only if the gain justifies the dependency; the baseline is 0.21 s per step at 0.25°. Coordinate with #538.

**Better plots**
- Plotting functions accept a dataset and return axes; fix `visualize input` (#498).

## v4: breaking changes only

**Zarr and new config**
- Zarr for intermediate data and output, replacing `xarray_append.py`, with one store per run that can be opened during the run for monitoring. Config in sections. Published netCDF and OPeNDAP input stays readable.
- Before release, go through all skills in [rseng-agent-skills](https://github.com/fdiblen/rseng-agent-skills) (so far we read five of the 67) and run its read-only `rseng-check` audit, without installing the pack. Adopt only what fits our code style rules.
- Before release: rerun the v3 paper cases, write a migration guide, and have others try a release candidate.

## Later, only if needed
Rust backend, dask decomposition, native healpix solver, second numerical scheme (#262), age and distance tracking (#306). "One simulation object" should make most of these possible, but we add no code in advance for them.

## Questions for you
1. Will the core team merge without squashing, and who can review a batch every week or two?
2. The vertical flux fix and some known bugs change results. Is that acceptable in v3.x releases with a clear changelog entry (my assumption)?
3. Should "Pluggable input data" or "Faster solver" come first? They are independent.
4. Is the core team fine with uv and ruff as the standard tools? Both affect every contributor.
