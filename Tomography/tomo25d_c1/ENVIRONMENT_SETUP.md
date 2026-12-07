# Python environment setup (tomo25d_c1)

The `"curved"` and `"multiscale"` tomography engines (`S01_tomo25dc_Launcher.m`
et al.) shell out to a local Python environment for the pyGIMLi solvers in
[`Solver_PyGIMLi/`](Solver_PyGIMLi/). That environment (`PythonEnv/`) is a
compiled, platform-specific venv and is **not** committed to git — instead,
[`Solver_PyGIMLi/requirements.txt`](Solver_PyGIMLi/requirements.txt) pins the
exact package versions so anyone can reproduce an identical environment
locally. This document is that reproduction recipe.

The `"straight"` engine (`Tomography.exe`, via `Solver_Tomo_RP/`) does not
need any of this — skip this document if you're only running `"straight"`.

## Prerequisites

- **Python 3.12.x** installed and reachable (any 3.12 patch version — the
  pinned wheels in `requirements.txt` are built for `cp312`). Check with:

  ```bash
  python --version
  ```

  If you don't have Python 3.12, install it from
  [python.org](https://www.python.org/downloads/) or via your usual package
  manager (conda, winget, etc.) — a dedicated conda env is *not* required,
  a plain system/venv-capable Python 3.12 install is enough.

- This repo cloned locally, with `tomo25d_c1/` as your working directory for
  the commands below.

## Setup steps

Run these from the `tomo25d_c1` pipeline root (same directory as
`S01_tomo25dc_Launcher.m`):

1. **Create the venv** at the exact path the MATLAB scripts expect
   (`env.PythonExec = env.DsHome + "\PythonEnv\Scripts\python.exe"`):

   ```bash
   python -m venv PythonEnv
   ```

2. **Install the pinned dependencies:**

   ```bash
   PythonEnv\Scripts\pip install -r Solver_PyGIMLi\requirements.txt
   ```

   This installs `pygimli`, `pgcore`, `pandas`, `matplotlib`, `scipy`, and
   their transitive dependencies at the exact versions validated against
   this pipeline (`pygimli==1.6.0`, `pandas==3.0.5`, `matplotlib==3.11.1`,
   `scipy==1.18.1`, `numpy==2.5.2` — see the file for the full pinned list).
   Expect ~5-10 minutes and roughly 400-450MB on disk.

3. **Verify the install:**

   ```bash
   PythonEnv\Scripts\python.exe -c "import pygimli; import scipy; import pandas; import matplotlib; print('OK:', pygimli.__version__)"
   ```

   A successful import of all four with no errors confirms the environment
   is ready. (The printed `pygimli.__version__` string may contain a local
   git-commit suffix picked up from this repo's own `.git` folder — that's
   a cosmetic quirk of pygimli's runtime version detection, not a problem.)

No further configuration is needed: `S01_tomo25dc_Launcher.m`,
`S02_int3Dc.m`, and the scripts under `tests/` already point at
`.\PythonEnv\Scripts\python.exe` relative to the pipeline root, so as long
as the venv lives at `tomo25d_c1\PythonEnv\`, they'll find it automatically.

## Notes

- **Don't commit `PythonEnv/`** — it's gitignored on purpose (compiled,
  Windows-specific, ~430MB; see the earlier discussion in
  `Solver_PyGIMLi/requirements.txt`'s header comment). Regenerate it with
  the steps above on each machine instead.
- **If you relocate `PythonEnv/`** to somewhere other than
  `tomo25d_c1\PythonEnv\` (e.g. off the network share onto local disk for
  I/O performance), you must manually update `env.PythonExec` in every
  script that sets it (`S01_tomo25dc_Launcher.m`, `S02_int3Dc.m`,
  `tests/smoke_test.m`, `tests/compare_multiscale_params.m`,
  `tests/compare_multiscale_secnodes.m`) — same manual-sync caveat that
  already applies to `tomoEngine`/`engineTag` across these files.
- **Updating pinned versions:** if you deliberately upgrade a package,
  regenerate the pin file from the working venv with
  `PythonEnv\Scripts\pip freeze > Solver_PyGIMLi\requirements.txt` and
  re-verify the solvers still reproduce expected results before committing.
