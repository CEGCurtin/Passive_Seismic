<p align="center">
  <img src="docs/assets/logo.svg" alt="Tomography 2.5Dc logo" width="160">
</p>

<h1 align="center">Tomography 2.5Dc</h1>

<p align="center">
  <b>Time-lapse 2.5D first-arrival traveltime tomography with straight, curved and multiscale ray engines.</b><br>
  A MATLAB pipeline that turns first-break picks into baseline-vs-monitor P-wave velocity change cubes.
</p>

<p align="center">
  <img alt="MATLAB R2022b+" src="https://img.shields.io/badge/MATLAB-R2022b%2B-0076A8">
  <img alt="Python 3.12" src="https://img.shields.io/badge/Python-3.12-3776AB">
  <img alt="pyGIMLi 1.6.0" src="https://img.shields.io/badge/pyGIMLi-1.6.0-2C7A6C">
  <img alt="Platform: Windows" src="https://img.shields.io/badge/platform-Windows-3E5568">
</p>

<p align="center">
  <img src="tomo25d_c1/delivery/tomo_TTfull_multiscale/tomo_TTfull_monitor_14/pics/tomo_TTfull_monitor_14.png" alt="3D Vp-difference cube for monitor 14: velocity change around the Brumbys fault, wells and surface geophone array" width="900">
</p>
<p align="center"><sub>Monitor 14, <code>multiscale</code> engine: Vp difference against the baseline, with the Brumbys fault surface, both wells and the surface geophone array.</sub></p>

---

## What it does

A downhole source fires into a surface geophone array. Rather than invert the full 3D volume, the pipeline slices the survey into **2D vertical sections at many azimuths** around the source well, inverts each section on its own, and stitches the results back into a 3D cube. That is the "2.5D" approach. Running the same procedure on a baseline survey and on each monitor survey, then differencing the two cubes, gives a time-lapse map of P-wave velocity change.

The 2D inversion step is pluggable. Three engines solve the same problem on the same grid, so their results can be compared directly:

| Engine | `tomoEngine` | Solver | Rays | Notes |
|---|---|---|---|---|
| Straight ray | `"straight"` | `Tomography.exe` (C++ Tomo2D) | straight | Fastest. The original engine. |
| Curved ray | `"curved"` | pyGIMLi, single grid | curved (fast marching) | One mesh at the final resolution, one inversion. |
| Multiscale | `"multiscale"` | pyGIMLi, coarse to fine | curved (fast marching) | Cell sizes such as `8 4 2` m, each stage warm-started from the last. Slowest. |

Each engine writes into its own `jobs/tomo_TTfull_<engine>/` and `delivery/tomo_TTfull_<engine>/` folders, so switching engines never overwrites another engine's results.

## Pipeline

```
 picks/ + misc/            first-break picks, well and fault geometry
      |
 S01  Launcher             pick -> 2D section per azimuth -> invert baseline + monitor  -> .grd slices
      |
 S02  Interpolate          azimuth slices -> scattered 3D interpolation -> cube_*.mat (Vg_bl, Vg_mt, vd)
      |                                                                   |
 S03  Deliver              .grd slices -> SEG-Y, one file per azimuth       |
                                                                          |
 S04  Plot                 cube + wells + fault + geophones -> PNG per monitor
```

| Script | Role | Output |
|---|---|---|
| [`S01_tomo25dc_Launcher.m`](tomo25d_c1/S01_tomo25dc_Launcher.m) | Builds the per-azimuth 2D problems and runs the chosen engine for baseline and monitor. | `jobs/<job>/<monitor>/tomo2D_az<N>_{BL,MT}.grd` |
| [`S02_int3Dc.m`](tomo25d_c1/S02_int3Dc.m) | Maps every 2D slice back to world coordinates and interpolates to a regular 3D grid. | `cube_tomo_TTfull_monitor_<N>.mat` |
| [`S03_t25dc_delivery.m`](tomo25d_c1/S03_t25dc_delivery.m) | Exports each slice as SEG-Y with CDP coordinates. | `delivery/<job>/<monitor>/sgy/*.sgy` |
| [`S04_plot_tomo_cubesC.m`](tomo25d_c1/S04_plot_tomo_cubesC.m) | Renders the 3D difference volume with fault surface, wells and geophones. | `delivery/<job>/<monitor>/pics/*.png` |

## Repository layout

```
tomo25d_c1/
├── S01_tomo25dc_Launcher.m        pipeline scripts, run in order
├── S02_int3Dc.m
├── S03_t25dc_delivery.m
├── S04_plot_tomo_cubesC.m
├── tomo_matlab_functions/         setup, slice runners, .grd and SEG-Y I/O
├── Solver_PyGIMLi/                curved + multiscale solvers, requirements.txt
├── Solver_Tomo_RP/                Tomography.exe and its C++ source (Tomo2D)
├── picks/                         first-break picks (raw and smoothed)
├── misc/                          fault surface, injection logs
├── grids/  vel/                   initial 1D velocity model
├── jobs/                          created on first run: per-engine .grd slices and cubes
├── delivery/                      per-engine SEG-Y and figures
├── tests/                         smoke test and multiscale comparisons (gitignored output)
└── ENVIRONMENT_SETUP.md           Python environment recipe
```

## Quick start

**Requirements:** Windows, MATLAB R2022b or newer. Python 3.12 is only needed for the `curved` and `multiscale` engines.

1. **Clone the repository**

   ```powershell
   git clone https://github.com/CEGCurtin/Passive_Seismic.git
   cd Passive_Seismic\Tomography\tomo25d_c1
   ```

2. **Set up Python** (skip if you only use the `straight` engine). The venv is not committed; a pinned `requirements.txt` rebuilds it:

   ```powershell
   python -m venv PythonEnv
   PythonEnv\Scripts\pip install -r Solver_PyGIMLi\requirements.txt
   ```

   Details and verification: [ENVIRONMENT_SETUP.md](tomo25d_c1/ENVIRONMENT_SETUP.md).

3. **Choose an engine and the monitors to process.** At the top of each of `S01`, `S02`, `S03` and `S04`, set the same value:

   ```matlab
   tomoEngine = "multiscale";   % "straight" | "curved" | "multiscale"
   ```

   > **Keep it in sync.** The engine switch is a per-script variable, not shared state. Every script must carry the same `tomoEngine`, because it selects which `jobs/` and `delivery/` folder is read.

4. **Run the scripts in order** from the `tomo25d_c1` folder, in MATLAB or from a shell:

   ```powershell
   matlab -batch "run('S01_tomo25dc_Launcher.m')"
   matlab -batch "run('S02_int3Dc.m')"
   matlab -batch "run('S03_t25dc_delivery.m')"
   matlab -batch "run('S04_plot_tomo_cubesC.m')"
   ```

   A full production run is many 2D inversions (azimuths x monitors x baseline/monitor). The curved engines re-trace rays in every iteration, so expect them to take much longer than `straight`.

## Configuration

The knobs you will most likely touch, all near the top of the scripts:

| Setting | Where | Meaning |
|---|---|---|
| `tomoEngine` | S01-S04 | Ray engine, see above. |
| `Monitors_List`, `Cables_Only` | S01-S03 | Which monitor surveys to process, and whether each used cables only. |
| `pathPreset` | S01, S02 | `0` raw first-break picks, `1` smoothed and QC'd picks. |
| `azims` / `az_step` | S01, S02 | Azimuths of the 2D sections (2 degree steps over 0-180). |
| `geom.grid2d.*` | S01, S02 | 2D grid: 100 x 60 cells at 2 m, velocity bounds 1.8-3.0 km/s. |
| `env.pg.lam`, `zweight`, `secnodes` | S01 | pyGIMLi regularisation, vertical weighting and secondary-node count. |
| `env.pg.cellSizes` | S01 | Multiscale stage cell sizes, coarsest first (default `[8 4 2]`; the last must equal `geom.grid2d.dx`). |

## Smoke test

Before committing to a full run, check the wiring for one engine with a reduced problem (2 azimuths, 6 sources, 1 monitor):

```powershell
matlab -batch "run('tests\smoke_test.m')"
```

Set `tomoEngine` in the test to try each engine. Output goes to the gitignored `tests/jobs/`.

## Notes

- **Windows only.** Paths use backslashes and the straight-ray solver is a Windows executable. The pyGIMLi scripts are portable, but the MATLAB launchers are not.
- **No pre-computed `jobs/` output.** The 1.2 GB of per-engine inversion output (`.grd` slices and 3D cubes) is not in this repository. Run S01 and S02 to regenerate it; `delivery/` holds the final figures.
- **Logs are not committed.** `Tomography.exe` appends to `log.txt` forever, and it had already passed 90 MB. All `log*.txt` files are gitignored.
- **Grid consistency.** Every engine writes Golden Software DSBB `.grd` files on the identical `geom.grid2d` pixel grid, which is what lets S02-S04 work unchanged across engines.

## Acknowledgements

- **Tomo2D**, the straight-ray solver (C++ source in [`Solver_Tomo_RP/`](tomo25d_c1/Solver_Tomo_RP/)), by Roman Pevzner, Curtin University.
- **[pyGIMLi](https://www.pygimli.org/)** for the curved-ray fast-marching traveltime inversion.

## License

Released under the [MIT License](../LICENSE). The Tomo2D source and `Tomography.exe` in [`Solver_Tomo_RP/`](tomo25d_c1/Solver_Tomo_RP/) are third-party work by Roman Pevzner and are not covered by this license.
