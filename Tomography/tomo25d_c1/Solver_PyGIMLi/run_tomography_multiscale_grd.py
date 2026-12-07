#!/usr/bin/env python3
"""
run_tomography_multiscale_grd.py - 2D curved-ray travel-time tomography
(pyGIMLi), MULTI-SCALE (coarse -> fine), wired to the MATLAB 2.5Dc launcher
(S01_tomo25dc_Launcher.m -> tomoSliceRunPyGIMLi.m).

This is the "multiscale" engine option. See run_tomography_curved_grd.py
(this same folder) for the "curved" option -- a single-grid inversion
solving the same problem, kept as a separate implementation (not a
parameterization of this one) so the two methods can be genuinely compared.

This is the curved-ray counterpart of 2.5Ds' straight-ray Tomography.exe: it
is called once per azimuth slice (baseline and monitor separately) with the
same 2D-projected pick file tomo25DSetup.m already produces for the
straight-ray pipeline, and it must produce a Golden-Software DSBB ".grd"
file on the *exact* same final pixel grid (geom.grid2d: nx, ny, dx, dz,
min_x, min_z) so the existing, unmodified S02_int3Dc.m/S03_t25dc_delivery.m/
S04_plot_tomo_cubesC.m scripts can read it exactly like they read a
straight-ray output.

This generalizes the previous single-grid implementation to the same
coarse-to-fine, warm-started multi-stage approach as this folder's own
run_tomography_multiscale.py (kept as the template):

  * --cell-sizes lists stage cell sizes coarsest-first (e.g. "8 4 2"). Each
    stage after the first is warm-started from the previous stage's own
    inverted model, bilinearly resized onto the new grid (scipy.ndimage.zoom)
    -- same mechanism as run_tomography_multiscale.py's
    interpolate_velocity_to_grid().
  * Unlike run_tomography_multiscale.py (which auto-sizes the domain from
    data extents, origin at x=0), the physical domain here is FIXED across
    every stage to exactly match geom.grid2d (width = nx*dx, depth = ny*dz,
    starting at min_x/min_z) -- required so the *final* stage lands cell-for
    -cell on the 2.5D* pipeline's pixel grid with no resampling step before
    writing the .grd. This means the domain and every cell size must all be
    evenly divisible (validated at startup); the final --cell-sizes value
    must equal --dx (== --dz, this pipeline only uses square cells).
  * Stage 1's starting model can be seeded from the same DSBB .grd the
    straight-ray pipeline already uses (--vel-init-grd), resampled onto
    stage 1's coarse grid, instead of only an analytic v(z) = a + b*z
    gradient -- same idea as the previous single-grid version of this
    script, just now feeding the coarsest stage instead of the only stage.
  * Output is written directly as a DSBB .grd (velocity in km/s, matching
    grd_write.m's exact byte layout and its min_x/max_x off-by-one
    convention) from the FINAL (finest) stage's result, not a .mat file.

Usage
-----
    python run_tomography_multiscale_grd.py --geom-file az10_BL.txt --out az10_BL.grd \
        --nx 100 --ny 60 --dx 2 --dz 2 --min-x -100 --min-z 0 \
        --cell-sizes 8 4 2 \
        --vel-init-grd velInit1d_2x2.grd --lam 1000 --secnodes 2 --azimuth 10
"""

from __future__ import annotations

import argparse
import logging
import struct
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fst2sgt import st2sgt  # noqa: E402

log = logging.getLogger("run_tomography_multiscale_grd")


# --------------------------------------------------------------------------- #
# DSBB .grd I/O (mirrors grd_read.m / grd_write.m byte-for-byte)
# --------------------------------------------------------------------------- #
def grd_read(path: str):
    """Read a Golden-Software DSBB binary grid. Returns (nx, ny, dx, dy,
    min_x, min_y, min_z, max_z, data) with data shaped (nx, ny), data[ix, iy]
    -- matches grd_read.m exactly, including its dx = (max_x-min_x)/nx
    convention (NOT /(nx-1))."""
    with open(path, "rb") as f:
        tag = f.read(4)
        if tag != b"DSBB":
            raise ValueError(f"{path}: not a DSBB binary grid file (tag={tag!r})")
        nx, ny = struct.unpack("<HH", f.read(4))
        min_x, max_x, min_y, max_y, min_z, max_z = struct.unpack("<6d", f.read(48))
        dx = (max_x - min_x) / nx
        dy = (max_y - min_y) / ny
        data = np.fromfile(f, dtype="<f4", count=nx * ny).reshape((nx, ny), order="F")
    return nx, ny, dx, dy, min_x, min_y, min_z, max_z, data


def grd_write(path: str, nx: int, ny: int, dx: float, dy: float,
              min_x: float, min_y: float, min_z: float, max_z: float,
              data: np.ndarray) -> None:
    """Write a Golden-Software DSBB binary grid. `data` must be shaped
    (nx, ny), data[ix, iy]. Mirrors grd_write.m exactly, including its
    max_x = min_x + (nx-1)*dx convention (an existing, deliberately
    reproduced quirk -- grd_read.m's dx = (max_x-min_x)/nx means a value
    written and re-read this way does not perfectly round-trip dx, but
    every .grd in this pipeline is written/read with this same pair, so
    the distortion is systematic and consistent across the whole pipeline)."""
    if data.shape != (nx, ny):
        raise ValueError(f"data shape {data.shape} != expected ({nx}, {ny})")
    with open(path, "wb") as f:
        f.write(b"DSBB")
        f.write(struct.pack("<HH", nx, ny))
        f.write(struct.pack("<6d", min_x, min_x + (nx - 1) * dx,
                             min_y, min_y + (ny - 1) * dy, min_z, max_z))
        f.write(np.asarray(data, dtype="<f4").tobytes(order="F"))


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Multi-scale curved-ray 2D travel-time tomography (pyGIMLi) for one 2.5Dc azimuth slice.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    io = p.add_argument_group("input / output")
    io.add_argument("--geom-file", required=True, type=str,
                     help="2D-projected pick file from tomo25DSetup.m "
                          "(5 whitespace columns: sou_x sou_z rec_x rec_z fb_pick_ms).")
    io.add_argument("--out", required=True, type=str, help="Output .grd path (final/finest stage).")
    io.add_argument("--azimuth", type=int, default=0, help="Azimuth label, for logging/plot titles.")

    grid = p.add_argument_group("final grid (must match geom.grid2d in the MATLAB launcher)")
    grid.add_argument("--nx", type=int, required=True)
    grid.add_argument("--ny", type=int, required=True)
    grid.add_argument("--dx", type=float, required=True)
    grid.add_argument("--dz", type=float, required=True)
    grid.add_argument("--min-x", type=float, required=True)
    grid.add_argument("--min-z", type=float, required=True)

    stages = p.add_argument_group("multi-scale stages")
    stages.add_argument("--cell-sizes", type=float, nargs="+", default=None, metavar="SIZE",
                         help="Stage cell sizes (m), coarsest first. The LAST value must equal "
                              "--dx (== --dz). Every value must evenly divide the fixed physical "
                              "domain (nx*dx by ny*dz) and every earlier (coarser) value must be "
                              "an integer multiple of every later one. Default: auto-built as a "
                              "coarse->fine chain ending at --dx (e.g. dx=2 -> [8, 4, 2]).")

    model = p.add_argument_group("starting model (stage 1 only)")
    model.add_argument("--vel-init-grd", type=str, default=None,
                        help="Initial velocity .grd (km/s, on the FINAL --nx/--ny/... grid). "
                             "If given, resampled onto stage 1's coarse grid and used as its "
                             "start model. Otherwise stage 1 falls back to the analytic gradient "
                             "v(z) = a + b*z (m/s). Later stages always warm-start from the "
                             "previous stage's own inverted model.")
    model.add_argument("--a", type=float, default=1800, help="Fallback gradient: v at z=min_z (m/s).")
    model.add_argument("--b", type=float, default=9, help="Fallback gradient: dv/dz (m/s per m).")

    inv = p.add_argument_group("inversion (applied at every stage)")
    inv.add_argument("--secnodes", type=int, default=2, help="Secondary nodes per edge.")
    inv.add_argument("--lam", type=float, default=1000, help="Regularization parameter.")
    inv.add_argument("--zweight", type=float, default=1, help="Depth weighting factor.")

    plot = p.add_argument_group("output control")
    plot.add_argument("--plot", action="store_true",
                       help="Save a QC plot per stage (off by default -- this script runs many "
                            "times per launcher pass).")
    plot.add_argument("--vmin", type=float, default=1400)
    plot.add_argument("--vmax", type=float, default=2600)
    plot.add_argument("--dpi", type=int, default=150)
    plot.add_argument("-v", "--verbose", action="store_true")

    return p.parse_args(argv)


def resolve_cell_sizes(cell_sizes, dx: float, width: float, depth: float) -> list[float]:
    """Fill in the default coarse->fine chain if --cell-sizes wasn't given, then
    validate the full chain against the fixed domain (mirrors
    run_tomography_multiscale.py's validate_cell_sizes, plus the extra
    domain-divisibility + "must end at dx" checks this fixed-domain variant needs)."""
    if cell_sizes is None:
        chain = [dx]
        for mult in (2, 4):
            candidate = dx * mult
            if (width % candidate == 0) and (depth % candidate == 0):
                chain.insert(0, candidate)
            else:
                break
        cell_sizes = chain

    if len(cell_sizes) < 1:
        raise ValueError("--cell-sizes needs at least one value.")
    if any(cs <= 0 for cs in cell_sizes):
        raise ValueError("--cell-sizes values must be positive.")
    if abs(cell_sizes[-1] - dx) > 1e-9:
        raise ValueError(f"The last --cell-sizes value ({cell_sizes[-1]}) must equal --dx ({dx}) "
                          "so the final stage lands on the pipeline's pixel grid.")

    coarsest = cell_sizes[0]
    for cs in cell_sizes:
        ratio = coarsest / cs
        if abs(ratio - round(ratio)) > 1e-9:
            raise ValueError(f"Cell size {cs} does not evenly divide the coarsest cell size "
                              f"{coarsest}. Every later cell size must be an integer divisor of "
                              "cell_sizes[0] (e.g. 8 4 2).")
        if abs((width / cs) - round(width / cs)) > 1e-9 or abs((depth / cs) - round(depth / cs)) > 1e-9:
            raise ValueError(f"Cell size {cs} does not evenly divide the fixed domain "
                              f"({width} x {depth}).")
    return cell_sizes


# --------------------------------------------------------------------------- #
# Input parsing
# --------------------------------------------------------------------------- #
def load_geom_pick_file(geom_file: Path):
    """Read tomo25DSetup.m's 5-column output positionally, convert to the
    tab-separated (sou_x, sou_y, rec_x, rec_y, fb_time) shape fst2sgt.st2sgt
    already expects (column names, ms first-break times), and hand off to it
    unchanged -- reusing its source/receiver dedup + station-indexing logic
    rather than reimplementing it."""
    df = pd.read_csv(geom_file, sep=r"\s+", header=None, skiprows=1,
                      names=["sou_x", "sou_y", "rec_x", "rec_y", "fb_time"])

    tmp_tsv = tempfile.NamedTemporaryFile(suffix=".tsv", delete=False, mode="w", newline="")
    df.to_csv(tmp_tsv.name, sep="\t", index=False)
    tmp_tsv.close()

    tmp_sgt = tempfile.NamedTemporaryFile(suffix=".sgt", delete=False)
    tmp_sgt.close()
    st2sgt(tmp_tsv.name, tmp_sgt.name)

    import pygimli as pg
    data = pg.load(tmp_sgt.name, verbose=False)

    Path(tmp_tsv.name).unlink(missing_ok=True)
    Path(tmp_sgt.name).unlink(missing_ok=True)

    sou = df[["sou_x", "sou_y"]].drop_duplicates().to_numpy()
    rec = df[["rec_x", "rec_y"]].drop_duplicates().to_numpy()
    log.info("Sources: %d  Receivers: %d  Picks: %d", len(sou), len(rec), len(df))
    return data, sou, rec


# --------------------------------------------------------------------------- #
# Mesh / model
# --------------------------------------------------------------------------- #
def build_stage_mesh(cell_size: float, min_x: float, min_z: float, width: float, depth: float):
    """Structured mesh for one stage, on the *fixed* physical domain (same for
    every stage) at this stage's cell_size -- matches Tomo.cpp's
    cell_coords() convention (cell i spans [start+i*d, start+(i+1)*d)).
    Returns (mesh, rows, cols) where rows=depth-cells, cols=offset-cells --
    the same (ny, nx) raster convention used throughout this script."""
    import pygimli as pg

    cols = round(width / cell_size)
    rows = round(depth / cell_size)
    x_nodes = np.linspace(min_x, min_x + cols * cell_size, cols + 1)
    z_nodes = np.linspace(min_z, min_z + rows * cell_size, rows + 1)
    mesh = pg.createGrid(x=x_nodes, y=z_nodes, marker=2)
    return mesh, rows, cols


def interpolate_velocity_to_grid(values, coarse_size, fine_size):
    """Resize a per-cell structured-grid velocity model (raster order (ny,nx),
    i.e. reshape(coarse_size[0], coarse_size[1]) = (depth-rows, offset-cols))
    onto a different grid, via the same scipy.ndimage.zoom approach
    run_tomography_multiscale.py uses for its warm-start interpolation.
    Works for both up- and down-sampling (stage-to-stage refinement, and
    resampling --vel-init-grd down onto stage 1's coarse grid)."""
    from scipy.ndimage import zoom

    coarse = np.asarray(values, dtype=float).reshape(coarse_size[0], coarse_size[1])
    factors = (fine_size[0] / coarse_size[0], fine_size[1] / coarse_size[1])
    fine = zoom(coarse, factors, order=1, mode="nearest")
    fine = fine[: fine_size[0], : fine_size[1]]
    if fine.shape != (fine_size[0], fine_size[1]):
        raise RuntimeError(f"Interpolated grid shape {fine.shape} != expected {tuple(fine_size)}")
    return fine


def stage1_start_model(vel_init_grd, rows1, cols1, nx, ny, a, b, min_z, cell_size1):
    """Returns stage 1's per-cell velocity model in m/s, raster-ordered
    (rows1, cols1) = (ny, nx). Resampled from --vel-init-grd (on the FINAL
    nx x ny grid) if given, else an analytic v(z) = a + b*z gradient."""
    if vel_init_grd is not None:
        gnx, gny, gdx, gdy, gmin_x, gmin_y, gmin_z, gmax_z, data = grd_read(vel_init_grd)
        if (gnx, gny) != (nx, ny):
            raise ValueError(
                f"--vel-init-grd grid ({gnx}x{gny}) does not match the final --nx/--ny ({nx}x{ny})."
            )
        vel_kms_final = data.T * 1000.0  # (nx,ny)[ix,iy] -> (ny,nx)[iz,ix], m/s
        vel_ms = interpolate_velocity_to_grid(vel_kms_final, (ny, nx), (rows1, cols1))
        log.info("Stage 1 start model: %s resampled to %dx%d (km/s range %.3f-%.3f)",
                  vel_init_grd, rows1, cols1, float(data.min()), float(data.max()))
        return vel_ms
    else:
        z = min_z + cell_size1 * (np.arange(rows1) + 0.5)
        vel_col = a + b * z  # m/s, per depth row
        vel_ms = np.tile(vel_col[:, None], (1, cols1))
        log.info("Stage 1 start model: analytic gradient v(z) = %.1f + %.2f*z (m/s)", a, b)
        return vel_ms


def run_inversion(data, mesh, secnodes, lam, zweight, start_vel_ms, verbose):
    import pygimli.physics.traveltime as tt

    manager = tt.TravelTimeManager(data)
    kwargs = dict(mesh=mesh, secNodes=secnodes, lam=lam, verbose=verbose, zWeight=zweight)
    kwargs["startModel"] = 1.0 / start_vel_ms.flatten(order="C")
    kwargs["useGradient"] = False
    model = manager.invert(**kwargs)
    return manager, model


def save_plot(outfile, azimuth, stage, cell_size, sou, rec, mesh, start_vel_ms, model, manager,
              vmin, vmax, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pygimli as pg

    fig, axs = plt.subplots(1, 3, figsize=(10, 8))
    plt.suptitle(f"2.5Dc curved-ray tomography - azimuth {azimuth} - stage {stage} ({cell_size} m)",
                 fontsize=13, fontweight="bold")

    axs[0].set(title="Starting velocity")
    axs[0].invert_yaxis()
    pg.show(mesh, start_vel_ms.flatten(order="C"), label="Vp (m/s)", cMin=vmin, cMax=vmax, cMap="jet", ax=axs[0])

    axs[1].set(title="Inverted velocity")
    axs[1].invert_yaxis()
    pg.show(mesh, model, label="Vp (m/s)", cMin=vmin, cMax=vmax, cMap="jet", ax=axs[1])

    axs[2].set(title="Ray coverage")
    axs[2].invert_yaxis()
    manager.showCoverage(ax=axs[2], cMap="Oranges")
    manager.drawRayPaths(ax=axs[2], color="k", alpha=0.5, linewidth=0.05)

    for ax in axs:
        ax.plot(sou[:, 0], sou[:, 1], "b*")
        ax.plot(rec[:, 0], rec[:, 1], "r.")

    plt.tight_layout()
    fig.savefig(outfile, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    log.info("Saved plot: %s", outfile)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    args = parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                         format="%(asctime)s - %(levelname)s - %(message)s")

    width = args.nx * args.dx
    depth = args.ny * args.dz
    if abs(args.dx - args.dz) > 1e-9:
        raise ValueError(f"--dx ({args.dx}) must equal --dz ({args.dz}) -- this pipeline only "
                          "supports square cells (matches geom.grid2d.dx == geom.grid2d.dz).")
    cell_sizes = resolve_cell_sizes(args.cell_sizes, args.dx, width, depth)
    log.info("Stages (coarsest -> finest): %s  (%d stages, fixed domain %g x %g)",
              cell_sizes, len(cell_sizes), width, depth)

    data, sou, rec = load_geom_pick_file(Path(args.geom_file))

    prev_model = None
    prev_size = None
    final_manager = final_model = final_mesh = None

    for stage, cell_size in enumerate(cell_sizes, start=1):
        mesh, rows, cols = build_stage_mesh(cell_size, args.min_x, args.min_z, width, depth)
        size = (rows, cols)

        if stage == 1:
            start_vel = stage1_start_model(args.vel_init_grd, rows, cols, args.nx, args.ny,
                                            args.a, args.b, args.min_z, cell_size)
        else:
            log.info("Stage %d: warm-starting from stage %d's inverted model (grid %s -> %s).",
                      stage, stage - 1, prev_size, size)
            start_vel = interpolate_velocity_to_grid(prev_model, prev_size, size)

        log.info("Stage %d/%d: running curved-ray inversion (cell size = %g m, grid %dx%d)...",
                  stage, len(cell_sizes), cell_size, rows, cols)
        manager, model = run_inversion(data, mesh, args.secnodes, args.lam, args.zweight,
                                        start_vel, args.verbose)

        if args.plot:
            save_plot(Path(args.out).with_name(f"{Path(args.out).stem}_stage{stage}.png"),
                       args.azimuth, stage, cell_size, sou, rec, mesh, start_vel, model, manager,
                       args.vmin, args.vmax, args.dpi)

        prev_model = np.asarray(model, dtype=float).reshape(rows, cols)  # m/s, [iz,ix]
        prev_size = size
        final_manager, final_model, final_mesh = manager, model, mesh

    # Final stage's grid is guaranteed == (args.ny, args.nx) since cell_sizes[-1] == args.dx.
    vel_ny_nx = np.asarray(final_model, dtype=float).reshape(args.ny, args.nx)  # [iz, ix], m/s
    vel_kms_nx_ny = (vel_ny_nx / 1000.0).T  # -> (nx, ny), [ix, iy], km/s

    grd_write(args.out, args.nx, args.ny, args.dx, args.dz, args.min_x, args.min_z,
              float(vel_kms_nx_ny.min()), float(vel_kms_nx_ny.max()), vel_kms_nx_ny)
    log.info("Wrote: %s (Vp range %.3f-%.3f km/s)", args.out,
              float(vel_kms_nx_ny.min()), float(vel_kms_nx_ny.max()))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
