#!/usr/bin/env python3
"""
run_tomography_curved_grd.py - 2D curved-ray travel-time tomography (pyGIMLi),
SINGLE-GRID, wired to the MATLAB 2.5Dc launcher
(S01_tomo25dc_Launcher.m -> tomoSliceRunPyGIMLi.m).

This is the curved-ray counterpart of 2.5Ds' straight-ray Tomography.exe: it is
called once per azimuth slice (baseline and monitor separately) with the same
2D-projected pick file tomo25DSetup.m already produces for the straight-ray
pipeline, and it must produce a Golden-Software DSBB ".grd" file on the *exact*
same pixel grid (geom.grid2d: nx, ny, dx, dz, min_x, min_z) so the existing,
unmodified S02_int3Dc.m/S03_t25dc_delivery.m/S04_plot_tomo_cubesC.m scripts can
read it exactly like they read a straight-ray output.

This is the "curved" engine option: ONE mesh, built directly at the final
geom.grid2d resolution, ONE TravelTimeManager.invert() call. See
run_tomography_multiscale_grd.py (this same folder) for the "multiscale"
option -- a coarse->fine, warm-started multi-stage pipeline solving the same
problem, kept as a separate implementation (not a parameterization of this
one) so the two methods can be genuinely compared.

Differences from run_tomography.py / run_tomography_multiscale.py in the
original 2D/pyGIMLi_OtwayCW_03_2026_backup/ folder (both left there untouched
-- they serve a different survey):

  * Input parsing is positional (5 whitespace columns: sou_x sou_z rec_x rec_z
    fb_pick_ms), matching tomo25DSetup.m's output exactly, instead of assuming
    specific column names. The file's own header line (if any) is ignored.
    First-break times are in milliseconds (same convention as this folder's
    own fst2sgt.py, which already divides by 1000).
  * The pyGIMLi structured mesh is built on an *explicit* grid (--nx/--ny/
    --dx/--dz/--min-x/--min-z) instead of being auto-sized from data extents
    with an x-origin of 0, so the inverted model lands cell-for-cell on the
    2.5D* pipeline's fixed pixel grid -- no resampling/alignment step needed.
  * The starting model can be seeded directly from the same DSBB .grd the
    2.5Ds pipeline already uses (--vel-init-grd), instead of only an analytic
    v(z) = a + b*z gradient.
  * Output is written directly as a DSBB .grd (velocity in km/s, matching
    grd_write.m's exact byte layout and its min_x/max_x off-by-one
    convention), not a .mat file.

Usage
-----
    python run_tomography_curved_grd.py --geom-file az10_BL.txt --out az10_BL.grd \
        --nx 100 --ny 60 --dx 2 --dz 2 --min-x -100 --min-z 0 \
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

log = logging.getLogger("run_tomography_curved_grd")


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
        description="Single-grid curved-ray 2D travel-time tomography (pyGIMLi) for one 2.5Dc azimuth slice.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    io = p.add_argument_group("input / output")
    io.add_argument("--geom-file", required=True, type=str,
                     help="2D-projected pick file from tomo25DSetup.m "
                          "(5 whitespace columns: sou_x sou_z rec_x rec_z fb_pick_ms).")
    io.add_argument("--out", required=True, type=str, help="Output .grd path.")
    io.add_argument("--azimuth", type=int, default=0, help="Azimuth label, for logging/plot titles.")

    grid = p.add_argument_group("grid (must match geom.grid2d in the MATLAB launcher)")
    grid.add_argument("--nx", type=int, required=True)
    grid.add_argument("--ny", type=int, required=True)
    grid.add_argument("--dx", type=float, required=True)
    grid.add_argument("--dz", type=float, required=True)
    grid.add_argument("--min-x", type=float, required=True)
    grid.add_argument("--min-z", type=float, required=True)

    model = p.add_argument_group("starting model")
    model.add_argument("--vel-init-grd", type=str, default=None,
                        help="Initial velocity .grd (km/s, same grid as --nx/--ny/...). "
                             "If given, used as the inversion start model. Otherwise falls "
                             "back to the analytic gradient v(z) = a + b*z (m/s).")
    model.add_argument("--a", type=float, default=1800, help="Fallback gradient: v at z=min_z (m/s).")
    model.add_argument("--b", type=float, default=9, help="Fallback gradient: dv/dz (m/s per m).")

    inv = p.add_argument_group("inversion")
    inv.add_argument("--secnodes", type=int, default=2, help="Secondary nodes per edge.")
    inv.add_argument("--lam", type=float, default=1000, help="Regularization parameter.")
    inv.add_argument("--zweight", type=float, default=1, help="Depth weighting factor.")

    plot = p.add_argument_group("output control")
    plot.add_argument("--plot", action="store_true",
                       help="Save a QC plot (off by default -- this script runs many times per launcher pass).")
    plot.add_argument("--vmin", type=float, default=1400)
    plot.add_argument("--vmax", type=float, default=2600)
    plot.add_argument("--dpi", type=int, default=150)
    plot.add_argument("-v", "--verbose", action="store_true")

    return p.parse_args(argv)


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
def build_grid_mesh(nx, ny, dx, dz, min_x, min_z):
    """Structured mesh on the *exact* geom.grid2d pixel grid: nx*dx wide
    starting at min_x, ny*dz deep starting at min_z -- nx*ny cells, matching
    Tomo.cpp's cell_coords() convention (cell i spans [start+i*d, start+(i+1)*d))."""
    import pygimli as pg

    x_nodes = np.linspace(min_x, min_x + nx * dx, nx + 1)
    z_nodes = np.linspace(min_z, min_z + ny * dz, ny + 1)
    mesh = pg.createGrid(x=x_nodes, y=z_nodes, marker=2)
    return mesh


def build_start_model(vel_init_grd, nx, ny, dx, dz, min_x, min_z, a, b):
    """Returns a per-cell velocity model in m/s, raster-ordered (ny, nx) with
    element [iz, ix] -- the same convention run_tomography.py's
    interpolate_velocity_to_grid()/vp_2d.reshape() already assumes for
    pyGIMLi structured-grid cell order."""
    if vel_init_grd is not None:
        gnx, gny, gdx, gdy, gmin_x, gmin_y, gmin_z, gmax_z, data = grd_read(vel_init_grd)
        if (gnx, gny) != (nx, ny):
            raise ValueError(
                f"--vel-init-grd grid ({gnx}x{gny}) does not match --nx/--ny ({nx}x{ny}); "
                "the initial model must be on the same pixel grid."
            )
        vel_kms = data  # shape (nx, ny), [ix, iy]
        vel_ms = vel_kms.T * 1000.0  # -> shape (ny, nx), [iz, ix], m/s
        log.info("Starting model: %s (km/s range %.3f-%.3f)", vel_init_grd,
                  float(vel_kms.min()), float(vel_kms.max()))
        return vel_ms
    else:
        z = min_z + dz * (np.arange(ny) + 0.5)
        vel_col = a + b * z  # m/s, per depth row
        vel_ms = np.tile(vel_col[:, None], (1, nx))
        log.info("Starting model: analytic gradient v(z) = %.1f + %.2f*z (m/s)", a, b)
        return vel_ms


def run_inversion(data, mesh, secnodes, lam, zweight, start_vel_ms, verbose):
    import pygimli.physics.traveltime as tt

    manager = tt.TravelTimeManager(data)
    kwargs = dict(mesh=mesh, secNodes=secnodes, lam=lam, verbose=verbose, zWeight=zweight)
    kwargs["startModel"] = 1.0 / start_vel_ms.flatten(order="C")
    kwargs["useGradient"] = False
    model = manager.invert(**kwargs)
    return manager, model


def save_plot(outfile, azimuth, sou, rec, mesh, start_vel_ms, model, manager, ny, nx, vmin, vmax, dpi):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pygimli as pg

    fig, axs = plt.subplots(1, 3, figsize=(10, 8))
    plt.suptitle(f"2.5Dc curved-ray tomography - azimuth {azimuth}", fontsize=13, fontweight="bold")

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

    data, sou, rec = load_geom_pick_file(Path(args.geom_file))

    mesh = build_grid_mesh(args.nx, args.ny, args.dx, args.dz, args.min_x, args.min_z)
    start_vel_ms = build_start_model(args.vel_init_grd, args.nx, args.ny, args.dx, args.dz,
                                      args.min_x, args.min_z, args.a, args.b)

    log.info("Azimuth %d: running curved-ray inversion (grid %dx%d, lam=%s, secNodes=%s)...",
              args.azimuth, args.nx, args.ny, args.lam, args.secnodes)
    manager, model = run_inversion(data, mesh, args.secnodes, args.lam, args.zweight,
                                    start_vel_ms, args.verbose)

    vel_ny_nx = np.asarray(model, dtype=float).reshape(args.ny, args.nx)  # [iz, ix], m/s
    vel_kms_nx_ny = (vel_ny_nx / 1000.0).T  # -> (nx, ny), [ix, iy], km/s

    grd_write(args.out, args.nx, args.ny, args.dx, args.dz, args.min_x, args.min_z,
              float(vel_kms_nx_ny.min()), float(vel_kms_nx_ny.max()), vel_kms_nx_ny)
    log.info("Wrote: %s (Vp range %.3f-%.3f km/s)", args.out,
              float(vel_kms_nx_ny.min()), float(vel_kms_nx_ny.max()))

    if args.plot:
        save_plot(Path(args.out).with_suffix(".png"), args.azimuth, sou, rec, mesh,
                   start_vel_ms, model, manager, args.ny, args.nx, args.vmin, args.vmax, args.dpi)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
