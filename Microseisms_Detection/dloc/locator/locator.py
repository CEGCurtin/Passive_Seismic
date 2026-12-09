import segyio
import numpy as np
import h5py
from pathlib import Path, PureWindowsPath
import argparse
import csv

def load_events(events_load_args):
    events = []
    with open(events_load_args["dir"] + "/" + events_load_args["detected_list_file"]) as f:
      reader = csv.DictReader(f)

      for row in reader:
          row["start"] = int(row["start"])
          row["end"] = int(row["end"])
          row["max_val"] = float(row["max_val"])

          events.append(row)
    return events

def get_data_frame(fname, start, end, frame_length):
    """Read a fixed-length frame from start, padding past the file with zeros."""
    with segyio.open(fname, "r", ignore_geometry=True, endian = 'little') as f:
        data = f.trace.raw[:][:, start:start + frame_length].T

    padding = frame_length - data.shape[0]
    if padding > 0:
        data = np.pad(data, ((0, padding), (0, 0)))
    return data

events_load_args = {
    "dir": "./detected_events",
    "detected_list_file": "events.csv"
}

from scipy.signal import convolve


def apply_statics(trs, shifts):
    nsmp, ntrc = trs.shape
    shifts = np.asarray(shifts, dtype=int)
    offsets = shifts - shifts.min()
    trss = np.zeros((nsmp + offsets.max(), ntrc), dtype=trs.dtype)

    for itr in range(ntrc):
        s = offsets[itr]
        trss[s:s + nsmp, itr] = trs[:, itr]

    return trss


def comp_semblance(trs, sous, trtimes, dt):
    """
    Python version of MATLAB compSembl2.

    Parameters
    ----------
    trs : ndarray (nsmp, ntrc)
        Seismic gather.
    sous : ndarray (nsous, 3)
        Candidate source coordinates.
    trtimes : ndarray (nsous*ntrc,)
        Traveltimes packed source-by-source.
    dt : float
        Sample interval.
    
    Returns
    -------
    smbl : ndarray (nsous,)
    sxyz : ndarray (3,)
        Best source coordinates.
    ssid_best : int
        Best source index (0-based).
    """

    nsmp, ntrc = trs.shape
    nsous = sous.shape[0]

    if nsmp == 0 or ntrc == 0 or nsous == 0:
        raise ValueError(
            "The gather and source list must be nonempty."
        )

    if sous.shape[1] != 3:
        raise ValueError(
            "Use three coordinates per source."
        )

    if np.size(trtimes) != nsous * ntrc:
        raise ValueError(
            "Incorrect number of traveltimes."
        )

    if not np.isfinite(dt) or dt <= 0:
        raise ValueError(
            "dt must be positive."
        )

    trtimes = np.asarray(trtimes).reshape(nsous, ntrc)

    if not np.all(np.isfinite(trtimes)):
        raise ValueError(
            "Traveltimes must be finite."
        )

    smbl = np.zeros(nsous)
    window = np.ones(3)

    for ssid in range(nsous):

        tt = trtimes[ssid]
        shift_samples = np.round((np.max(tt) - tt) / dt)

        trss = apply_statics(trs, shift_samples)

        numerator = convolve(
            np.sum(trss, axis=1)**2,
            window,
            mode="full"
        )

        denominator = (
            ntrc *
            convolve(
                np.sum(trss**2, axis=1),
                window,
                mode="full"
            )
        )

        coherence = np.zeros_like(numerator)

        live = denominator > 0

        coherence[live] = (
            numerator[live] /
            denominator[live]
        )

        smbl[ssid] = np.clip(
            np.max(coherence),
            0.0,
            1.0
        )

    ssid_best = np.argmax(smbl)
    sxyz = sous[ssid_best, :]

    return smbl, sxyz, ssid_best

def load_traveltimes(path):
    with h5py.File(path) as f:
        times = f["traveltimes"][:]
        offsets = f["rays/offsets"][:]
        points = f["rays/points"]
        nrec = times.shape[1]
        # Rays are packed source first, then receiver. Their endpoints are XYZ.
        sources = points[offsets[:-1:nrec]]
        receivers = points[offsets[1:nrec + 1] - 1]
    return sources, receivers, times


def joint_frame(root, wells, receiver_columns, event, frame_length):
    frames = []
    columns = []
    intervals = []
    for well in wells:
        path = root / well / PureWindowsPath(event["file"]).name
        geometry = np.loadtxt(root / "geom" / f"geom_{well.upper()}.txt",
                              skiprows=1, usecols=(3, 4, 5))
        with segyio.open(str(path), ignore_geometry=True, endian="little") as f:
            intervals.append(segyio.tools.dt(f) / 1e6)
            depth = f.attributes(segyio.TraceField.ReceiverGroupElevation)[:]
            scalar = f.attributes(segyio.TraceField.ElevationScalar)[:].astype(float)
            scale = np.where(scalar < 0, 1 / np.maximum(-scalar, 1), np.maximum(scalar, 1))
            depth = depth * scale

        model_depth = geometry[:, 2]
        nearest = np.abs(depth[:, None] - model_depth).argmin(axis=1)
        keep = ((depth >= model_depth.min()) & (depth <= model_depth.max())
                & (np.abs(depth - model_depth[nearest]) <= 1.0))
        if not keep.any():
            raise ValueError(f"No modeled receivers match {path}")
        frame = get_data_frame(str(path), event["start"], event["end"], frame_length)
        frames.append(frame[:, keep])
        for xyz in geometry[nearest[keep]]:
            columns.append(receiver_columns[tuple(xyz.round(5))])

    if len(set(intervals)) != 1:
        raise ValueError("Joint gathers require a common sample interval")
    return np.concatenate(frames, axis=1), columns, intervals[0]


def main():
    parser = argparse.ArgumentParser(description="Locate events using the two example wells.")
    parser.add_argument("events", nargs="?", type=Path,
                        default=Path(events_load_args["dir"]) / events_load_args["detected_list_file"],
                        help="Input detection CSV (default: detected_events/events.csv)")
    events_path = parser.parse_args().events
    root = Path("data/example")
    wells = (root / "wells_list.txt").read_text().split()
    sources, receivers, times = load_traveltimes(root / "traveltimes.h5")
    # Match local metre coordinates at the precision of the geometry files.
    receiver_columns = {tuple(xyz): i for i, xyz in enumerate(receivers.round(5))}
    rows = []
    for event in load_events({"dir": str(events_path.parent), "detected_list_file": events_path.name}):
        frame, columns, dt = joint_frame(root, wells, receiver_columns, event, 1000)
        _, xyz, _ = comp_semblance(frame, sources, times[:, columns], dt)
        filename = PureWindowsPath(event["file"]).name
        seconds = event["start"] * dt
        location = "(" + ", ".join(f"{coord:.2f}" for coord in xyz) + ")"
        rows.append((filename, f"{seconds:.6f}", location))

    header = ("File", "Time from file start (s)", "Location (local XYZ, m)")
    with open("located_events.csv", "w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(header)
        writer.writerows(rows)

    print(" | ".join(header))
    for row in rows:
        print(" | ".join(row))


if __name__ == "__main__":
    main()
