import segyio
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d
import csv
from pathlib import Path

def load_traveltimes(path, channels):
    """Read PICK1 in milliseconds and return seconds in SEG-Y channel order."""
    picks = np.genfromtxt(path, names=True, ndmin=1)
    picks = np.sort(picks, order="CHAN")
    times = np.interp(channels, picks["CHAN"], picks["PICK1"],
                      left=np.nan, right=np.nan)
    if not np.all(np.isfinite(times)):
        raise ValueError(f"Missing PICK1 coverage for channels in {path}")
    return times / 1000


def fkfilter(traces, dt, dx, vmin, vmax):
    """Pass apparent speeds in [vmin, vmax] on a time-by-channel gather."""
    nt, nx = traces.shape
    frequency = np.abs(np.fft.fftfreq(nt, dt))[:, None]
    wavenumber = np.abs(np.fft.fftfreq(nx, dx))
    mask = frequency >= vmin * wavenumber
    if np.isfinite(vmax):
        mask &= frequency <= vmax * wavenumber
    return np.fft.ifft2(np.fft.fft2(traces) * mask).real


def flatten_filter_restore(traces, traveltimes, dt, dx, vmin, vmax):
    """Align picks to the latest arrival, filter, then restore each time axis."""
    nsamples, nchannels = traces.shape
    shifts = np.rint((traveltimes.max() - traveltimes) / dt).astype(int)
    aligned = np.zeros((nsamples + shifts.max(), nchannels), dtype=traces.dtype)
    for channel, shift in enumerate(shifts):
        aligned[shift:shift + nsamples, channel] = traces[:, channel]

    filtered = fkfilter(aligned, dt, dx, vmin, vmax)
    return np.column_stack([filtered[shift:shift + nsamples, channel]
                            for channel, shift in enumerate(shifts)])


def preproc(traces):
    # DC correction: remove the mean from each trace
    traces = (traces - traces.mean(axis=1, keepdims=True))
    
    return traces

def get_all_segys(data_path):
    root = Path(data_path)
    wells = (root / "wells_list.txt").read_text().splitlines()
    files_by_well = {}
    for well in wells:
        well = well.strip()
        if well:
            files_by_well[well] = {
                path.name: path for path in (root / well).iterdir()
                if path.is_file() and path.suffix.lower() in (".sgy", ".segy")
            }
    if not files_by_well:
        return []
    names = set.intersection(*(set(files) for files in files_by_well.values()))
    return [{well: files[name] for well, files in files_by_well.items()}
            for name in sorted(names)]

def detect_events(traces, detector_args, fname):
    """
    Parameters
    ----------
    trs : ndarray (nsamples, nchannels)
        seismic traces.
    slen : int
        Short window length (samples).
    llen : int
        Long window length (samples).
    threshold : float
        STA/LTA threshold.
    fname : str
        File name.

    Returns
    -------
    results : list
        [fname, i1, i2, maxVal] for each detected event.
    """
    slen = detector_args["short_window"]
    llen = detector_args["long_window"]
    threshold = detector_args["threshold"]

    # abs(traces)
    tra = np.abs(traces)

    # moving averages along time axis
    tras = uniform_filter1d(
        tra,
        size=slen,
        axis=0,
        mode='nearest'
    )

    tral = uniform_filter1d(
        tra,
        size=llen,
        axis=0,
        mode='nearest'
    )

    # STA/LTA ratio
    with np.errstate(divide='ignore', invalid='ignore'):
        slrat = tras / tral

    slrat[np.isnan(slrat)] = 0
    slrat[np.isinf(slrat)] = 0

    # average over channels
    sl1 = np.mean(slrat, axis=1)

    # threshold mask
    mask = sl1 > threshold

    # interval starts/ends
    d = np.diff(np.concatenate(([0], mask.astype(int), [0])))

    interval_starts = np.where(d == 1)[0]
    interval_ends = np.where(d == -1)[0] - 1

    results = []

    for i1, i2 in zip(interval_starts, interval_ends):
        max_val = np.max(sl1[i1:i2+1])

        results.append({
            "file": fname,
            "start": int(i1),
            "end": int(i2),
            "max_val": float(max_val)
        })

    return results

def save_detected_events(detected_events, save_args):
    output_dir = Path(save_args["output_dir"])
    output_dir.mkdir(exist_ok=True)
    output_file = output_dir / save_args["output_file"]


    with open(output_file, "a", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["file", "start", "end", "max_val"]
        )

        if f.tell() == 0:
            writer.writeheader()
        writer.writerows(detected_events)

data_path = "./data/example"
detection_well = "crc7"

pick_file = Path(data_path) / "geom" / f"{detection_well}_ev1_pick.txt"
# Pass near-horizontal arrivals after flattening (apparent speed in m/s).
fk_vmin = 3000.0
fk_vmax = np.inf
channel_pitch = 1.0  # metres per SEG-Y channel number in the example DAS data

detector_args = {
    "threshold": 2.1,
    "short_window": 51,
    "long_window": 1001,
}

save_args = {
    "output_dir": "./detected_events",
    "output_file": "events_ex.csv"
}

def main():
    for recording in get_all_segys(data_path):
        segy_file = str(recording[detection_well])
        with segyio.open(segy_file, "r", ignore_geometry=True, endian="little") as f:
            traces_raw = (f.trace.raw[:]).T
            traces = preproc(f.trace.raw[:]).T
            channels = f.attributes(segyio.TraceField.TraceNumber)[:]
            dt = segyio.tools.dt(f) / 1e6

        steps = np.diff(channels)
        if steps.size == 0 or steps[0] == 0 or np.any(steps != steps[0]):
            raise ValueError("FK filtering requires regularly spaced, ordered channels")
        dx = abs(steps[0]) * channel_pitch
        traveltimes = load_traveltimes(pick_file, channels)
        traces = flatten_filter_restore(traces, traveltimes, dt, dx, fk_vmin, fk_vmax)

        # plt.figure(figsize=(10,6))
        # plt.imshow(
        #     traces,
        #     cmap="gray",
        #     aspect="auto",
        #     interpolation="none"
        # )

        # plt.xlabel("Trace")
        # plt.ylabel("Sample")
        # plt.title("SEG-Y Section")
        # plt.show()
        
        # Process the seismic data (e.g., detect features)
        detected_events = detect_events(traces, detector_args, segy_file)
        
        # Save the detected events
        save_detected_events(detected_events, save_args)


if __name__ == "__main__":
    main()
