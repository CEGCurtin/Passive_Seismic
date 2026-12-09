import numpy as np
import h5py
import requests
import time
from pathlib import Path

raytrace_app_url = "http://localhost:8000"
# Resolve inputs relative to this script, independent of the working directory.

geom_dir = Path(__file__).resolve().parents[1] / "geom"
reference_point = np.array([0.0, 0.0, 0.0])  # Geometry files already contain local metres.
sous = np.loadtxt(geom_dir / "sous_v3_head5.csv", ndmin=2)
receiver_data = np.genfromtxt(geom_dir / "recs_CRC47.txt", names=True)
recs = np.column_stack([receiver_data[name] for name in ("recx", "recy", "recz")])
receiver_wells = receiver_data["well"]
receiver_channels = receiver_data["chan"]
sous = sous - reference_point  # Local coordinates, still in meters.
recs = recs - reference_point

velocity_data = np.genfromtxt(geom_dir / "vels_SP7_lm.txt", names=True)
depths = velocity_data["Depth"]  # Meters; preserve file order.
velocities = velocity_data["velVP"] * 1000.0  # VP only: km/s to m/s.

# Depths in meters and VP in meters per second, submitted to the core.
profile_model = {
    "depths": depths.tolist(),
    "velocities": velocities.tolist(),
}

job = {
	"geom": {
		"recs": recs.tolist(),
		"sous": sous.tolist(),
	},
	"grid": {
		"spacing": [50.0, 50.0, 50.0],
		"origin": "auto",
		"num_points": "auto",
	},
	"model": profile_model,
	"raytracingAlgo": "SPM",
	"numCores": 2,
}

def raytrace_app_submit_job(payload):
	response = requests.post(f"{raytrace_app_url}/jobs", json=payload, timeout=30)
	response.raise_for_status()
	return response.json()


def raytrace_app_get_result(job_meta):
	job_id = job_meta["job_id"]

	while True:
		status_response = requests.get(f"{raytrace_app_url}/jobs/{job_id}", timeout=30)
		status_response.raise_for_status()
		job_status = status_response.json()
		print(f"job {job_id}: {job_status['status']}")

		if job_status["status"] == "completed":
			break
		if job_status["status"] == "failed":
			raise RuntimeError(job_status.get("error", "Ray-tracing job failed"))
		time.sleep(1)

	output_file = f"traveltimes_{job_id}.h5"
	with requests.get(f"{raytrace_app_url}/jobs/{job_id}/data", stream=True, timeout=30) as data_response:
		data_response.raise_for_status()
		with open(output_file, "wb") as file:
			for chunk in data_response.iter_content(chunk_size=1024 * 1024):
				if chunk:
					file.write(chunk)

	print(f"saved {output_file}")
	return read_result(output_file)


def read_result(path: str | Path) -> dict:
    """Read packed, variable-length ray paths in source/receiver file order."""
    with h5py.File(path, "r") as result_file:
        if result_file["rays/points"].attrs["units"] != "m":
            raise ValueError("Expected ray coordinates in meters")
        return {
            "traveltimes": result_file["traveltimes"][:],
            "points": result_file["rays/points"][:],
            "offsets": result_file["rays/offsets"][:],
            "adapter": result_file.attrs["adapter"],
        }


def check_and_plot_results(result: dict, output_prefix: str) -> None:
    """Validate downloaded paths and save a plot_rays-style research figure."""
    import matplotlib.pyplot as plt

    traveltimes = result["traveltimes"]
    points, offsets = result["points"], result["offsets"]
    expected_shape = (len(sous), len(recs))
    if traveltimes.shape != expected_shape or not np.isfinite(traveltimes).all():
        raise ValueError(f"Expected finite travel times with shape {expected_shape}")
    if (points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
            or offsets.shape != (len(sous) * len(recs) + 1,)
            or not np.issubdtype(offsets.dtype, np.integer)
            or offsets[0] != 0 or offsets[-1] != len(points)
            or np.any(np.diff(offsets) < 2)):
        raise ValueError("Invalid packed ray points or offsets")
    for source_index, source in enumerate(sous):
        for receiver_index, receiver in enumerate(recs):
            ray_index = source_index * len(recs) + receiver_index
            ray = points[offsets[ray_index]:offsets[ray_index + 1]]
            np.testing.assert_allclose(ray[[0, -1]], [source, receiver], rtol=0, atol=1e-5)
            if result["adapter"] == "stub":
                np.testing.assert_allclose(ray, np.linspace(source, receiver, 11), atol=1e-8)
    if result["adapter"] == "stub":
        # Stub time uses VP interpolated at source depth, with endpoint clamping.
        source_vp = np.interp(sous[:, 2], depths, velocities)
        expected = np.linalg.norm(sous[:, None, :] - recs[None, :, :], axis=2) / source_vp[:, None]
        np.testing.assert_allclose(traveltimes, expected, rtol=1e-12, atol=1e-12)
    print(f"Validated {len(offsets) - 1} downloaded rays ({result['adapter']}).")

    fig = plt.figure(figsize=(16, 8), layout="constrained")
    layout = fig.add_gridspec(1, 8)
    geometry = fig.add_subplot(layout[0, :6], projection="3d")
    profile = fig.add_subplot(layout[0, 7])

    well_numbers = np.unique(receiver_wells)
    colours = plt.get_cmap("tab10", len(well_numbers))
    for index, well_number in enumerate(well_numbers):
        well_receivers = recs[receiver_wells == well_number]
        geometry.plot(
            well_receivers[:, 0], well_receivers[:, 1], well_receivers[:, 2],
            "^", markersize=3, color=colours(index), label=f"Well {well_number}",
        )

    geometry.plot(
        sous[:, 0], sous[:, 1], sous[:, 2], "*", color="red", markersize=9,
        label="Source grid",
    )
    representative_receivers = np.unique(
        np.linspace(0, len(recs) - 1, num=min(16, len(recs)), dtype=int)
    )
    for receiver_index in representative_receivers:
        # First source, representative receivers; all rays remain in the HDF5.
        ray = points[offsets[receiver_index]:offsets[receiver_index + 1]]
        geometry.plot(
            ray[:, 0], ray[:, 1], ray[:, 2],
            color="blue", linewidth=0.8,
        )

    all_points = np.vstack([sous, recs])
    geometry.set_box_aspect(np.maximum(np.ptp(all_points, axis=0), 1.0))
    geometry.invert_zaxis()
    geometry.view_init(elev=20, azim=-35)
    geometry.set(
        xlabel="X (m)", ylabel="Y (m)", zlabel="Z (m)",
        title=f"{result['adapter']}: downloaded ray paths (1-D VP model)",
    )
    geometry.grid(True)
    geometry.legend(loc="upper left")

    profile.plot(velocities / 1000.0, depths, linewidth=3, label="File VP")
    profile.invert_yaxis()
    profile.set_xlim(1.0, 4.0)
    profile.set_ylim(3000.0, 0.0)
    profile.set(xlabel="VP (km/s)", ylabel="Depth (m)", title="VP model")
    profile.grid(True, which="both")
    profile.legend(fontsize="small")
    fig.savefig(f"{output_prefix}.png", dpi=150)
    plt.close(fig)
    print(f"Saved {output_prefix}.png")


if __name__ == "__main__":
    print("Submitting the measured 1-D VP profile; plotting downloaded ray paths.")
    try:
        job_meta = raytrace_app_submit_job(job)
        print(job_meta)
        traveltimes = raytrace_app_get_result(job_meta)
        
        #check_and_plot_results(traveltimes, f"traveltimes_{job_meta['job_id']}")

    except (requests.RequestException, RuntimeError) as error:
        print(f"raytrace_app_submit_job: failed: {error}")
