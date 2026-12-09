# dloc

<img src="dloc/logo.png" alt="dloc logo" width="160">

dloc locates seismic events in distributed acoustic sensing (DAS) recordings. Supply a detection CSV, synchronized SEG-Y recordings from the monitoring wells, receiver geometry and predicted traveltimes. For each detection, the locator aligns the recorded traces for each candidate source and reports the local coordinates of the candidate with the highest joint semblance.

## Run the locator

From the repository root, with a Python 3.10 virtual environment active, install the dependencies and run the locator. Replace `path/to/events.csv` with the path to your detections.

```sh
python -m pip install -r requirements.txt
python locator/locator.py path/to/events.csv
```

The CSV argument selects the detections. The locator reads the survey files from **`data/example/` relative to the current working directory**. To use your own survey, create that layout in a separate run directory and put your event CSV there. With the same Python environment active, change into the run directory and invoke the script by its absolute path, for example `python /path/to/dloc/locator/locator.py events.csv`.

## Survey inputs

| Input | Convention |
| --- | --- |
| Detection CSV | Use the header `file,start,end,max_val` and one row per detection. The locator uses the basename of `file`. Both sample indices are zero-based and inclusive. `max_val` is the numeric detector score. The locator reads a fixed 1,000-sample window beginning at `start`. |
| `data/example/wells_list.txt` | List one well folder name per line. |
| `data/example/<well>/<recording>` | Provide a little-endian SEG-Y file with the same recording basename in every listed well. Recording starts must be synchronized and sample intervals must agree. |
| `data/example/geom/geom_<WELL>.txt` | Use the uppercase well name in the filename. Include a header row and local X, Y and Z in metres in columns 4 through 6. The locator matches scaled SEG-Y receiver depths to geometry depths, then uses receiver XYZ to select the corresponding traveltime columns. |
| `data/example/traveltimes.h5` | Store predicted times in seconds in `traveltimes`, with one row per candidate source and one column per receiver. The locator obtains source and receiver XYZ from ray endpoints in `rays/points`, indexed by `rays/offsets` in source-then-receiver order. |

## Results

The locator prints one row per detection and replaces `located_events.csv` in the working directory on each run.

| Column | Meaning |
| --- | --- |
| File | Recording basename shared by the wells. |
| Time from file start (s) | Start of the detection interval in seconds, calculated as the zero-based start sample multiplied by the SEG-Y sample interval. |
| Location (local XYZ, m) | X, Y and Z of the highest-scoring candidate source, in local metres. |

## Scripts

| Script | Use |
| --- | --- |
| [Locator](dloc/locator/locator.py) | Run directly when the detection CSV and modelled traveltimes are available. |
| [Detector](dloc/detector/detector.py) | Generate a detection CSV from a selected well using STA/LTA. |
| [Raytracer client](dloc/raytracer/rt_client.py) | Submit source, receiver and velocity-model inputs to a running raytracing service and download the HDF5 traveltime table. |

### Locate events from a detector run

From the repository root, run the detector and pass its output filename explicitly to the locator.

```sh
python detector/detector.py
python locator/locator.py detected_events/events_ex.csv
```

The detector appends detections to `detected_events/events_ex.csv`, so running it twice on the same recordings can produce duplicate rows. Running the locator without a CSV argument selects `detected_events/events.csv`.

### Generate traveltimes for your survey

The single event example includes precomputed traveltimes. To generate your own, download the [raytracing service Docker image archive from Google Drive](https://drive.google.com/drive/folders/15LQ8yfuJK9gC5oO0_mE_05QXZ887UK-q?usp=drive_link).

Load the image into Docker, replacing `path/to/image.tar` with the downloaded archive path.

```sh
docker load -i path/to/image.tar
```

The raytracer client connects to a running service at `http://localhost:8000`. It reads three whitespace-delimited files from `geom/` at the repository root.

| File | Contents |
| --- | --- |
| `sous_v3_head5.csv` | Candidate source X, Y and Z in local metres, one row per source, without a header. |
| `recs_CRC47.txt` | Receiver table with column names `well`, `chan`, `recx`, `recy` and `recz`. Use the same local coordinates in metres as the locator geometry. |
| `vels_SP7_lm.txt` | Velocity profile with columns `Depth` in metres and `velVP` in km/s. |

With the project environment active, install the client's additional dependency and submit the job from the repository root.

```sh
python -m pip install requests
python raytracer/rt_client.py
```

The client downloads `traveltimes_<job_id>.h5` to the current working directory. Copy the result for your survey to `data/example/traveltimes.h5` under the directory where you will run the locator.

## Bundled example

Locate one event with the supplied recordings and compare your output with the expected result. [Single event example](dloc/data/example/README.md)
