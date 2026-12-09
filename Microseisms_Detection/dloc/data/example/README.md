# Single event example

From the repository root, with the project dependencies installed, run

```sh
python locator/locator.py data/example/events.csv
```

This example uses synchronized DAS recordings from two wells, CRC4 and CRC7. The detection and predicted traveltimes are supplied. The locator combines 534 matched traces from the two wells and selects the highest-scoring of five candidate source locations.

## Expected result

The locator prints this row and writes it to `located_events.csv` in the repository root. The time is the start of the CRC7 detection, at sample 1020 with a 0.002-second sample interval.

| File | Time from file start (s) | Location (local XYZ, m) |
| --- | ---: | --- |
| ev251015.sgy | 2.040000 | (-5760.01, 220.42, 0.00) |

## Inputs used in this run

| Files | Contents |
| --- | --- |
| [events.csv](events.csv) | One CRC7 detection spanning samples 1020 through 1133, inclusive. |
| [wells_list.txt](wells_list.txt) | The two well folder names. |
| [crc4/ev251015.sgy](crc4/ev251015.sgy), [crc7/ev251015.sgy](crc7/ev251015.sgy) | The same recording interval in each well. |
| [geom_CRC4.txt](geom/geom_CRC4.txt), [geom_CRC7.txt](geom/geom_CRC7.txt) | Receiver geometry in local metres. |
| [traveltimes.h5](traveltimes.h5) | Precomputed source-to-receiver traveltimes and ray endpoints. |

For background on the broader DAS workflow, including the MATLAB scripts, see the [project workflow notes](../../example_README.txt).
