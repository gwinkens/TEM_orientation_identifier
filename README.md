A small programme to identify the optimal orientation for samples in in-situ TEM mechanical testing.
Based on view direction and deformation plane and direction, the plane with the highest Schmid factor is calclated.

## Usage

```
python3 orientation_identifier.py
```

Requires Python 3 with `numpy`, `h5py` and `tkinter`.

The GUI has three tabs:

- **Optimal orientation**: for a deformation plane family, a Burgers vector family and a view direction, lists the
  tensile directions in the image plane (perpendicular to the view direction) with the highest Schmid factors.
  Options: restrict to planes seen edge-on, and allow/forbid Burgers vectors parallel to the view direction.
- **Schmid factor: families**: Schmid factors of all glide systems of a plane / Burgers vector family for a given load direction.
- **Schmid factor: single system**: Schmid factor of one glide plane and Burgers vector for a given load direction.

After a calculation, **Export to HDF5…** saves inputs and results as a [NeXus](https://www.nexusformat.org) file (`.h5`):
the inputs in `entry/analysis/parameters`, the results in `entry/results` (one row per glide system:
`glide_system`, `plane`, `burgers_vector`, `tensile_direction` for the optimal orientation, `schmid_factor`).
For provenance, the file records the date, the calculation and the program version (`__version__` in
`crystallography.py`, plus the git commit if run from the repository; `-dirty` marks uncommitted changes).
The file can be opened with any HDF5 tool (h5py, HDFView, ...) and is extracted by the PASTA-ELN extractor `extractor_h5.py`.

The calculations live in `crystallography.py` and can also be used without the GUI.
