"""Export results as NeXus file (hdf5, https://www.nexusformat.org)

Layout:
  /entry (NXentry)              title, program_name
    /analysis (NXprocess)       program, date
      /parameters (NXparameters) inputs of the calculation
    /results (NXdata)           one row per glide system, signal: schmid_factor
"""
import subprocess
from datetime import datetime
from pathlib import Path

import h5py
import numpy as np

from crystallography import __version__

CREATOR = "TEM orientation identifier"


def program_version():
    """
    Returns:
        str: version, plus the git commit if run from a git repository; '-dirty' marks uncommitted changes
    """
    try:
        commit = subprocess.run(["git", "-C", str(Path(__file__).parent), "describe", "--always", "--dirty"],
                                capture_output=True, text=True, timeout=5, check=True).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return __version__
    return f"{__version__} (git {commit})" if commit else __version__


def _field(group, name, value, long_name=None):
    if isinstance(value, str):
        dataset = group.create_dataset(name, data=value, dtype=h5py.string_dtype())
    elif isinstance(value, (list, tuple, np.ndarray)) and len(value) and isinstance(value[0], str):
        dataset = group.create_dataset(name, data=np.array(value, dtype=object), dtype=h5py.string_dtype())
    else:
        dataset = group.create_dataset(name, data=np.asarray(value))
    if long_name is not None:
        dataset.attrs["long_name"] = long_name
    return dataset


def _group(parent, name, nx_class, **attrs):
    group = parent.create_group(name, track_order=True)
    group.attrs["NX_class"] = nx_class
    group.attrs.update(attrs)
    return group


def export_hdf5(file_name, title, program, parameters, columns, signal="schmid_factor"):
    """
    Args:
        file_name (str): path of the .h5 file
        title (str): title of the entry
        program (str): name of the calculation, e.g. crystallography.optimal_orientation
        parameters (list): (name, value, long_name) of the inputs
        columns (list): (name, values, long_name) of the results; values of the same length
        signal (str): name of the column to plot
    """
    file_time = datetime.now().astimezone().isoformat(timespec="seconds")
    version = program_version()
    with h5py.File(file_name, "w", track_order=True) as hdf:
        hdf.attrs.update(NX_class="NXroot", default="entry", file_name=Path(file_name).name,
                         file_time=file_time, creator=CREATOR, creator_version=version,
                         HDF5_Version=h5py.version.hdf5_version, h5py_version=h5py.version.version)
        entry = _group(hdf, "entry", "NXentry", default="results")
        _field(entry, "title", title)
        _field(entry, "program_name", CREATOR).attrs["version"] = version

        analysis = _group(entry, "analysis", "NXprocess")
        _field(analysis, "program", program)
        _field(analysis, "version", version)
        _field(analysis, "date", file_time)
        group_parameters = _group(analysis, "parameters", "NXparameters")
        for name, value, long_name in parameters:
            _field(group_parameters, name, value, long_name)

        results = _group(entry, "results", "NXdata", signal=signal)
        _field(results, "title", title)
        for name, values, long_name in columns:
            _field(results, name, values, long_name)
