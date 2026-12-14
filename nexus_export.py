"""Export results as NeXus file (hdf5, https://www.nexusformat.org)

Layout (skeleton from nexus_common):
  /entry (NXentry)              title, start_time, program_name
    /user (NXuser)              name, affiliation, ORCID, email
    /sample (NXsample)          name, if given
    /analysis (NXprocess)       program, version, date
      /parameters (NXparameters) inputs of the calculation
    /results (NXdata)           one row per glide system, signal: schmid_factor
"""
from crystallography import __version__
from nexus_common import nexus_entry, nexus_field, nexus_file, nexus_group, nexus_process, program_version

CREATOR = "TEM orientation identifier"


def export_hdf5(file_name, title, program, parameters, columns, signal="schmid_factor", sample=None):
    """
    Args:
        file_name (str): path of the .h5 file
        title (str): title of the entry
        program (str): name of the calculation, e.g. crystallography.optimal_orientation
        parameters (list): (name, value, long_name) of the inputs
        columns (list): (name, values, long_name) of the results; values of the same length
        signal (str): name of the column to plot
        sample (str): name of the sample, e.g. as in PASTA-ELN; optional
    """
    with nexus_file(file_name, CREATOR, program_version(__file__, __version__)) as hdf:
        entry = nexus_entry(hdf, title, sample=sample, default="results")
        analysis = nexus_process(entry, "analysis", program)
        group_parameters = nexus_group(analysis, "parameters", "NXparameters")
        for name, value, long_name in parameters:
            nexus_field(group_parameters, name, value, long_name=long_name)

        results = nexus_group(entry, "results", "NXdata", signal=signal)
        nexus_field(results, "title", title)
        for name, values, long_name in columns:
            nexus_field(results, name, values, long_name=long_name)
