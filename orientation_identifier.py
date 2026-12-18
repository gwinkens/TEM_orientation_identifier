import tkinter as tk
from tkinter import filedialog, simpledialog, ttk

import crystallography as cr
from nexus_export import export_hdf5


def fmt(v):
    """Format Miller indices, e.g. (1, -1, 0) -> '1 -1 0'."""
    return " ".join(str(i) for i in v)


class VectorEntry(ttk.Frame):
    """Three entry fields for a Miller index triplet."""

    def __init__(self, parent, default):
        super().__init__(parent)
        self.entries = []
        for i, value in enumerate(default):
            e = ttk.Entry(self, width=5, justify="center")
            e.insert(0, str(value))
            e.grid(row=0, column=i, padx=2)
            self.entries.append(e)

    def get(self, name):
        try:
            return tuple(int(e.get()) for e in self.entries)
        except ValueError:
            raise ValueError(f"{name}: please enter valid integers.") from None


class ModeTab(ttk.Frame):
    """Base class for one calculation mode: an input form, a Run button and a status line."""

    description = ""

    def __init__(self, parent):
        super().__init__(parent, padding=10)
        self.columnconfigure(0, weight=1)

        ttk.Label(self, text=self.description, wraplength=600, justify="left")\
            .grid(row=0, column=0, sticky="w", pady=(0, 10))

        self.form = ttk.Frame(self)
        self.form.grid(row=1, column=0, sticky="w")
        self._form_row = 0

        buttons = ttk.Frame(self)
        buttons.grid(row=2, column=0, sticky="w", pady=10)
        ttk.Button(buttons, text="Run", command=self.run).grid(row=0, column=0)
        self.export_button = ttk.Button(buttons, text="Export to HDF5…", command=self.export, state="disabled")
        self.export_button.grid(row=0, column=1, padx=(10, 0))
        self.status = ttk.Label(self)
        self.status.grid(row=3, column=0, sticky="w")
        # set by calculate(): keyword arguments of export_hdf5 for the last successful run
        self.export_data = None

    def add_row(self, label, widget):
        ttk.Label(self.form, text=label).grid(row=self._form_row, column=0, sticky="w", padx=(0, 10), pady=2)
        widget.grid(row=self._form_row, column=1, sticky="w", pady=2)
        self._form_row += 1
        return widget

    def add_vector(self, label, default):
        return self.add_row(label, VectorEntry(self.form, default))

    def add_int(self, label, default, from_, to):
        var = tk.IntVar(value=default)
        self.add_row(label, ttk.Spinbox(self.form, from_=from_, to=to, width=5, textvariable=var))
        return var

    def add_check(self, label):
        var = tk.BooleanVar()
        self.add_row("", ttk.Checkbutton(self.form, text=label, variable=var))
        return var

    def set_status(self, text, error=True):
        self.status.config(text=text, foreground="red" if error else "")

    def run(self):
        self.set_status("")
        self.export_data = None
        self.export_button.state(["disabled"])
        try:
            self.calculate()
        except (ValueError, tk.TclError) as e:
            self.set_status(str(e))
        if self.export_data is not None:
            self.export_button.state(["!disabled"])

    def calculate(self):
        raise NotImplementedError

    def export(self):
        file_name = filedialog.asksaveasfilename(parent=self, defaultextension=".h5",
                                                 filetypes=[("HDF5 (NeXus)", "*.h5"), ("All files", "*")])
        if not file_name:
            return
        sample = simpledialog.askstring("Sample", "Name of the sample (optional, e.g. as in PASTA-ELN):",
                                        parent=self)
        try:
            export_hdf5(file_name, **self.export_data, sample=sample)
        except OSError as e:
            self.set_status(f"Export failed: {e}")
        else:
            self.set_status(f"Exported to {file_name}", error=False)


class ResultTableTab(ModeTab):
    """Mode whose result is a list of glide systems, shown in a sortable table."""

    columns = ()

    def __init__(self, parent):
        super().__init__(parent)
        self.rowconfigure(4, weight=1)

        table_frame = ttk.Frame(self)
        table_frame.grid(row=4, column=0, sticky="nsew")
        table_frame.columnconfigure(0, weight=1)
        table_frame.rowconfigure(0, weight=1)

        self.table = ttk.Treeview(table_frame, columns=[c for c, _ in self.columns], show="headings", height=15)
        for col, title in self.columns:
            self.table.heading(col, text=title)
            self.table.column(col, anchor="center", width=140)
        scroll = ttk.Scrollbar(table_frame, orient="vertical", command=self.table.yview)
        self.table.configure(yscrollcommand=scroll.set)
        self.table.grid(row=0, column=0, sticky="nsew")
        scroll.grid(row=0, column=1, sticky="ns")

    def show(self, rows):
        self.table.delete(*self.table.get_children())
        for row in rows:
            self.table.insert("", tk.END, values=[fmt(v) if isinstance(v, tuple) else v for v in row])
        if not rows:
            self.set_status("No glide systems found for these settings.")


class OptimalOrientationTab(ResultTableTab):
    description = ("Find tensile directions perpendicular to the view direction (i.e. in the image plane) "
                   "that give the highest Schmid factor for the given plane and Burgers vector families.")
    columns = (("plane", "Plane (hkl)"), ("direction", "Burgers vector [uvw]"),
               ("tensile", "Tensile direction"), ("schmid", "Schmid factor"))

    def __init__(self, parent):
        super().__init__(parent)
        self.plane = self.add_vector("Deformation plane family", (2, 1, 1))
        self.direction = self.add_vector("Burgers vector family", (1, 1, 1))
        self.view = self.add_vector("View direction", (1, 1, 0))
        self.max_index = self.add_int("Limit for Miller indices", 5, 1, 20)
        self.n_results = self.add_int("Number of results", 50, 1, 10000)
        self.plane_perp = self.add_check("Plane perpendicular to view direction (seen edge-on)")
        self.dir_colinear = self.add_check("Burgers vector can be colinear to the view direction")

    def calculate(self):
        view = self.view.get("View direction")
        plane = self.plane.get("Deformation plane family")
        direction = self.direction.get("Burgers vector family")
        plane_perp, dir_colinear = self.plane_perp.get(), self.dir_colinear.get()
        max_index, n_results = self.max_index.get(), self.n_results.get()
        rows = cr.optimal_orientation(view, plane, direction, plane_perp=plane_perp, dir_colinear=dir_colinear,
                                      max_index=max_index, n_results=n_results)
        self.show(rows)
        self.export_data = dict(
            title=f"Optimal orientation {{{fmt(plane)}}}<{fmt(direction)}>, view [{fmt(view)}]",
            program="crystallography.optimal_orientation",
            parameters=[
                ("plane_family", plane, "Deformation plane family"),
                ("burgers_vector_family", direction, "Burgers vector family"),
                ("view_direction", view, "View direction"),
                ("max_index", max_index, "Limit for Miller indices"),
                ("number_of_results", n_results, "Number of results"),
                ("plane_perpendicular_to_view", plane_perp, "Plane perpendicular to view direction (seen edge-on)"),
                ("burgers_vector_colinear_to_view", dir_colinear, "Burgers vector can be colinear to the view direction"),
            ],
            columns=[
                ("glide_system", [f"({fmt(p)})[{fmt(d)}] T[{fmt(t)}]" for p, d, t, _ in rows],
                 "Glide system and tensile direction"),
                ("plane", [r[0] for r in rows], "Plane (hkl)"),
                ("burgers_vector", [r[1] for r in rows], "Burgers vector [uvw]"),
                ("tensile_direction", [r[2] for r in rows], "Tensile direction"),
                ("schmid_factor", [r[3] for r in rows], "Schmid factor"),
            ],
        )


class SchmidFamiliesTab(ResultTableTab):
    description = "Schmid factors of all glide systems of a plane / Burgers vector family for a given load direction."
    columns = (("plane", "Plane (hkl)"), ("direction", "Burgers vector [uvw]"), ("schmid", "Schmid factor"))

    def __init__(self, parent):
        super().__init__(parent)
        self.plane = self.add_vector("Deformation plane family", (2, 1, 1))
        self.direction = self.add_vector("Burgers vector family", (1, 1, 1))
        self.load = self.add_vector("Load direction", (1, 1, 0))
        self.n_results = self.add_int("Number of results", 50, 1, 10000)

    def calculate(self):
        load = self.load.get("Load direction")
        plane = self.plane.get("Deformation plane family")
        direction = self.direction.get("Burgers vector family")
        n_results = self.n_results.get()
        rows = cr.schmid_families(load, plane, direction, n_results=n_results)
        self.show(rows)
        self.export_data = dict(
            title=f"Schmid factors {{{fmt(plane)}}}<{fmt(direction)}>, load [{fmt(load)}]",
            program="crystallography.schmid_families",
            parameters=[
                ("plane_family", plane, "Deformation plane family"),
                ("burgers_vector_family", direction, "Burgers vector family"),
                ("load_direction", load, "Load direction"),
                ("number_of_results", n_results, "Number of results"),
            ],
            columns=[
                ("glide_system", [f"({fmt(p)})[{fmt(d)}]" for p, d, _ in rows], "Glide system"),
                ("plane", [r[0] for r in rows], "Plane (hkl)"),
                ("burgers_vector", [r[1] for r in rows], "Burgers vector [uvw]"),
                ("schmid_factor", [r[2] for r in rows], "Schmid factor"),
            ],
        )


class SchmidSingleTab(ModeTab):
    description = "Schmid factor of a single glide system for a given load direction."

    def __init__(self, parent):
        super().__init__(parent)
        self.plane = self.add_vector("Deformation plane", (2, 1, 1))
        self.direction = self.add_vector("Burgers vector", (1, -1, -1))
        self.load = self.add_vector("Load direction", (1, 0, 0))
        self.result = ttk.Label(self, font=("TkDefaultFont", 14, "bold"))
        self.result.grid(row=4, column=0, sticky="w")

    def calculate(self):
        self.result.config(text="")
        load = self.load.get("Load direction")
        plane = self.plane.get("Deformation plane")
        direction = self.direction.get("Burgers vector")
        schmid = cr.schmid_single_system(load, plane, direction)
        self.result.config(text=f"Schmid factor: {schmid}")
        self.export_data = dict(
            title=f"Schmid factor ({fmt(plane)})[{fmt(direction)}], load [{fmt(load)}]",
            program="crystallography.schmid_single_system",
            parameters=[
                ("plane", plane, "Deformation plane"),
                ("burgers_vector", direction, "Burgers vector"),
                ("load_direction", load, "Load direction"),
            ],
            columns=[
                ("glide_system", [f"({fmt(plane)})[{fmt(direction)}]"], "Glide system"),
                ("plane", [plane], "Plane (hkl)"),
                ("burgers_vector", [direction], "Burgers vector [uvw]"),
                ("schmid_factor", [schmid], "Schmid factor"),
            ],
        )


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Schmid Factor calculations")
        self.geometry("720x680")

        notebook = ttk.Notebook(self)
        notebook.pack(fill="both", expand=True, padx=5, pady=5)
        notebook.add(OptimalOrientationTab(notebook), text="Optimal orientation")
        notebook.add(SchmidFamiliesTab(notebook), text="Schmid factor: families")
        notebook.add(SchmidSingleTab(notebook), text="Schmid factor: single system")


if __name__ == "__main__":
    App().mainloop()
