import itertools
import numpy as np
from functools import reduce
from math import gcd
import tkinter as tk
from tkinter import ttk

class PlaneError(Exception):
    pass

def cosalpha(a,b):
    return (np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)))

def schmid_factor(load_dir,glide_plane,glide_dir):
    if not (len(load_dir) == len(glide_plane)== len(glide_dir)):
        raise ValueError("Vectors must be of same length!")
    return cosalpha(load_dir,glide_plane)*cosalpha(load_dir,glide_dir)

def do_the_maths(load_direction,plane,direction):
    schmid = float(np.round(schmid_factor(load_direction,plane,direction),4))
    return schmid

def run_calculation():
    try:
        # --- GET INPUT ---
        h = int(entry_h.get())
        k = int(entry_k.get())
        l = int(entry_l.get())

        u = int(entry_u.get())
        v = int(entry_v.get())
        w = int(entry_w.get())

        x = int(entry_x.get())
        y = int(entry_y.get())
        z = int(entry_z.get())
    except ValueError:
        output.delete("1.0", tk.END)
        output.insert(tk.END, "Numbers must be integers")
        return
    try:
        if not np.dot((h,k,l),(u,v,w)) == 0:
            raise PlaneError("The Burgers vector is not part of the glide plane!")
        
        result = do_the_maths((x,y,z),(h,k,l),(u,v,w))

        output.delete("1.0", tk.END)
        output.insert(tk.END, result)
    except PlaneError as e:
        output.delete("1.0", tk.END)
        output.insert(tk.END, e)

root = tk.Tk()
root.title("Input Tool")

frame = ttk.Frame(root, padding=10)
frame.grid()
button_plane_perp = tk.BooleanVar()
button_dir_colinear = tk.BooleanVar()

# Plane input
ttk.Label(frame, text="Deformation plane").grid(row=0, column=0, columnspan=3)

entry_h = ttk.Entry(frame, width=5)
entry_k = ttk.Entry(frame, width=5)
entry_l = ttk.Entry(frame, width=5)

entry_h.grid(row=1, column=0)
entry_k.grid(row=1, column=1)
entry_l.grid(row=1, column=2)

entry_h.insert(0, "2")
entry_k.insert(0, "1")
entry_l.insert(0, "1")

# Direction input
ttk.Label(frame, text="Burgers vector").grid(row=2, column=0, columnspan=3)

entry_u = ttk.Entry(frame, width=5)
entry_v = ttk.Entry(frame, width=5)
entry_w = ttk.Entry(frame, width=5)

entry_u.grid(row=3, column=0)
entry_v.grid(row=3, column=1)
entry_w.grid(row=3, column=2)

entry_u.insert(0, "1")
entry_v.insert(0, "1")
entry_w.insert(0, "1")

ttk.Label(frame, text="Load direction").grid(row=4, column=0, columnspan=3)

entry_x = ttk.Entry(frame, width=5)
entry_y = ttk.Entry(frame, width=5)
entry_z = ttk.Entry(frame, width=5)

entry_x.grid(row=5, column=0)
entry_y.grid(row=5, column=1)
entry_z.grid(row=5, column=2)

entry_x.insert(0, "1")
entry_y.insert(0, "1")
entry_z.insert(0, "0")

# Button
ttk.Button(frame, text="Run", command=run_calculation)\
    .grid(row=10, column=0, columnspan=3, pady=10)

# Output box
output = tk.Text(frame, width=50, height=10)
output.grid(row=11, column=0, columnspan=3)

root.mainloop()