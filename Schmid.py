import itertools
import numpy as np
from functools import reduce
from math import gcd
import tkinter as tk
from tkinter import ttk

def check_length(a,b):
    if len(a) != len(b):
        raise ValueError("Vectors must be of same length!")

def cosalpha(a,b):
    check_length(a,b)
    return (np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)))

def schmid_factor(load_dir,glide_plane,glide_dir):
    if not (len(load_dir) == len(glide_plane)== len(glide_dir)):
        raise ValueError("Vectors must be of same length!")
    return cosalpha(load_dir,glide_plane)*cosalpha(load_dir,glide_dir)

def normalize_miller(hkl):
    h, k, l = hkl
    if h == k == l == 0:
        return (0, 0, 0)
    g = gcd(gcd(abs(h), abs(k)), abs(l))
    if g > 0:
        h, k, l = h // g, k // g, l // g
    return (h, k, l)

def find_directions(glide_plane,list_directions):
    output = []
    for d in list_directions:
        if np.dot(glide_plane,d) == 0:
            output.append(d)
    return output

def generate_distinct_planes(hkl):
    h, k, l = hkl

    planes = set()
    for perm in set(itertools.permutations([h, k, l])):
        # All sign combinations
        for signs in itertools.product([-1, 1], repeat=3):
            signed = tuple(p * s for p, s in zip(perm, signs))
            normed = normalize_miller(signed)
            planes.add(normed)
    return sorted(planes)

def do_the_maths(load_direction,plane,direction):
    list_planes = generate_distinct_planes(plane)
    list_directions = generate_distinct_planes(direction)

    schmid_factor_list = []

    for plane in list_planes:
        directions = find_directions(plane,list_directions)
        for dir in directions:
            schmid = float(np.round(schmid_factor(load_direction,plane,dir),4))
            schmid_factor_list.append((plane,dir,schmid))

    schmid_factor_list.sort(key=lambda x: x[2], reverse=True)

    final_output = schmid_factor_list[:50]

    return final_output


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

        result = do_the_maths((x,y,z),(h,k,l),(u,v,w))

        # --- DISPLAY OUTPUT ---
        output.delete("1.0", tk.END)
        #output.insert(tk.END, result)
        output.insert(tk.END, "\n".join(str(item) for item in result))

    except ValueError:
        output.delete("1.0", tk.END)
        output.insert(tk.END, "Please enter valid integers.")

root = tk.Tk()
root.title("Input Tool")

frame = ttk.Frame(root, padding=10)
frame.grid()
button_plane_perp = tk.BooleanVar()
button_dir_colinear = tk.BooleanVar()

# Plane input
ttk.Label(frame, text="Deformation plane family").grid(row=0, column=0, columnspan=3)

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
ttk.Label(frame, text="Burgers vector family").grid(row=2, column=0, columnspan=3)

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