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

def angle_rad(a,b):
    check_length(a,b)
    return np.arccos(cosalpha(a,b))

def schmid_factor(load_dir,glide_plane,glide_dir):
    if not (len(load_dir) == len(glide_plane)== len(glide_dir)):
        raise ValueError("Vectors must be of same length!")
    return cosalpha(load_dir,glide_plane)*cosalpha(load_dir,glide_dir)

def plane_basis(a):
    a /= np.linalg.norm(a)

    if np.allclose(a, [0, 0, 1]):
        u = np.array([1, 0, 0])
    else:
        u = np.cross(a, [0, 0, 1])
        u /= np.linalg.norm(u)

    w = np.cross(a, u)
    return u, w

def normalize_miller(hkl):
    h, k, l = hkl

    if h == k == l == 0:
        return (0, 0, 0)

    g = gcd(gcd(abs(h), abs(k)), abs(l))
    if g > 0:
        h, k, l = h // g, k // g, l // g

    return (h, k, l)

def find_directions(glide_plane,view_direction,list_directions,dir_colinear):
    output = []
    for d in list_directions:
        if dir_colinear == False and np.dot(glide_plane,d) == 0 and np.dot(view_direction,d) != 1:
            output.append(d)
        elif dir_colinear == True and np.dot(glide_plane,d) == 0:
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

def vector_to_miller(v, max_index, tol):
    v = np.array(v, dtype=float)
    if np.linalg.norm(v) == 0:
        raise ValueError("Zero vector cannot be converted")
    else:
        v /= np.linalg.norm(v)

    scale = max_index / max(abs(v))
    v_scaled = v * scale

    v_rounded = np.array([int(np.round(x)) if abs(x - round(x)) <= tol else x for x in v_scaled])

    if not np.all(np.mod(v_rounded, 1) == 0):
        # fallback: just round everything
        v_rounded = np.round(v_scaled).astype(int)
    else:
        v_rounded = v_rounded.astype(int)

    # Step 3: reduce by gcd
    vec_gcd = reduce(gcd, v_rounded)
    if vec_gcd == 0:
        vec_gcd = 1
    v_primitive = tuple((v_rounded // vec_gcd).tolist())

    return v_primitive

def generate_tensile_directions(v0, max_index, n_steps=1000, tol=1e-3):
    v0 = np.array(v0, dtype=float)
    u, w = plane_basis(v0)

    unique = []
    seen = set()

    for theta in np.linspace(0, 2*np.pi, n_steps):
        v = np.cos(theta)*u + np.sin(theta)*w
        miller = vector_to_miller(v, max_index, tol)
        if miller not in seen:
            unique.append(miller)
            seen.add(miller)

    return unique

def do_the_maths(view_direction,plane,direction,plane_perp,dir_colinear,max_index=5):
    list_planes = generate_distinct_planes(plane)
    list_directions = generate_distinct_planes(direction)
    list_tensile_directions = generate_tensile_directions(view_direction, max_index)

    possible_system = []

    for plane in list_planes:
        if plane_perp == True and np.dot(view_direction,plane) == 0:
            directions = find_directions(plane,view_direction,list_directions,dir_colinear)
            for dir in directions:
                for tensile in list_tensile_directions:
                    schmid = float(np.round(schmid_factor(tensile,plane,direction),4))
                    possible_system.append((plane,dir,tensile,schmid))
        elif plane_perp == False:
            directions = find_directions(plane,view_direction,list_directions,dir_colinear)
            for dir in directions:
                for tensile in list_tensile_directions:
                    schmid = float(np.round(schmid_factor(tensile,plane,direction),4))
                    possible_system.append((plane,dir,tensile,schmid))

    possible_system.sort(key=lambda x: x[3], reverse=True)

    final_output = possible_system[:10]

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

        get_reduction = int(entry_get_reduction.get())

        plane_perp = button_plane_perp.get()
        dir_colinear =  button_dir_colinear.get()

        result = do_the_maths((x,y,z),(h,k,l),(u,v,w), plane_perp, dir_colinear, get_reduction)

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
ttk.Label(frame, text="Twinning plane family").grid(row=0, column=0, columnspan=3)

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
ttk.Label(frame, text="Twinning direction family").grid(row=2, column=0, columnspan=3)

entry_u = ttk.Entry(frame, width=5)
entry_v = ttk.Entry(frame, width=5)
entry_w = ttk.Entry(frame, width=5)

entry_u.grid(row=3, column=0)
entry_v.grid(row=3, column=1)
entry_w.grid(row=3, column=2)

entry_u.insert(0, "1")
entry_v.insert(0, "1")
entry_w.insert(0, "1")

ttk.Label(frame, text="View direction").grid(row=4, column=0, columnspan=3)

entry_x = ttk.Entry(frame, width=5)
entry_y = ttk.Entry(frame, width=5)
entry_z = ttk.Entry(frame, width=5)

entry_x.grid(row=5, column=0)
entry_y.grid(row=5, column=1)
entry_z.grid(row=5, column=2)

entry_x.insert(0, "1")
entry_y.insert(0, "1")
entry_z.insert(0, "0")

ttk.Label(frame, text="Limit for Miller indices").grid(row=6, column=0, columnspan=3)

entry_get_reduction = ttk.Entry(frame, width=5)
entry_get_reduction.grid(row=7, column=1)
entry_get_reduction.insert(0, "5")

checkbox = tk.Checkbutton(frame, text="Plane perpendicular to view direction?", variable=button_plane_perp).grid(row=8, column=1)
checkbox = tk.Checkbutton(frame, text="Twin direction can be colinear to the view direction?", variable=button_dir_colinear).grid(row=9, column=1)

# Button
ttk.Button(frame, text="Run", command=run_calculation)\
    .grid(row=10, column=0, columnspan=3, pady=10)

# Output box
output = tk.Text(frame, width=50, height=10)
output.grid(row=11, column=0, columnspan=3)

root.mainloop()