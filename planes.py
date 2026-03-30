import itertools
import numpy as np
from functools import reduce
from math import gcd
import itertools
import math
import tkinter as tk
from tkinter import ttk

def check_length(a,b):
    if len(a) != len(b):
        raise ValueError("Vectors must be of same length!")

def vec_len(a):
    return np.sqrt(sum(x**2 for x in a))

def scalar_product(a, b):
    check_length(a,b)
    return sum(x * y for x, y in zip(a, b))

def cross_product(a,b):
    if len(a) != 3 or len(b) != 3:
        raise ValueError("Cross product only defined for three-dimensional vectors")
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

def cosalpha(a,b):
    check_length(a,b)
    return (scalar_product(a,b)/(vec_len(a)*vec_len(b)))

def angle_rad(a,b):
    check_length(a,b)
    return np.arccos(cosalpha(a,b))

def schmid_factor(load_dir,glide_plane,glide_dir):
    if not (len(load_dir) == len(glide_plane)== len(glide_dir)):
        raise ValueError("Vectors must be of same length!")
    return cosalpha(load_dir,glide_plane)*cosalpha(load_dir,glide_dir)

def plane_basis(a):
    a = np.array(a, dtype=float)
    a /= vec_len(a)

    #first perpendicular vector
    if np.allclose(a, [0, 0, 1]):
        u = np.array([1, 0, 0])
    else:
        u = cross_product(a, [0, 0, 1])
        u /= vec_len(u)

    # second perpendicular vector
    w = cross_product(a, u)

    return u, w

def find_top_vectors(v0, f, *args, n_steps=1000, top_n=3):
    """
    Find the top N vectors perpendicular to v0 maximizing function f.
    
    Returns:
        list of tuples: [(vector1, value1), (vector2, value2), ...]
    """
    # Build plane basis
    v0 = np.array(v0, dtype=float)
    v0 /= np.linalg.norm(v0)
    
    if np.allclose(v0, [0,0,1]):
        u = np.array([1,0,0])
    else:
        u = np.cross(v0, [0,0,1])
        u /= np.linalg.norm(u)
    w = np.cross(v0, u)

    # Store all evaluated vectors
    all_results = []

    for theta in np.linspace(0, 2*np.pi, n_steps):
        v = np.cos(theta)*u + np.sin(theta)*w
        val = f(v, *args)
        all_results.append((v, val))

    # Sort by value, descending
    all_results.sort(key=lambda x: x[1], reverse=True)

    # Return top N
    return all_results[:top_n]

def vector_to_miller(v, tol=1e-3, max_index=5):
    """
    Convert a 3D vector into a reasonable crystallographic (integer) direction.
    
    Parameters:
        v : array-like
            3D vector (floating point, normalized)
        tol : float
            tolerance for rounding near integers
        max_index : int
            maximum allowed absolute value for any Miller index component
        
    Returns:
        tuple of 3 ints: primitive Miller direction
    """
    v = np.array(v, dtype=float)
    norm = np.linalg.norm(v)
    if norm == 0:
        raise ValueError("Zero vector cannot be converted")
    v /= norm  # normalize

    # Scale vector so the largest component is close to max_index
    scale = max_index / max(abs(v))
    v_scaled = v * scale

    # Step 1: round components that are within tol of an integer
    v_rounded = np.array([int(np.round(x)) if abs(x - round(x)) <= tol else x for x in v_scaled])

    # Step 2: if any component is still non-integer after rounding, scale again to try to make integers
    # (optional, can be iterative if needed)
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

def normalize_miller(hkl):
    """Reduce to smallest integer representation"""
    h, k, l = hkl

    # Handle zero case
    if h == k == l == 0:
        return (0, 0, 0)

    # Reduce by gcd
    g = math.gcd(math.gcd(abs(h), abs(k)), abs(l))
    if g > 0:
        h, k, l = h // g, k // g, l // g

    return (h, k, l)

def generate_distinct_planes(hkl):
    """Generate all distinct crystallographic planes for a given Miller index."""
    h, k, l = hkl

    planes = set()

    # All permutations of indices
    for perm in set(itertools.permutations([h, k, l])):
        # All sign combinations
        for signs in itertools.product([-1, 1], repeat=3):
            signed = tuple(p * s for p, s in zip(perm, signs))
            normed = normalize_miller(signed)
            planes.add(normed)

    return sorted(planes)

def do_the_maths(view_direction,plane,direction,plane_perp,dir_colinear,get_reduction):
    list_planes = generate_distinct_planes(plane)
    list_directions = generate_distinct_planes(direction)

    # build dictionary
    plane_dict = {}

    for plane in list_planes:
        valid_dirs = []

        for d in list_directions:
            if dir_colinear == False and scalar_product(plane,d) == 0 and scalar_product(view_direction,d) != 1:
                valid_dirs.append(d)
            elif dir_colinear == True and scalar_product(plane,d) == 0:
                valid_dirs.append(d)

        plane_dict[plane] = valid_dirs

    possible_planes = []
    for planes in range(len(plane_dict)):
        if plane_perp == True and scalar_product(view_direction,list(plane_dict)[planes]) == 0:
            possible_planes.append(list(plane_dict)[planes])
        elif plane_perp == False:
            possible_planes.append(list(plane_dict)[planes])

    all_outputs = []

    for planes in range(len(possible_planes)):
        plane = possible_planes[planes]
        for possible_directions in range(len(plane_dict[plane])):
            direction = plane_dict[plane][possible_directions]
            output = find_top_vectors(view_direction, schmid_factor, plane, direction)
            all_outputs.extend(output)

    all_outputs.sort(key=lambda x: x[1], reverse=True)

    final_output = all_outputs[:10]

    final_output_vec = []
    for output in range(len(final_output)):
        vec = vector_to_miller(final_output[output][0],max_index=get_reduction)
        final_output_vec.append((vec,final_output[output][1]))

    final_final_output = []

    for plane_recalc in range(len(final_output_vec)):
        for planes in range(len(possible_planes)):
            plane = possible_planes[planes]
            for possible_directions in range(len(plane_dict[plane])):
                direction = plane_dict[plane][possible_directions]
                output = float(np.round(schmid_factor(final_output_vec[plane_recalc][0],plane,direction),4))
                final_final_output.append((final_output_vec[plane_recalc][0], output,plane,direction))

    final_final_output.sort(key=lambda x: x[1], reverse=True)

    unique = []
    seen = set()
    for entry in final_final_output:
        if entry not in seen:
            unique.append(entry)
            seen.add(entry)

    return unique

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

        # --- YOUR LOGIC HERE ---
        # Replace this with your own function
        result = do_the_maths((x,y,z),(h,k,l),(u,v,w), plane_perp, dir_colinear, get_reduction)

        # --- DISPLAY OUTPUT ---
        output.delete("1.0", tk.END)
        #output.insert(tk.END, result)
        output.insert(tk.END, "\n".join(str(item) for item in result))

    except ValueError:
        output.delete("1.0", tk.END)
        output.insert(tk.END, "Please enter valid integers.")


# --- GUI SETUP ---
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