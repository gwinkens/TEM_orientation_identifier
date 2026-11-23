import itertools
import numpy as np
from functools import reduce
from math import gcd

__version__ = "1.0.0"


def cosalpha(a, b):
    return np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))


def schmid_factor(load_dir, glide_plane, glide_dir):
    if not (len(load_dir) == len(glide_plane) == len(glide_dir)):
        raise ValueError("Vectors must be of same length!")
    return cosalpha(load_dir, glide_plane) * cosalpha(load_dir, glide_dir)


def check_vectors(**vectors):
    for name, v in vectors.items():
        if not np.any(v):
            raise ValueError(f"{name} must not be the zero vector.")


def is_colinear(a, b):
    return not np.any(np.cross(a, b))


def plane_basis(a):
    a = np.array(a, dtype=float)
    a /= np.linalg.norm(a)

    u = np.cross(a, [0, 0, 1])
    if np.allclose(u, 0):
        # a is parallel to [001]
        u = np.array([1.0, 0.0, 0.0])
    else:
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


def generate_family(hkl):
    """All symmetry equivalent (cubic) members of a plane / direction family."""
    h, k, l = hkl

    members = set()
    for perm in set(itertools.permutations([h, k, l])):
        # All sign combinations
        for signs in itertools.product([-1, 1], repeat=3):
            signed = tuple(p * s for p, s in zip(perm, signs))
            members.add(normalize_miller(signed))

    return sorted(members)


def find_directions(glide_plane, list_directions, view_direction=None, allow_colinear=True):
    """Directions lying in the glide plane, optionally excluding those parallel to the view direction."""
    output = []
    for d in list_directions:
        if np.dot(glide_plane, d) != 0:
            continue
        if not allow_colinear and is_colinear(view_direction, d):
            continue
        output.append(d)
    return output


def vector_to_miller(v, max_index, tol):
    v = np.array(v, dtype=float)
    if np.linalg.norm(v) == 0:
        raise ValueError("Zero vector cannot be converted")
    v /= np.linalg.norm(v)

    scale = max_index / max(abs(v))
    v_scaled = v * scale

    v_rounded = np.array([int(np.round(x)) if abs(x - round(x)) <= tol else x for x in v_scaled])

    if not np.all(np.mod(v_rounded, 1) == 0):
        # fallback: just round everything
        v_rounded = np.round(v_scaled).astype(int)
    else:
        v_rounded = v_rounded.astype(int)

    vec_gcd = reduce(gcd, v_rounded)
    if vec_gcd == 0:
        vec_gcd = 1
    return tuple((v_rounded // vec_gcd).tolist())


def generate_tensile_directions(view_direction, max_index, n_steps=1000, tol=1e-3):
    """Low-index directions perpendicular to the view direction (i.e. lying in the image plane)."""
    u, w = plane_basis(view_direction)

    unique = []
    seen = set()

    for theta in np.linspace(0, 2 * np.pi, n_steps):
        v = np.cos(theta) * u + np.sin(theta) * w
        miller = vector_to_miller(v, max_index, tol)
        if miller not in seen:
            unique.append(miller)
            seen.add(miller)

    return unique


# --- Calculation modes ---

def schmid_single_system(load_direction, plane, direction):
    """Schmid factor of one glide system for a given load direction."""
    check_vectors(**{"Load direction": load_direction, "Plane": plane, "Burgers vector": direction})
    if np.dot(plane, direction) != 0:
        raise ValueError("The Burgers vector is not part of the glide plane!")
    return float(np.round(schmid_factor(load_direction, plane, direction), 4))


def schmid_families(load_direction, plane_family, direction_family, n_results=50):
    """Schmid factors of all glide systems of a family for a given load direction.

    Returns a list of (plane, direction, schmid) sorted by Schmid factor.
    """
    check_vectors(**{"Load direction": load_direction, "Plane family": plane_family,
                     "Burgers vector family": direction_family})
    list_directions = generate_family(direction_family)

    systems = []
    for plane in generate_family(plane_family):
        for d in find_directions(plane, list_directions):
            schmid = float(np.round(schmid_factor(load_direction, plane, d), 4))
            systems.append((plane, d, schmid))

    systems.sort(key=lambda x: x[2], reverse=True)
    return systems[:n_results]


def optimal_orientation(view_direction, plane_family, direction_family,
                        plane_perp=False, dir_colinear=False, max_index=5, n_results=50):
    """Tensile directions perpendicular to the view direction with the highest Schmid factors.

    plane_perp:   only consider planes containing the view direction (seen edge-on).
    dir_colinear: allow Burgers vectors parallel to the view direction.

    Returns a list of (plane, direction, tensile direction, schmid) sorted by Schmid factor.
    """
    check_vectors(**{"View direction": view_direction, "Plane family": plane_family,
                     "Burgers vector family": direction_family})
    if max_index < 1:
        raise ValueError("Limit for Miller indices must be at least 1.")

    list_directions = generate_family(direction_family)
    list_tensile_directions = generate_tensile_directions(view_direction, max_index)

    systems = []
    for plane in generate_family(plane_family):
        if plane_perp and np.dot(view_direction, plane) != 0:
            continue
        for d in find_directions(plane, list_directions, view_direction, dir_colinear):
            for tensile in list_tensile_directions:
                schmid = float(np.round(schmid_factor(tensile, plane, d), 4))
                systems.append((plane, d, tensile, schmid))

    systems.sort(key=lambda x: x[3], reverse=True)
    return systems[:n_results]
