"""Density cube -> isosurface, the ESP at points, and its extrema on the surface."""
from pathlib import Path
import numpy as np

from .constants import B2A, EXT_R


def read_cube(path):
    """Gaussian cube (bohr) -> PyVista grid (Å) with point data 'rho'."""
    import pyvista as pv
    L = Path(path).read_text().split("\n")
    n, *o = L[2].split()
    ax = [L[3 + i].split() for i in range(3)]
    shape = [int(a[0]) for a in ax]
    step = np.array([a[1:4] for a in ax], float)
    data = np.array(" ".join(L[6 + abs(int(n)):]).split(), float).reshape(shape)
    g = pv.ImageData(dimensions=shape, spacing=np.diag(step) * B2A, origin=np.array(o[:3], float) * B2A)
    g.point_data["rho"] = data.ravel(order="F")
    return g


def esp_extrema(surf, sym, xyz):
    """Most negative and most positive ESP on the surface, with the nearest atom (e.g. 'O12', 1-based)."""
    out = []
    for kind, i in (("min", int(surf["esp"].argmin())), ("max", int(surf["esp"].argmax()))):
        p = surf.points[i]
        k = int(np.linalg.norm(xyz - p, axis=1).argmin())
        out.append({"kind": kind, "value": float(surf["esp"][i]), "point": p, "atom": f"{sym[k]}{k + 1}"})
    return out


def esp_local_extrema(surf, sym, xyz, r=EXT_R):
    """All local ESP minima/maxima on the surface, like Multiwfn's surface analysis: a vertex lower (higher) than every
    vertex within r Å of it. The radius, not the mesh's one-ring, decides, so small ripples between neighbouring
    vertices don't count. Sorted minima first, most negative first, then maxima, most positive first."""
    from scipy.spatial import cKDTree
    p, v = np.asarray(surf.points), np.asarray(surf["esp"])
    rank = np.empty(len(v), int)
    rank[np.argsort(v, kind="stable")] = np.arange(len(v))   # ties broken by index: two equal vertices can't both win
    out = []
    for i, nb in enumerate(cKDTree(p).query_ball_point(p, r)):
        kind = "min" if rank[i] == rank[nb].min() else "max" if rank[i] == rank[nb].max() else None
        if kind:
            k = int(np.linalg.norm(xyz - p[i], axis=1).argmin())
            out.append({"kind": kind, "value": float(v[i]), "point": p[i], "atom": f"{sym[k]}{k + 1}"})
    return sorted(out, key=lambda e: (e["kind"] == "max", e["value"] * (1 if e["kind"] == "min" else -1)))


def esp_at(mol, dm, pts):
    """ESP (a.u.) of nuclei + electrons at points (bohr). Nuclear charges are mol.atom_charges() (effective with an ECP)."""
    from pyscf import gto, df
    V = np.zeros(len(pts))
    for i in range(0, len(pts), 1500):   # chunked to limit memory
        p = pts[i:i + 1500]
        V[i:i + 1500] = -np.einsum("ijp,ij->p", df.incore.aux_e2(mol, gto.fakemol_for_charges(p)), dm)  # electrons
    for zc, R in zip(mol.atom_charges(), mol.atom_coords()):
        V += zc / np.linalg.norm(pts - R, axis=1)                                                      # nuclei
    return V
