"""Numbers from the surface: is it whole, its area and volume, the statistics of V on it (GIPF), and each atom's share."""
from pathlib import Path
import numpy as np

from .constants import B2A, ISO

KCAL = 627.5095   # Hartree -> kcal/mol


def facets(surf):
    """Triangles of the surface: corner indices, areas (Å²) and V (mean of the three corners, as Multiwfn takes it)."""
    tri = surf.triangulate().faces.reshape(-1, 4)[:, 1:]
    p = np.asarray(surf.points, float)[tri]
    return tri, np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2, np.asarray(surf["esp"])[tri].mean(1)


def surface_check(surf, cube, molecules, electrons):
    """Is the density surface whole? Returns the method.txt text and the list of problems (empty if none)."""
    r = cube["rho"].reshape(cube.dimensions, order="F")
    edge = max(f.max() for a in range(3) for f in (r.take(0, a), r.take(-1, a)))   # density on the six box faces
    n = surf.connectivity()["RegionId"].max() + 1
    bad = []
    if edge >= ISO:
        bad.append(f"the surface is cut off by the grid box (density up to {edge:.1e} a.u. on a box face)")
    if surf.n_open_edges:
        bad.append(f"the surface is not closed ({surf.n_open_edges} open edges)")
    if n > molecules:
        bad.append(f"the surface is in {n} pieces for {molecules} molecule{'s' * (molecules > 1)}")
    q = r.sum() * np.prod(cube.spacing) / B2A ** 3   # rho ~ 0 on the faces, so this is the trapezoid rule
    return (f"surface check: {'WARNING: ' + '; '.join(bad) if bad else f'closed, clear of the grid box (density on its faces <= {edge:.1e} a.u.)'}"
            f"; {n} piece{'s' * bool(n > 1)}, {molecules} molecule{'s' * (molecules > 1)}\n"
            f"density on the grid: sums to {q:.3f} of {electrons} electrons (the grid is too coarse for the sharp peaks at the "
            f"nuclei, so a difference of tenths of an electron or more is normal; it tests neither the SCF nor the surface)\n"), bad


def surface_stats(surf):
    """Area-weighted statistics of V (a.u.) over the facets; areas in Å², volume in Å³. If one sign does not occur,
    its mean and variance and nu are nan, and sigma^2_tot is the other sign's variance (as in Multiwfn)."""
    _, a, v = facets(surf)

    def mean(x, on):
        return float(a[on] @ x[on] / a[on].sum()) if a[on].sum() > 0 else np.nan
    pos, neg, every = v > 0, v < 0, v == v
    m, mp, mn = mean(v, every), mean(v, pos), mean(v, neg)
    sp, sn = mean((v - mp) ** 2, pos), mean((v - mn) ** 2, neg)
    tot = float(np.nansum([sp, sn]))
    return {"volume": surf.volume if not surf.n_open_edges else np.nan, "area": a.sum(), "area+": a[pos].sum(),
            "area-": a[neg].sum(), "mean": m, "mean+": mp, "mean-": mn, "pi": mean(abs(v - m), every), "var+": sp, "var-": sn,
            "var_tot": tot, "nu": sp * sn / tot ** 2 if tot > 0 else np.nan}


def atom_surface(surf, xyz):
    """Each atom's share of the surface: the facets whose centre is nearest to its nucleus (Multiwfn's default partition).
    Rows (area Å², V_min, V_max, mean V), nan for an atom with no surface."""
    from scipy.spatial import cKDTree
    tri, a, v = facets(surf)
    own = cKDTree(xyz).query(np.asarray(surf.points)[tri].mean(1))[1]
    rows = []
    for k in range(len(xyz)):
        on = own == k
        c = np.asarray(surf["esp"])[tri[on]]
        rows.append((a[on].sum(), c.min(), c.max(), a[on] @ v[on] / a[on].sum()) if on.any() else (0.0, np.nan, np.nan, np.nan))
    return np.array(rows)


def write_stats(out, surf, sym, xyz):
    """Writes surface.txt; returns the summary line for method.txt or, for a run made before this existed, caption.txt."""
    s = surface_stats(surf)
    rows = [("volume", "volume inside the surface", "Å^3", 1), ("area", "surface area", "Å^2", 1), ("area+", "area with V > 0", "Å^2", 1),
            ("area-", "area with V < 0", "Å^2", 1), ("mean", "mean V", "a.u.", KCAL), ("mean+", "mean of V > 0", "a.u.", KCAL),
            ("mean-", "mean of V < 0", "a.u.", KCAL), ("pi", "Pi, average deviation |V - mean V|", "a.u.", KCAL),
            ("var+", "sigma^2_+, variance of V > 0", "a.u.^2", KCAL ** 2), ("var-", "sigma^2_-, variance of V < 0", "a.u.^2", KCAL ** 2),
            ("var_tot", "sigma^2_tot = sigma^2_+ + sigma^2_-", "a.u.^2", KCAL ** 2),
            ("nu", "nu = sigma^2_+ sigma^2_- / (sigma^2_tot)^2, at most 0.25", "", 1)]
    num = lambda x, f: format(x, f) if x == x else "n/a"
    t = ("# ESP statistics on the surface of surf.vtk (GIPF quantities of Politzer, Murray and co-workers, as defined in the Multiwfn\n"
         "# manual, section 3.15). Means are area-weighted over the triangles, V of a triangle = mean of its three corners.\n"
         "# sigma^2_tot is the sum of the two one-sign variances, not the variance of V over the whole surface.\n")
    for k, name, unit, f in rows:
        kcal = f"  ({num(s[k] * f, '.3f')} {'(kcal/mol)^2' if 'var' in k else 'kcal/mol'})" if f != 1 else ""
        t += f"{name}: {num(s[k], '.4f' if f == 1 else '.6f' if f == KCAL else '.4e')} {unit}{kcal}".rstrip() + "\n"
    t += ("\n# Share of each atom: triangles whose centre is nearest to its nucleus; V_min and V_max over their corners.\n"
          "# n/a: the atom has no surface of its own.\n"
          "# atom (1-based)  area (Å^2)  V_min  V_max  mean V (a.u.)  V_min  V_max  mean V (kcal/mol)\n")
    for k, r in enumerate(atom_surface(surf, xyz)):
        t += (f"{sym[k]}{k + 1} {r[0]:.3f} " + " ".join(num(x, "+.5f") for x in r[1:]) + " "
              + " ".join(num(x * KCAL, "+.2f") for x in r[1:]) + "\n")
    (Path(out) / "surface.txt").write_text(t, encoding="utf-8")
    return (f"surface statistics: volume {num(s['volume'], '.2f')} Å^3, area {s['area']:.2f} Å^2 (V > 0: {s['area+']:.2f}, V < 0: "
            f"{s['area-']:.2f}); mean V {s['mean']:.5f}, V > 0 {num(s['mean+'], '.5f')}, V < 0 {num(s['mean-'], '.5f')}, Pi {s['pi']:.5f} a.u.; "
            f"sigma^2 + {num(s['var+'], '.3e')}, - {num(s['var-'], '.3e')}, total {s['var_tot']:.3e} a.u.^2; nu {num(s['nu'], '.3f')}; "
            f"definitions and values per atom in surface.txt\n")
