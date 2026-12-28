"""Surface statistics, surface check and --grid.
1. Analytic, no QM: on a sphere of radius R with V = c z (uniform between -cR and cR) area, volume, means, Pi, variances and nu
   have closed forms; with constant V the spread is 0; with one sign only nu = 0; three atoms on the z axis cut it into caps of known area.
2. surface_check on model densities: whole, cut by the box, two pieces for one molecule.
3. Water at a small grid: surface.txt and the method.txt lines, no warning; a cached run with another --grid is refused; render of
   a run without the statistics (an old run) adds them; with a 1.5 bohr margin the warning fires (stderr and method.txt)."""
import contextlib, io, re, sys, tempfile
from pathlib import Path
import numpy as np
import pyvista as pv
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import B2A, atom_surface, calc, render, surface_check, surface_stats
import espfig.calc

R, c = 2.0, 0.03
s = pv.Sphere(radius=R, theta_resolution=200, phi_resolution=200)
s["esp"] = c * s.points[:, 2]
got = surface_stats(s)
m = c * R
want = {"volume": 4 / 3 * np.pi * R ** 3, "area": 4 * np.pi * R ** 2, "area+": 2 * np.pi * R ** 2, "area-": 2 * np.pi * R ** 2,
        "mean+": m / 2, "mean-": -m / 2, "pi": m / 2, "var+": m ** 2 / 12, "var-": m ** 2 / 12, "var_tot": m ** 2 / 6, "nu": 0.25}
for k, w in want.items():
    print(f"sphere, V = c z: {k:7} {got[k]:.6g}, exact {w:.6g} ({got[k] / w - 1:+.1e})")
    assert abs(got[k] / w - 1) < 1e-3, k
assert abs(got["mean"]) < 1e-6 * m
at = atom_surface(s, np.array([[0, 0, 1.0], [0, 0, -1.0], [0, 0, 0]]))
assert np.allclose(at[0], [got["area"] * 3 / 8, m / 4, m, m * 5 / 8], rtol=0.05), at    # cap z > R/4: 3/8 of the sphere
s["esp"] = np.full(s.n_points, 0.01)
got = surface_stats(s)
assert abs(got["mean+"] - 0.01) < 1e-9 and got["pi"] < 1e-9 and got["var_tot"] < 1e-15 and got["area-"] == 0, got
assert np.isnan(got["mean-"]) and got["var-"] == 0, got
s["esp"] = 0.1 + c * s.points[:, 2]                       # one sign only: nu = 0
got = surface_stats(s)
assert got["nu"] == 0 and abs(got["var_tot"] / (m ** 2 / 3) - 1) < 1e-3, got


def blobs(*centres, n=60):
    g = pv.ImageData(dimensions=(n, n, n), spacing=(0.1,) * 3, origin=(-2.95,) * 3)   # box +-2.95 Å
    r2 = [((g.points - np.array(q)) ** 2).sum(1) for q in centres]
    g.point_data["rho"] = sum(np.exp(-x / 0.18) for x in r2)
    return g, g.contour([0.001], scalars="rho")


g, w = blobs((0, 0, 0))
text, bad = surface_check(w, g, 1, 1)
q = float(re.search(r"sums to (\S+) of", text).group(1))
assert not bad and abs(q * B2A ** 3 - (np.pi * 0.18) ** 1.5) < 1e-3, (text, bad)
text, bad = surface_check(*blobs((2.5, 0, 0))[::-1], 1, 1)
assert len(bad) == 2 and "cut off" in bad[0] and "open edges" in bad[1] and "WARNING" in text, bad
text, bad = surface_check(*blobs((-1.7, 0, 0), (1.7, 0, 0))[::-1], 1, 1)
assert len(bad) == 1 and "2 pieces for 1 molecule" in bad[0], bad
assert not surface_check(*blobs((-1.7, 0, 0), (1.7, 0, 0))[::-1], 2, 1)[1]

with tempfile.TemporaryDirectory() as root:
    xyz = Path(root) / "w.xyz"
    xyz.write_text("3\nwater\nO 0 0 0.117300\nH 0 0.757200 -0.469200\nH 0 -0.757200 -0.469200\n")

    def run(name, **kw):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            out = calc(str(xyz), name, root=root, **kw)
        return out, (out / "method.txt").read_text(encoding="utf-8"), err.getvalue()
    out, t, err = run("w", grid=50)
    assert "(grid 50^3, margin 6.0 bohr)" in t and "surface check: closed" in t and "\nsurface statistics: " in t, t
    assert "cut off" not in err and len((out / "surface.txt").read_text(encoding="utf-8").splitlines()) == 22
    assert "already" not in t and run("w", grid=50)[1] == t       # same grid: cached
    try:
        run("w", grid=60)
        raise AssertionError("another --grid was accepted")
    except SystemExit as e:
        assert "--grid" in str(e.code), e.code
    line = re.search(r"^surface statistics: .+\n", t, re.M).group(0)
    (out / "method.txt").write_text(t.replace(line, ""), encoding="utf-8")   # as an old run
    (out / "surface.txt").unlink()
    for _ in range(2):
        render("w", style="rwb", root=root)
        assert line in (out / "caption.txt").read_text(encoding="utf-8") and (out / "surface.txt").exists()
    espfig.calc.MARGIN = 1.5
    _, t, err = run("cut", grid=50)
    assert "cut off by the grid box" in err and "surface check: WARNING: the surface is cut off" in t and "open edges" in t, (t, err)
    print(err.strip())
print("test_surfstats OK")
