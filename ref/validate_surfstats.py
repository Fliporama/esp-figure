"""Our surface statistics (espfig/surfstats.py) against Multiwfn main function 12 on the same wavefunctions, the convergence with
calc --grid, and what the Taubin smoothing of the surface does.

Molecules: water, formamide, acrylic acid (RDKit geometries), ammonium (V > 0 everywhere). B3LYP/6-31G(d), gas, as calc's default.
Multiwfn reads a molden file of the same SCF; its surface is an unsmoothed marching-tetrahedra isosurface at rho = 0.001.
Usage: python ref/validate_surfstats.py WORKDIR  -> ref/validate_surfstats.txt  (~10 min on 3 cores; needs Multiwfn, env MULTIWFN)
"""
import glob, os, re, resource, subprocess, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import esp_figure as ef
import pyvista as pv
from pyscf import dft, gto
from pyscf.tools import molden

MOLS = {"water": "O", "formamide": "NC=O", "acrylic": "C=CC(=O)O", "ammonium": "[NH4+]"}
GRIDS = (60, 80, 100, 150, 200)
K, B = 627.5095, ef.B2A
W = Path(sys.argv[1]).resolve()
W.mkdir(parents=True, exist_ok=True)
KEYS = [("volume", "Å^3", 1, r"Volume:.*\(\s*(\S+) Ang"), ("area", "Å^2", 1, r"Overall surface area:.*\(\s*(\S+) Ang"),
        ("area+", "Å^2", 1, r"Positive surface area:.*\(\s*(\S+) Ang"), ("area-", "Å^2", 1, r"Negative surface area:.*\(\s*(\S+) Ang"),
        ("mean", "kcal/mol", K, r"Overall average value:.*\(\s*(\S+) kcal"), ("mean+", "kcal/mol", K, r"Positive average value:.*\(\s*(\S+) kcal"),
        ("mean-", "kcal/mol", K, r"Negative average value:.*\(\s*(\S+) kcal"), ("pi", "kcal/mol", K, r"separation \(Pi\):.*\(\s*(\S+) kcal"),
        ("var+", "(kcal/mol)^2", K * K, r"Positive variance:.*\(\s*(\S+) \(kcal"), ("var-", "(kcal/mol)^2", K * K, r"Negative variance:.*\(\s*(\S+) \(kcal"),
        ("var_tot", "(kcal/mol)^2", K * K, r"sigma\^2_tot\):.*\(\s*(\S+) \(kcal"), ("nu", "", 1, r"Balance of charges \(nu\):\s*(\S+)")]
txt = []


def say(s=""):
    txt.append(s)
    print(s, flush=True)


def multiwfn(d, step):
    """Whole-surface values, extrema counts, per-atom rows {atom: (area, min, max, mean)} and vertices (bohr, V a.u.)."""
    exe = sorted(glob.glob(ef.MULTIWFN))[-1]
    (d / "vtx.txt").unlink(missing_ok=True)
    hard = resource.getrlimit(resource.RLIMIT_STACK)[1]
    resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))
    r = subprocess.run([exe, "w.molden"], input=f"12\n3\n{step}\n0\n7\n11\nn\n-1\n-1\nq\n", text=True, capture_output=True, cwd=d,
                       env={**os.environ, "OMP_STACKSIZE": "200M", "Multiwfnpath": str(Path(exe).parent)}).stdout
    (d / f"multiwfn_{step}.log").write_text(re.sub(r"[^\n]*Progress: \[[^\n]*\n", "", r))
    res = {k: float(re.search(p, r).group(1)) for k, _, _, p in KEYS}
    res["min"], res["max"] = (float(re.search(rf"Global surface {k}imum:\s+(\S+) a.u.", r).group(1)) * K for k in ("min", "max"))
    res["n"] = tuple(int(re.search(rf"number of surface {k}ima:\s+(\d+)", r).group(1)) for k in ("min", "max"))
    # per atom: first table area/min/max, second table the mean of all its facets
    a, b = r.split("Minimal and maximal value below are in kcal/mol")[1].split("Average and variance below")[:2]
    rows = lambda t: {int(l.split()[0]): l.split()[1:] for l in t.splitlines() if re.match(r"\s+\d+\s+-?[\d.]+\s", l)}
    b = b.split("Internal charge separation")[0]
    A, M = rows(a), rows(b)
    v = np.array([l.split()[:4] for l in (d / "vtx.txt").read_text().splitlines() if len(l.split()) >= 4], float)
    return res, {k: (float(A[k][0]), float(A[k][3]), float(A[k][4]), float(M[k][0])) for k in A}, v


def rho_grad(mol, dm, p):
    """Density and |grad rho| (a.u.) at points (bohr), from the wavefunction."""
    r = dft.numint.eval_rho(mol, dft.numint.eval_ao(mol, p, deriv=1), dm, xctype="GGA")
    return r[0], np.linalg.norm(r[1:4], axis=0)


say("Surface statistics: esp_figure (calc --grid N) against Multiwfn main function 12, same wavefunction, B3LYP/6-31G(d) gas.")
for name, smi in MOLS.items():
    d = W / name
    d.mkdir(exist_ok=True)
    sym, xyz, q, _, _ = ef.geometry(smi, 0, False)
    g = d / "geom.xyz"
    g.write_text(ef.xyz_text(sym, xyz, name))
    sym, xyz = ef.read_xyz(g)
    mol = gto.M(atom=[(s, tuple(map(float, r))) for s, r in zip(sym, xyz)], charge=q, basis="6-31g*", verbose=0)
    mf = dft.RKS(mol).density_fit()
    mf.xc = "b3lyp"
    mf.kernel()
    molden.from_scf(mf, str(d / "w.molden"))
    dm = mf.make_rdm1()
    ours, at, loc = {}, {}, {}
    for n in GRIDS:
        out = ef.calc(str(g), f"g{n}", charge=q, root=str(d), grid=n)
        e = float(re.search(r"SCF energy: (\S+)", (out / "method.txt").read_text(encoding="utf-8")).group(1))
        assert abs(e - mf.e_tot) < 1e-7, (e, mf.e_tot)
        s = pv.read(out / "surf.vtk")
        ours[n] = ef.surface_stats(s)
        ours[n].update(min=float(s["esp"].min()), max=float(s["esp"].max()))
        at[n] = ef.atom_surface(s, xyz)
        kinds = [x["kind"] for x in ef.esp_local_extrema(s, sym, xyz)]
        loc[n] = (kinds.count("min"), kinds.count("max"))
    mw = {st: multiwfn(d, st) for st in (0.25, 0.1)}
    step = (np.ptp(xyz, axis=0) / B + 12) / 99
    say(f"\n=== {name} ({len(sym)} atoms, charge {q:+d}); --grid 100 = {step.min():.2f}-{step.max():.2f} bohr spacing")
    say(f"{'':8} {'unit':13}" + "".join(f"{f'grid {n}':>11}" for n in GRIDS) + f"{'Mwfn 0.25':>11}{'Mwfn 0.10':>11}{'100 vs 0.10':>13}")
    for k, u, f in [(k, u, f) for k, u, f, _ in KEYS] + [("min", "kcal/mol", K), ("max", "kcal/mol", K)]:
        o, r = {n: ours[n][k] * f for n in GRIDS}, mw[0.1][0][k]
        rel = f"{o[100] - r:+13.3f}" if k == "mean" else f"{o[100] / r - 1:+13.2%}" if r and r == r and o[100] == o[100] else f"{'n/a':>13}"
        say(f"{k:8} {u:13}" + "".join(f"{o[n]:11.4f}" for n in GRIDS) + f"{mw[0.25][0][k]:11.4f}{r:11.4f}{rel}")
    say("local extrema (min, max): " + ", ".join(f"grid {n} {loc[n]}" for n in GRIDS) + f"; Multiwfn {mw[0.25][0]['n']} / {mw[0.1][0]['n']}")
    say("per atom, grid 100 minus Multiwfn 0.10: area Å^2 (theirs), V_min, V_max, mean V kcal/mol")
    for k, s in enumerate(sym):
        r = mw[0.1][1].get(k + 1)
        o = at[100][k] * [1, K, K, K]
        say(f"  {s}{k + 1:<3}" + (f" {o[0] - r[0]:+8.3f} ({r[0]:7.3f}) {o[1] - r[1]:+7.2f} {o[2] - r[2]:+7.2f} {o[3] - r[3]:+7.2f}" if r else
                                  f" no surface in Multiwfn; ours {o[0]:.3f} Å^2"))
    v = mw[0.1][2]
    dv = (ef.esp_at(mol, dm, v[:, :3]) - v[:, 3] / (1 if abs(v[:, 3]).max() < 1 else K)) * K
    r, _ = rho_grad(mol, dm, v[:, :3])
    say(f"V at Multiwfn's {len(v)} vertices, ours - theirs: mean |d| {abs(dv).mean():.4f}, max {abs(dv).max():.4f} kcal/mol; "
        f"rho there {r.min():.6f}-{r.max():.6f}")
    for n in (100, 200):   # smoothing keeps the vertex numbering, so raw and smoothed vertices pair up
        raw = ef.read_cube(d / f"g{n}" / "dens.cube").contour([ef.ISO], scalars="rho")
        smo = raw.smooth_taubin(n_iter=30)
        V = []
        for what, m in (("raw contour", raw), ("Taubin smoothed", smo)):
            p = np.asarray(m.points, float) / B
            r, gr = rho_grad(mol, dm, p)
            m["esp"] = ef.esp_at(mol, dm, p)
            V.append(m["esp"] * K)
            off = (r - ef.ISO) / gr * B
            st = ef.surface_stats(m)
            say(f"grid {n} {what:16}: rho {r.min():.6f}-{r.max():.6f}; distance from the true rho = 0.001 surface: mean "
                f"{abs(off).mean():.5f}, max {abs(off).max():.5f} Å; V {V[-1].min():.3f} to {V[-1].max():.3f}; area {st['area']:.3f}, "
                f"volume {st['volume']:.3f}, var_tot {st['var_tot'] * K * K:.3f}")
        mv = np.linalg.norm(smo.points - raw.points, axis=1)
        say(f"grid {n} smoothing moves a vertex by mean {mv.mean():.5f}, max {mv.max():.5f} Å (mostly along the surface); V at a vertex "
            f"by mean {abs(V[1] - V[0]).mean():.3f}, max {abs(V[1] - V[0]).max():.3f} kcal/mol")
Path(__file__).with_suffix(".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
