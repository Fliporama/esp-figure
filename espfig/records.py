"""Run records: results.json (every number of a run, for scripts), the reader for finished runs (old ones have only
method.txt), and `compare`."""
import json, re, shutil, subprocess, sys, time
from importlib import metadata
from pathlib import Path
import numpy as np

from .constants import HB_CUT
from .geometry import read_xyz, hbond_pairs, mol_from_xyz
from .surface import esp_local_extrema

SCHEMA = 1            # raise when a key changes meaning or disappears, not when one is added
KCAL = 627.5095       # Hartree -> kcal/mol
# Files made by calc or render that belong to one set of results: replaced or removed together (see publish)
DERIVED = ("results.json", "mol.xyz", "dens.cube", "surf.vtk", "homo.cube", "lumo.cube", "rdg.cube", "sl2rho.cube", "dg_inter.cube",
           "igm_sl2rho.cube", "wfn.molden", "charges.txt", "surface.txt", "fukui.txt", "ir_spectrum.csv", "uvvis.csv", "caption.txt", "extrema.txt",
           "ball.png", "rainbow_esp.png", "rwb_esp.png", "homo.png", "lumo.png", "nci.png", "igm.png", "ir.png", "uvvis.png")
SETTINGS = {"level": "level of theory", "ref_level": "--ref-level setting", "charge": "charge", "rerank": "--rerank setting",
            "opt": "--opt setting", "opt_conv": "--opt-conv setting", "no_hbond": "--no-hbond setting",
            "rho": "density isovalue", "grid": "--grid setting", "margin": "grid margin"}


def code_version():
    """`git describe --always --dirty` of this checkout, or "unknown" (installed copy, no git)."""
    root = Path(__file__).resolve().parent.parent
    if not (root / ".git").exists():   # installed inside someone else's repository: git would describe that one
        return "unknown"
    try:
        r = subprocess.run(["git", "--no-optional-locks", "describe", "--always", "--dirty"], cwd=root, capture_output=True, text=True)
    except OSError:
        return "unknown"
    return r.stdout.strip() if r.returncode == 0 else "unknown"


def software():
    v = {"python": sys.version.split()[0]}
    for p in ("pyscf", "rdkit", "numpy", "pyvista", "vtk", "geometric", "pyscf-dispersion"):
        try:
            v[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pass
    return v


def write_json(path, rec):
    """NaN and infinity (a failed SCF) are not JSON: written as null."""
    s = json.dumps(rec, default=lambda o: o.tolist())   # numpy arrays and scalars
    path.write_text(json.dumps(json.loads(s, parse_constant=lambda c: None), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def publish(tmp, out):
    """Move a complete set of results from tmp into the run folder. method.txt is what marks a run as finished, so the old
    one goes first and the new one comes last: a kill leaves the old run, or an unfinished one, never a mixture."""
    (out / "method.txt").unlink(missing_ok=True)
    if (out / "caption.txt").exists():
        print(f"pictures of the previous results removed from {out}: run render again")
    for k in DERIVED:
        (out / k).unlink(missing_ok=True)
    for p in sorted(tmp.iterdir(), key=lambda p: p.name == "method.txt"):
        p.replace(out / p.name)
    shutil.rmtree(tmp)


def same_xyz(path, sym, xyz):
    """Is the (first) geometry in path the same as sym, xyz, within the rounding of our files? True if there is no such file."""
    if not Path(path).exists():
        return True
    rows = [l.split() for l in Path(path).read_text(encoding="utf-8").splitlines()[2:2 + len(sym)]]   # not read_xyz: one frame only
    return [r[0] for r in rows] == list(sym) and np.allclose([[float(v) for v in r[1:4]] for r in rows], xyz, rtol=0, atol=1e-4)


def read_run(out):
    """A finished run as a dict with the layout of results.json. Runs from before results.json (2026-12-28): the main
    values from method.txt, with its rounding."""
    out = Path(out)
    if not (out / "method.txt").exists():
        sys.exit(f"{out} is not a finished run (no method.txt)")
    if (out / "results.json").exists():
        return json.loads((out / "results.json").read_text(encoding="utf-8"))
    t = (out / "method.txt").read_text(encoding="utf-8")

    def get(pattern, conv=str, default=None):
        m = re.search(pattern, t, re.M)
        return conv(m.group(1)) if m else default
    level = get(r"^level of theory: (.+?), density fitting")
    sym, xyz = read_xyz(out / "mol.xyz")
    return {
        "input": get(r"^input: (.+)"), "name": get(r"^name: (.+)"), "charge": get(r"^charge: (\S+)", int),
        "spin": get(r"^<S\^2>: .*N_alpha - N_beta = (\d+)", int, 0), "elements": sym, "coordinates_angstrom": xyz.tolist(),
        "geometry": get(r"^geometry: (.+)"), "geometry_level": level,
        "analysis_level": get(r"^analysis level: (.+?), density fitting", default=level),
        "solvent": {"name": get(r"^solvent: implicit (\w+)")} if "\nsolvent: implicit " in t else None,
        "energies_hartree": {"scf": get(r"^SCF energy: (\S+)", float), "dispersion": get(r"^dispersion energy: (\S+)", float),
                             "geometry_level_scf": get(r"^geometry-level SCF energy: (\S+)", float)},
        "scf_converged": get(r"^SCF energy: .*?\(converged: (\w+)\)") == "True",
        "surface": {"esp_min_au": get(r"^ESP range on surface: (\S+)", float), "esp_max_au": get(r"^ESP range on surface: \S+ to (\S+)", float)},
        "settings": {"level": level, "ref_level": "\nanalysis level: " in t, "charge": get(r"^charge: (\S+)", int),
                     "rerank": get(r"^DFT re-ranking .*--rerank (\d+)\)", int, 0), "opt": "optimised geometry (geomeTRIC)" in t,
                     "opt_conv": get(r"^optimisation convergence: (\w+)"), "no_hbond": "H-bond-free" in t,
                     "rho": get(r"^surface: .*rho = (\S+) a\.u\.", float), "grid": get(r"^surface: .*\(grid (\d+)\^3", int),
                     "margin": get(r"^surface: .*margin (\S+) bohr", float)}}


def check_settings(out, want):
    """Exit if the finished run in out was made with other settings than want. None = not known (old run) or not relevant."""
    have = read_run(out)["settings"]
    for k, what in SETTINGS.items():
        a, b = have.get(k), want.get(k)
        if a is not None and b is not None and a != b:
            sys.exit(f"{out} was computed with a different {what} ({a}, not {b}). Use another --name, or --force.")


def molecule_key(run):
    """Canonical SMILES (with stereo) from the final geometry, so .xyz and SMILES runs compare. Mirror images give the same
    key: their energies are equal, and conformers of an achiral molecule may be mirror images."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    keys = []
    for f in (1, -1):
        m = mol_from_xyz(run["elements"], np.array(run["coordinates_angstrom"]) * [f, 1, 1])
        try:
            rdDetermineBonds.DetermineBondOrders(m, charge=run["charge"])
            Chem.AssignStereochemistryFrom3D(m)
            m = Chem.RemoveHs(m)
        except ValueError:   # e.g. radicals: connectivity only, every H written out
            Chem.AssignStereochemistryFrom3D(m)
        keys.append(Chem.MolToSmiles(m))
    return min(keys)


def geometry_source(run):
    m = re.search(r"\(optimised at (.+) in run ", run["geometry"])
    return (f"optimised, {run['geometry_level']}" if run["settings"]["opt"] else f"optimised, {m.group(1)}" if m
            else "force-field draft" if "(draft)" in run["geometry"] else "from .xyz, origin unknown")


def compare(names, out="runs/compare.md", root="runs"):
    """Energies, ESP extrema, dipole and H-bonds of finished runs side by side, as Markdown (printed and written to out).
    Differences are given only where they mean something; if neither energies nor ESP are comparable it exits."""
    import pyvista as pv
    if len(names) < 2:
        sys.exit("compare: give at least two runs")
    runs = [read_run(Path(root) / n) for n in names]
    xyz = [np.array(r["coordinates_angstrom"]) for r in runs]

    def differ(what, vals):
        return [f"different {what}: " + ", ".join(f"{n} {v}" for n, v in zip(names, vals))] if len({str(v) for v in vals}) > 1 else []
    level = differ("level of theory", [r["analysis_level"] for r in runs])   # names the solvent model and the spin state too
    level += [f"SCF not converged: {n}" for n, r in zip(names, runs) if not r["scf_converged"]]
    no_e = (differ("molecules", [molecule_key(r) for r in runs]) + differ("charge", [r["charge"] for r in runs])
            + differ("spin (N_alpha - N_beta)", [r["spin"] for r in runs])
            + differ("solvent", [(r["solvent"] or {"name": "none"})["name"] for r in runs]) + level)
    no_v = level + differ("surface (isovalue a.u., grid points per axis, margin bohr)",
                          [tuple(r["settings"][k] for k in ("rho", "grid", "margin")) for r in runs])
    if no_e and no_v:
        sys.exit("compare: nothing to compare.\n  energies: " + "; ".join(no_e) + "\n  ESP: " + "; ".join(no_v))
    e = [r["energies_hartree"]["scf"] for r in runs]
    f = lambda v, s: "n/a" if v is None else format(v, s)
    L = ["# Comparison: " + ", ".join(names), "",
         "| run | E (Eh) | dE (kcal/mol) | ESP min (a.u.) | ESP max (a.u.) | dipole (D) | H-bonds | geometry |", "|---|---|---|---|---|---|---|---|"]
    for n, r, x in zip(names, runs, xyz):
        hb = len(hbond_pairs(mol_from_xyz(r["elements"], x), x))
        de = "n/a" if no_e else f"{(r['energies_hartree']['scf'] - min(e)) * KCAL:+.2f}"
        v = ["n/a"] * 2 if no_v else [f"{r['surface'][k]:+.4f}" for k in ("esp_min_au", "esp_max_au")]
        L.append(f"| {n} | {r['energies_hartree']['scf']:.8f} | {de} | {v[0]} | {v[1]} | {f(r.get('dipole_debye'), '.2f')} | {hb} | "
                 f"{geometry_source(r)} |")
    L += ["", "Level: " + "; ".join(dict.fromkeys(r["analysis_level"] for r in runs)) + f". H-bonds: H (on N or O)···N/O < {HB_CUT} Å, > 3 bonds apart."]
    if no_e:
        L += ["", "**No energy difference:** " + "; ".join(no_e) + "."]
    else:
        L += ["", "dE is the electronic energy only (SCF, incl. solvation and D3 if used), relative to the lowest run: no zero-point, "
              "thermal or entropy terms. One conformer each, so it carries no uncertainty estimate."]
        src = [geometry_source(r) for r in runs]
        if len(set(src)) > 1 or any(not s.startswith("optimised") for s in src):
            L += ["", "**Caution:** the geometries are not all optimised at one level (last column), so dE also contains the difference in "
                  "geometry quality."]
    if no_v:
        L += ["", "**No ESP comparison:** " + "; ".join(no_v) + "."]
    else:
        if len({r["charge"] for r in runs}) > 1:
            L += ["", "**Caution:** the total charges differ; they shift the whole ESP map."]
        bonds = [sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol_from_xyz(r["elements"], x).GetBonds())
                 for r, x in zip(runs, xyz)]
        if any(r["elements"] != runs[0]["elements"] or b != bonds[0] for r, b in zip(runs, bonds)):
            L += ["", "Surface extrema not matched: the runs don't have the same atoms in the same order."]
        else:
            sites = []   # per run: {(kind, atom, k): value}, k = k-th strongest extremum of that kind at that atom
            for n, r, x in zip(names, runs, xyz):
                d = {}
                for p in esp_local_extrema(pv.read(Path(root) / n / "surf.vtk"), r["elements"], x):
                    if (p["value"] < 0) == (p["kind"] == "min"):   # as render draws them: the others say little
                        k = 1
                        while (p["kind"], p["atom"], k) in d:
                            k += 1
                        d[p["kind"], p["atom"], k] = p["value"]
                sites.append(d)
            keys = sorted({k for d in sites for k in d}, key=lambda k: (k[0] == "max", int(re.sub(r"\D", "", k[1])), k[2]))
            L += ["", "Local ESP extrema on the surface (minima below zero, maxima above zero), matched by nearest atom:", "",
                  "| extremum | " + " | ".join(f"{n} (a.u.)" for n in names) + " | "
                  + " | ".join(f"{n} − {names[0]} (kcal/mol)" for n in names[1:]) + " |", "|---" * (2 * len(names)) + "|"]
            for k in keys:
                v = [d.get(k) for d in sites]
                L.append(f"| {k[0]} {k[1]}{f' #{k[2]}' if k[2] > 1 else ''} | " + " | ".join(f(a, "+.4f") for a in v) + " | "
                         + " | ".join(f(None if None in (a, v[0]) else (a - v[0]) * KCAL, "+.2f") for a in v[1:]) + " |")
            L += ["", "#2, #3: weaker extrema of the same kind nearest to the same atom, in order of strength; n/a: no such extremum in that run."]
    out = Path(out)
    out.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L) + f"\n\nwrote {out}")
    return out
