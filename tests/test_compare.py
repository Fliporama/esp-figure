"""compare, on made-up runs with only method.txt (as before results.json; no DFT, seconds): values, matched extrema, and what it refuses."""
import io, re, tempfile
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np, pyvista as pv
from _root import ROOT
from esp_figure import calc, compare, read_run, read_xyz  # noqa: F401
from espfig.records import molecule_key

WATER = (["O", "H", "H"], np.array([[0, 0, 0.117], [0, 0.757, -0.469], [0, -0.757, -0.469]]))
B3 = "B3LYP/6-31G(d)"


def fake(root, name, e=-76.4, esp=1.0, mol=WATER, charge=0, level=B3, ref="", solvent="", grid=100, conv=True, geo="geometry read from w.xyz"):
    d = Path(root) / name
    d.mkdir()
    sym, xyz = mol
    (d / "mol.xyz").write_text(f"{len(sym)}\n\n" + "".join(f"{s} {x} {y} {z}\n" for s, (x, y, z) in zip(sym, xyz)))
    s = pv.Sphere(radius=2.0, theta_resolution=60, phi_resolution=60)
    q = [-0.8 if a == "O" else 0.4 for a in sym]             # a smooth potential: minimum at O, a maximum at each H
    s["esp"] = esp * 0.529177 * sum(c / np.linalg.norm(s.points - r, axis=1) for c, r in zip(q, xyz))
    s.save(d / "surf.vtk")
    (d / "method.txt").write_text(
        f"input: w.xyz\nname: {name}\ncharge: {charge}\natoms: {len(sym)}\ngeometry: {geo}\nlevel of theory: {level}, density fitting (x)\n"
        f"SCF energy: {e:.8f} Eh (converged: {conv})\n" + (f"solvent: implicit {solvent}, IEF-PCM\n" if solvent else "")
        + (f"analysis level: {ref}, density fitting; x\n" if ref else "")
        + f"surface: electron density isosurface rho = 0.001 a.u. (grid {grid}^3, margin 6.0 bohr), {s.n_points} vertices\n"
        f"ESP range on surface: {s['esp'].min():.4f} to {s['esp'].max():.4f} a.u.\ncaption: x\n", encoding="utf-8")
    return s["esp"]


with tempfile.TemporaryDirectory() as root:
    def run(*names):
        with redirect_stdout(io.StringIO()):
            return compare(names, out=Path(root) / "c.md", root=root).read_text(encoding="utf-8")

    def refused(*names):
        try:
            run(*names)
        except SystemExit as e:
            return str(e)
        raise AssertionError(f"{names} was not refused")
    v = fake(root, "a")
    fake(root, "b", e=-76.4 + 1 / 627.5095, esp=1.1)
    md = run("a", "b")
    print(md)
    row = lambda k: [c.strip() for c in re.search(rf"^\| {k} \|(.+)\|$", md, re.M).group(1).split("|")]
    assert row("a")[1] == "+0.00" and row("b")[1] == "+1.00", md
    assert row("a")[2:4] == [f"{v.min():+.4f}", f"{v.max():+.4f}"], md
    lo = row("min O1")
    assert float(lo[0]) == round(float(v.min()), 4) and abs(float(lo[2]) - 0.1 * v.min() * 627.5095) < 0.006, (lo, v.min())
    assert row("max H2")[0].startswith("+") and row("max H3") and "electronic energy only" in md and "no uncertainty" in md, md
    assert "**Caution:** the geometries" in md, md               # origin unknown

    fake(root, "wet", level=f"{B3} + IEF-PCM(water, eps 78.3553)", solvent="water")
    fake(root, "ref", ref="PBE0-D3(BJ)/6-311+G(d,p)", e=-76.3)   # same 'level of theory' line, other energy and ESP
    fake(root, "uks", level=f"U{B3} (triplet)")
    fake(root, "bad", conv=False)
    for n, why in (("wet", "different solvent"), ("ref", "different level of theory"), ("uks", "different level"), ("bad", "not converged")):
        msg = refused("a", n)
        assert why in msg and "energies:" in msg and "ESP:" in msg, msg
    fake(root, "ion", charge=2)                                   # ESP comparable (with a caution), energies not
    md = run("a", "ion")
    assert "different charge" in md and "kcal/mol) |" in md and "total charges differ" in md and "| n/a |" in md, md
    fake(root, "fine", grid=200)                                  # energies comparable, ESP not
    md = run("a", "fine")
    assert "**No ESP comparison:** different surface" in md and "| +0.00 | n/a | n/a |" in md and "min O1" not in md, md
    swap = [1, 0, 2]
    fake(root, "swap", mol=([WATER[0][i] for i in swap], WATER[1][swap]))   # same molecule, other atom order
    md = run("a", "swap")
    assert "not matched" in md and "No energy" not in md, md
    assert "at least two" in refused("a") and "not a finished run" in refused("a", "nothere")

    # stereoisomers are different molecules, conformers and mirror images are not
    from rdkit import Chem
    from rdkit.Chem import AllChem

    def key(smiles, seed=1, flip=1):
        m = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(m, randomSeed=seed)
        return molecule_key({"elements": [a.GetSymbol() for a in m.GetAtoms()], "charge": 0,
                             "coordinates_angstrom": m.GetConformer().GetPositions() * [flip, 1, 1]})
    syn, iso = "C[C@@H](C(N)=O)C[C@H](C)C(N)=O", "C[C@@H](C(N)=O)C[C@@H](C)C(N)=O"
    assert key(syn) == key(syn, 5) == key(syn, 2, -1) != key(iso) == key(iso, 3, -1)
    assert key("C/C=C/C") != key("C/C=C\\C") and key("CCC=O") != key("CC(C)=O")
print("ok")
