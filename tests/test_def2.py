"""def2 + ECP mixed basis: CH3I gets def2-SVP + ECP on I and 6-31G(d) elsewhere (energy = direct PySCF), the ESP uses
I's effective nuclear charge (sigma hole + negative belt, not a huge positive ESP); HBr (Z = 35) is unchanged;
SMILES with I and elements without a def2-SVP ECP are refused. Same check for Kr, GeH4 (6-31G(d)), BiH3, and the CH2I
radical (UKS next to an ECP); their geometries are only roughly right."""
import re, tempfile
from pathlib import Path
import numpy as np
import pyvista as pv
from pyscf import gto, dft
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import calc, read_xyz, render


def refused(word, *a, **kw):
    try:
        calc(*a, **kw)
    except SystemExit as e:
        assert word in str(e), e
        return
    raise AssertionError(f"not refused: {a} {kw}")


def direct(out, heavy, spin=0):
    """SCF energy from method.txt and from a plain PySCF run on the run's mol.xyz."""
    sym, x = read_xyz(out / "mol.xyz")
    mf = (dft.UKS if spin else dft.RKS)(gto.M(atom=list(zip(sym, map(tuple, x))), spin=spin, verbose=0,
                                              basis={**{h: "def2-svp" for h in heavy}, "default": "6-31g*"},
                                              ecp={h: "def2-svp" for h in heavy})).density_fit()
    mf.xc = "b3lyp"
    return float(re.search(r"SCF energy: (\S+)", (out / "method.txt").read_text(encoding="utf-8")).group(1)), mf.kernel()


with tempfile.TemporaryDirectory() as root:
    f = Path(root) / "ch3i.xyz"
    f.write_text("5\nmethyl iodide\nC 0 0 0\nI 0 0 2.140\nH 1.028 0 -0.363\nH -0.514 0.890 -0.363\nH -0.514 -0.890 -0.363\n")
    out = calc(str(f), "ch3i", root=root)
    log = (out / "method.txt").read_text(encoding="utf-8")
    lo, hi = map(float, re.search(r"ESP range on surface: (\S+) to (\S+)", log).groups())
    sym, x = read_xyz(Path(root) / "ch3i" / "mol.xyz")
    e, ref = direct(out, ["I"])
    assert abs(e - ref) < 1e-6, (e, ref)
    assert "B3LYP/6-31G(d) + def2-SVP/ECP (I)" in log and "effective charges (I 25" in log, log
    assert -0.1 < lo < -0.01 and 0.01 < hi < 0.1, (lo, hi)          # full Z = 53 would make it strongly positive
    s = pv.read(out / "surf.vtk")
    V, c, i = s.point_data["esp"], x[sym.index("C")], x[sym.index("I")]
    v = s.points - i
    on_axis = v @ (i - c) / np.linalg.norm(i - c) / np.linalg.norm(v, axis=1) > np.cos(np.radians(15))
    assert V[on_axis].max() > 0.01, V[on_axis].max()                                     # sigma hole beyond I
    assert sym[np.linalg.norm(x - s.points[V.argmin()], axis=1).argmin()] == "I"         # negative belt around I
    refused("not supported yet", str(Path(root) / "ch3i.xyz"), "ch3i_n", root=root, nci=True)

    f = Path(root) / "hbr.xyz"
    f.write_text("2\nhydrogen bromide\nH 0 0 0\nBr 0 0 1.414\n")
    assert "def2" not in (calc(str(f), "hbr", root=root) / "method.txt").read_text(encoding="utf-8")

    f = Path(root) / "h2se.xyz"   # Se (Z = 34): .xyz only, 6-31G(d), no ECP
    f.write_text("3\nhydrogen selenide\nSe 0 0 0\nH 1.460 0 0\nH -0.034 1.460 0\n")
    log = (calc(str(f), "h2se", root=root) / "method.txt").read_text(encoding="utf-8")
    assert "def2" not in log and "6-31G(d)" in log, log
    refused("need .xyz input", "[SeH2]", "x", root=root)

    for name, text, heavy, spin in (
            ("kr", "1\n\nKr 0 0 0\n", [], 0),
            ("geh4", "5\n\nGe 0 0 0\nH .88 .88 .88\nH -.88 -.88 .88\nH -.88 .88 -.88\nH .88 -.88 -.88\n", [], 0),
            ("bih3", "4\n\nBi 0 0 0\nH 1.437 0 1.05\nH -.7185 1.2445 1.05\nH -.7185 -1.2445 1.05\n", ["Bi"], 0),
            ("ch2i", "4\n\nC 0 0 0\nI 0 0 2.05\nH .93 0 -.54\nH -.93 0 -.54\n", ["I"], 1)):
        f = Path(root) / f"{name}.xyz"
        f.write_text(text)
        out = calc(str(f), name, root=root, spin=spin)
        a, b = direct(out, heavy, spin)
        assert abs(a - b) < 1e-6, (name, a, b)
        V = pv.read(out / "surf.vtk")["esp"]
        assert abs(V).max() < 0.1, (name, V.min(), V.max())   # full instead of effective charges: > 1 a.u.
        log = (out / "method.txt").read_text(encoding="utf-8")
        assert ("def2" in log) == bool(heavy) and ("(doublet)" in log and "<S^2>: 0.7" in log) == bool(spin), log
        render(name, style="rwb", root=root)   # a single atom has no bonds and no long axis

    refused("need .xyz input", "CI", "x", root=root)
    f = Path(root) / "fr.xyz"   # def2 stops at Rn (Z = 86)
    f.write_text("1\nfrancium\nFr 0 0 0\n")
    refused("unsupported element Fr", str(f), "fr", root=root, spin=1)
print(f"ok (CH3I E {e:.8f}, ESP {lo} to {hi})")
