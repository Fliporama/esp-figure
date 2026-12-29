"""render --extrema / --hbonds: same H-bond definition as method.txt, extrema on the right atoms (seconds)."""
import re, tempfile
from pathlib import Path
import pyvista as pv
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import calc, method_text, panel, render, read_xyz, mol_from_xyz, hbond_pairs, hbonds, esp_extrema

# H-bond lines use the same definition as the count in method.txt (PAM3 pilot: 2 after optimisation)
sym, xyz = read_xyz(ROOT / "tests/data/pam3_opt.xyz")
m = mol_from_xyz(sym, xyz)
pairs = hbond_pairs(m, xyz)
assert len(pairs) == 2 == hbonds(m, xyz), pairs
assert all(sym[h] == "H" and sym[a] in ("N", "O") for h, a in pairs)

with tempfile.TemporaryDirectory() as root:
    out = calc("O", "water", root=root)
    sym, xyz = read_xyz(out / "mol.xyz")
    surf = pv.read(out / "surf.vtk")
    ex = {e["kind"]: e for e in esp_extrema(surf, sym, xyz)}
    assert ex["min"]["atom"].startswith("O") and ex["max"]["atom"].startswith("H"), ex
    assert ex["min"]["value"] == surf["esp"].min() and ex["max"]["value"] == surf["esp"].max()
    render("water", style="rwb", root=root, extrema=True, hbond_lines=True)
    cap = (out / "caption.txt").read_text(encoding="utf-8")
    assert "ESP minimum" in cap and "ESP maximum" in cap and "H-bonds drawn: none" in cap, cap
    assert (out / "rwb_esp.png").exists()
    panel(["water", "water"], ["a", "b"], style="rwb", out=str(Path(root) / "p.png"), root=root)   # ΔE is not ΔG
    txt = (Path(root) / "p.txt").read_text(encoding="utf-8")
    assert "not a free energy" in txt, txt
# A solvent run made before the caption sentence existed gets it at render time, once; a gas run never does
with tempfile.TemporaryDirectory() as root:
    for name, solv in (("old_aq", "solvent: implicit water, IEF-PCM\n"), ("gas", "")):
        d = Path(root) / name
        d.mkdir()
        (d / "method.txt").write_text(f"level: x\n{solv}caption: Electrostatic potential ... (geometry).\n", encoding="utf-8")
        cap = re.search(r"^caption: (.*)$", method_text(d), re.M).group(1)
        assert cap.count("solute polarised") == (1 if solv else 0), cap
print("ok")
