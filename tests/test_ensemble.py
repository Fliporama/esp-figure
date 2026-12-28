"""`ensemble`: Boltzmann weights against a hand calculation; mirror/symmetry factors of known shapes; a minimum reached twice
counts once; 1,2-difluoroethane killed after its first conformer and rerun (finished member untouched), table = method.txt."""
import os, re, signal, subprocess, sys, tempfile, time
from pathlib import Path
import numpy as np
from _root import ROOT
from esp_figure import PAM3
from espfig.ensemble import achiral, boltzmann, choose, frame, merge, shape_weight
from espfig.geometry import conformers, distinct_minima, smiles_mol

# By hand: RT = 1.987204e-3 * 298.15 = 0.592485 kcal/mol; exp(-1 / 0.592485) = 0.184925.
# Equal factors: 1 / 1.184925 = 0.843936. Second state doubly degenerate: 1 / (1 + 0.369850) = 0.730007.
assert np.allclose(boltzmann([0, 1], [1, 1], 298.15), [0.843936, 0.156064], atol=2e-6)
assert np.allclose(boltzmann([5, 6], [1, 2], 298.15), [0.730007, 0.269993], atol=2e-6)


def shapes(smi, n=50):
    m = smiles_mol(smi)
    fr, perms, _ = frame(m)
    cids, e = conformers(m, n)
    X = [m.GetConformer(c).GetPositions() for c in cids]
    picks, _ = distinct_minima([x[fr] for x in X], e, perms)
    return m, fr, perms, [X[i] for i in picks], [shape_weight(X[i][fr], perms, achiral(m)) for i in picks]


# (mirror copies, sigma), lowest MMFF energy first. The weight copies/sigma must be the textbook number of labelled shapes:
# butane anti:gauche 1:2; pentane tt:tg:gg 1:4:2; cyclohexane chair (D3d) 1/6, twist-boat (D2, chiral) 2/4.
assert shapes("CCCC")[4] == [(1, 2), (2, 2)]
assert shapes("CCCCC")[4] == [(1, 2), (2, 1), (2, 2)]
assert shapes("C1CCCCC1")[4] == [(1, 6), (2, 4)]
assert [achiral(smiles_mol(s)) for s in ("CCCC", PAM3, "C[C@H](O)C(=O)O")] == [True, True, False]
m, *_ = shapes("CC(=O)[O-]")
site = frame(m)[2]
assert site[2] == site[3] and len(set(site)) == 4                # both O of a carboxylate are one site, the 3 H are one site

m, fr, perms, X, _ = shapes("CCCC")
runs = [dict(run=r, e=e, x=x) for r, e, x in (("a", -1.0, X[1]), ("b", -1.0 + 1e-5, X[1] * [1, 1, -1]), ("c", -1.001, X[0]))]
u = merge(runs, fr, perms)                                       # b = mirror image of a, 0.006 kcal/mol apart
assert [(x["run"], x["same"]) for x in u] == [("c", []), ("a", ["b"])], u
line = [(np.c_[[0, 1, 2, 3], [0, h, 0, h], [0, 0, 0, 0]], e, 1) for h, e in ((0, 0), (.3, 1), (3, 2), (6, 50))]
ids = np.arange(4), [[0, 1, 2, 3]]
assert choose(line, 2, "lowest", 6, *ids) == [0, 1] and choose(line, 2, "spread", 6, *ids) == [0, 2]   # 3 is outside the window

with tempfile.TemporaryDirectory() as root:
    cmd = [sys.executable, "-c", f"from esp_figure import ensemble; ensemble('FCCF', 'dfe', root={root!r})"]
    d = Path(root) / "dfe"
    p = subprocess.Popen(cmd, cwd=ROOT, stdout=subprocess.DEVNULL, start_new_session=True)
    while not (d / "c02").exists() and p.poll() is None:         # c02's folder appears when c01 is finished
        time.sleep(0.05)
    os.killpg(p.pid, signal.SIGKILL)
    p.wait()
    assert (d / "c01" / "method.txt").exists() and not (d / "c02" / "method.txt").exists() and not (d / "ensemble.txt").exists()
    before = {f: (f.stat().st_mtime_ns, f.read_bytes()) for f in [d / "conformers.xyz", d / "c01.xyz", *(d / "c01").iterdir()]}
    subprocess.run(cmd, cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    assert before == {f: (f.stat().st_mtime_ns, f.read_bytes()) for f in before}, "a finished conformer was touched"
    txt = (d / "ensemble.txt").read_text(encoding="utf-8")
    e = [float(re.search(r"SCF energy: (\S+)", (d / c / "method.txt").read_text(encoding="utf-8")).group(1)) for c in ("c01", "c02")]
    rows = {r.split()[0]: r.split() for r in txt.splitlines() if re.match(r"c\d\d ", r)}
    de = (e[1] - e[0]) * 627.5095                                # c01 gauche (2 mirror images), c02 anti
    w = 2 * np.exp(-np.array([0, 1]) * de / 0.592485) / [1, 2]
    w /= w.sum()
    assert [r[2] for r in (rows["c01"], rows["c02"])] == ["2", "1"], rows
    assert np.allclose([float(rows[c][4]) for c in ("c01", "c02")], w, atol=1e-3), (rows, w)
    assert abs(abs(float(rows["c01"][1]) - float(rows["c02"][1])) - abs(de)) < 0.006
    assert "ELECTRONIC ENERGIES" in txt and "not free energies" in txt and "mirror 2" in txt, txt
    v = [float(re.search(r"ESP range on surface: (\S+)", (d / c / "method.txt").read_text(encoding="utf-8")).group(1)) for c in ("c01", "c02")]
    assert abs(float(re.search(r"V_min: weighted mean (\S+)", txt).group(1)) - w @ v) < 2e-4
    assert re.search(r"^F1,F4 +min +1\.00", txt, re.M), txt      # equivalent atoms are one site
print(f"ok (dE anti - gauche {de:+.2f} kcal/mol single point, weights {w.round(3)})")
