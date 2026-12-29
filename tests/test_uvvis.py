"""--uvvis (accuracy: tests/sanity/uvvis.py). Formaldehyde, B3LYP/6-31+G(d) TD-DFT at the 6-31G(d) geometry:
S1 is the n->pi* state near 4 eV and dark by symmetry (f < 1e-3); the energies match a direct PySCF TDDFT in
6-31+G(d) (so the basis switch really happens); the spectrum peak height of an isolated band is
1.3062974e8 * f / sigma (sigma = 1/e half-width in cm-1, from FWHM 0.3 eV); uvvis.png renders; --uvvis with
--solvent / --spin is refused."""
import re, tempfile
from pathlib import Path
import numpy as np
from pyscf import gto, dft
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import calc, render, read_xyz, run_uvvis
from espfig.analyses import uv_window_warning

# the failure this rule is for: PAM3, 10 states (runs/pam3_uvvis, 2026-11-16), and the same run cut at any smaller N
E3 = np.array([5.4477, 5.5167, 5.5918, 5.8880, 6.0708, 6.0827, 6.2341, 6.2968, 6.3785, 6.4172])
F3 = np.array([0.0014, 0.0013, 0.0013, 0.0022, 0.0008, 0.0033, 0.0002, 0.0073, 0.0136, 0.0047])
assert all(uv_window_warning(E3[:n], F3[:n]) for n in range(1, 11))
assert not uv_window_warning(np.r_[E3, 7.0], np.r_[F3, 0.001])   # a band well below the top state is left alone

with tempfile.TemporaryDirectory() as root:
    # triplet instability: H2 pulled apart is a diradical, so closed-shell TD-DFT must be called unreliable
    def scf(mol, dm0=None):
        mf = dft.RKS(mol).density_fit()
        mf.xc = "b3lyp"
        mf.kernel(dm0)
        return mf
    for d, bad in ((0.74, False), (2.5, True)):
        t = run_uvvis(gto.M(atom=f"H 0 0 0; H 0 0 {d}", basis="6-31g*", verbose=0), scf, ["H", "H"], 0, False, False, 10, Path(root), {})
        assert ("triplet instability" in t) == bad and "strongest band" not in t, t   # H2 has 3 singlets here: all computed
    for kw in ({"uvvis_states": 5}, {"uvvis": True, "uvvis_states": 0}):
        try:
            calc("C=O", "bad", root=root, **kw)
            raise AssertionError(f"accepted {kw}")
        except SystemExit as ex:
            assert "--uvvis-states" in str(ex), ex

    # formamide, too few states: the strongest band so far is at the top of the window -> warned; asking for more recomputes
    few = calc("NC=O", "few", root=root, uvvis=True, uvvis_states=3)
    log = (few / "method.txt").read_text(encoding="utf-8")
    assert ", 3 lowest singlet states" in log and "WARNING: the strongest band" in log, log
    render("few", style="rwb", root=root)
    assert "UV-Vis spectrum (3 states" in (few / "caption.txt").read_text(encoding="utf-8")
    stamp = (few / "method.txt").stat().st_mtime_ns
    calc("NC=O", "few", root=root, uvvis=True, uvvis_states=3)
    assert (few / "method.txt").stat().st_mtime_ns == stamp           # same number: cached
    calc("NC=O", "few", root=root, uvvis=True, uvvis_states=4)
    assert ", 4 lowest singlet states" in (few / "method.txt").read_text(encoding="utf-8")
    out = calc("C=O", "f", root=root, opt=True, uvvis=True)
    log = (out / "method.txt").read_text(encoding="utf-8")
    E = [float(x) for x in re.search(r"excitation energies \(eV\): (.+)", log).group(1).split(",")]
    f = [float(x) for x in re.search(r"oscillator strengths: (.+)", log).group(1).split(",")]
    assert len(E) == len(f) == 10 and 3.6 < E[0] < 4.3 and f[0] < 1e-3, (E, f)
    assert "6-31+G(d)" in log and "FWHM 0.3 eV" in log and "checked only on valence states" in log

    sym, xyz = read_xyz(out / "mol.xyz")
    mf = dft.RKS(gto.M(atom=list(zip(sym, map(tuple, xyz))), basis="6-31+g*", verbose=0)).density_fit()
    mf.xc = "b3lyp"
    mf.kernel()
    td = mf.TDDFT()
    td.nstates = 10
    td.kernel()
    assert np.allclose(td.e * 27.211386, E, atol=2e-3), (td.e * 27.211386, E)

    e, nm, eps = np.loadtxt(out / "uvvis.csv", delimiter=",", skiprows=1, unpack=True)
    k = int(np.argmax(f))
    sigma = 0.3 / (2 * np.sqrt(np.log(2))) * 8065.544        # cm-1
    peak = np.interp(E[k], e, eps)
    others = sum(1.3062974e8 * b / sigma * np.exp(-((a - E[k]) * 8065.544 / sigma) ** 2) for a, b in zip(E, f) if a != E[k])
    assert abs(peak - 1.3062974e8 * f[k] / sigma - others) < 0.01 * peak, (peak, f[k])
    assert np.allclose(nm, 1239.84193 / e, rtol=0, atol=0.01)   # csv rounds nm to 0.01
    # independent of the 1.3062974e8 constant: f = 4.32e-9 * integral of epsilon over wavenumber (all bands inside the grid)
    area = np.trapezoid(eps, e * 8065.544)
    assert abs(4.319e-9 * area / sum(f) - 1) < 0.01, (4.319e-9 * area, sum(f))
    render("f", style="rwb", root=root)
    assert (out / "uvvis.png").exists()

    ch3i = Path(root) / "ch3i.xyz"
    ch3i.write_text("5\nCH3I\nC 0 0 0\nI 0 0 2.14\nH 1.03 0 -0.36\nH -0.51 0.89 -0.36\nH -0.51 -0.89 -0.36\n")
    for spec, kw in (("C=O", {"solvent": "water"}), (str(ch3i), {"spin": 1}), (str(ch3i), {})):
        try:
            calc(spec, "bad", root=root, uvvis=True, **kw)
            raise AssertionError(f"accepted {kw}")
        except SystemExit as ex:
            assert "--uvvis" in str(ex), ex
print("ok", E, f)
