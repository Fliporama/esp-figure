"""UV-Vis (TD-DFT, --uvvis): the implementation against another program, the shipped level against better methods.

Contract: calc(..., uvvis=True) writes "excitation energies (eV): ..." and "oscillator strengths: ..." (ascending,
singlets) to method.txt, from run_uvvis(). The criteria below were fixed on 2026-12-28 before any number was computed.
A. Implementation, same method and basis: run_uvvis() switched to 6-311++G(3df,3pd), at the B3LYP geometry of that basis,
   gives the lowest four singlets of Gaussian 03 within 0.05 eV each. Reference: Tao, Tretiak & Zhu, arXiv:0711.4837,
   Tables V and VII (TD-B3LYP/6-311++G(3df,3pd), geometry optimised at the same level).
B. Oscillator strengths, exact identity: over all singlets, sum f/w^2 = static polarizability from finite-field SCF
   dipoles, within 1 % (HF molecule, 6-31+G(d)).
C. Level, B3LYP/6-31+G(d) as shipped at the QUEST CC3/aug-cc-pVTZ geometries: valence states within 0.5 eV of the QUEST
   best estimates (TBE/aug-cc-pVTZ; Loos et al., JCTC 14, 4360 (2018), arXiv:1807.02045; github.com/pfloos/QUESTDB_website):
   formaldehyde n->pi* 3.98, ethylene pi->pi* 7.91, formamide n->pi* 5.65 eV. 0.5 eV is about twice the published mean
   absolute error of TD-B3LYP/TZVP on Thiel's set (0.27 eV, quoted in arXiv:1912.13350).
Not covered: Rydberg states (B3LYP puts them too low), charge transfer, solvent, vibrational structure, band widths.
"""
import re, tempfile
from pathlib import Path
import numpy as np
from pyscf import gto, dft
from pyscf.geomopt.geometric_solver import optimize
from _util import Checks, esp_figure, need
import espfig.analyses as an

need("uvvis")
ok = Checks()
BIG = "6-311++G(3df,3pd)"
G03 = {"formaldehyde": [3.99, 6.53, 7.47, 7.61], "ethylene": [6.75, 7.34, 7.34, 7.48]}
QUEST = {   # name: (TBE, which state, geometry in Å)
    "formaldehyde": (3.98, "lowest", """C 0 0 -0.60298508
O 0 0 0.60539399
H 0 0.93467313 -1.18217476
H 0 -0.93467313 -1.18217476"""),
    "ethylene": (7.91, "strongest", """C 0 0.66690396 0
C 0 -0.66690396 0
H 0 1.22952195 0.92229064
H 0 -1.22952195 0.92229064
H 0 1.22952195 -0.92229064
H 0 -1.22952195 -0.92229064"""),
    "formamide": (5.65, "lowest", """C 0.00096902 0 0.41970790
O 1.20026470 0 0.23240841
N -0.93604058 0 -0.56208803
H -0.44521509 0 1.42281192
H -0.64165073 0 -1.52189729
H -1.91365033 0 -0.34413091""")}


def scf(mol, dm0=None, F=None):
    mf = dft.RKS(mol).density_fit()
    mf.xc = "b3lyp"
    if F is not None:   # electrons in a uniform field
        mf.conv_tol = 1e-12
        h = mf.get_hcore() + np.einsum("x,xij->ij", F, mol.intor("int1e_r"))
        mf.get_hcore = lambda *a: h
    mf.kernel(dm0)
    return mf


def parse(text):
    return [np.array([float(x) for x in re.search(k + r": (.+)", text).group(1).split(",")])
            for k in (r"excitation energies \(eV\)", "oscillator strengths")]


def run(geom, basis, n, root):
    """run_uvvis() itself on a geometry, in the given basis."""
    keep, an.UV_BASIS = an.UV_BASIS, basis
    mol = gto.M(atom=geom, basis="6-31g*", verbose=0)
    try:
        return mol, parse(an.run_uvvis(mol, scf, [mol.atom_symbol(i) for i in range(mol.natm)], 0, False, False, n, Path(root), {}))
    finally:
        an.UV_BASIS = keep


with tempfile.TemporaryDirectory() as root:
    for name, ref in G03.items():
        m = optimize(scf(gto.M(atom=QUEST[name][2], basis=BIG.lower(), verbose=0)))   # the reference's own geometry recipe
        geom = [(m.atom_symbol(i), tuple(r)) for i, r in enumerate(m.atom_coords(unit="Ang"))]
        e = run(geom, BIG, 10, root)[1][0][:4]
        ok(f"A {name}: = Gaussian 03 within 0.05 eV", np.abs(e - ref).max() <= 0.05, f"{e.round(3)} vs {ref}")

    mol, (e, f) = run("F 0 0 0; H 0 0 0.92", an.UV_BASIS, 10 ** 4, root)
    m = gto.M(atom="F 0 0 0; H 0 0 0.92", basis="6-31+g*", verbose=0)
    n, h = m.nelectron // 2, 1e-3
    a = sum(scf(m, F=s * h * x).dip_moment(unit="AU", verbose=0) @ x * s for x in np.eye(3) for s in (1, -1)) / (2 * h) / 3
    sos = (f / (e / esp_figure.H2EV) ** 2).sum()
    ok("B HF: all singlets found", len(e) == n * (m.nao - n), f"{len(e)} of {n * (m.nao - n)}")
    ok("B HF: sum f/w^2 = polarizability within 1 %", abs(sos / a - 1) <= 0.01, f"{sos:.4f} vs {a:.4f} a.u.")

    for name, (ref, which, geom) in QUEST.items():
        p = Path(root) / f"{name}.xyz"
        p.write_text(f"{len(geom.splitlines())}\n{name}\n{geom}\n")
        text = (esp_figure.calc(str(p), name, root=root, uvvis=True) / "method.txt").read_text(encoding="utf-8")
        e, f = parse(text)
        k = 0 if which == "lowest" else int(f.argmax())
        ok(f"C {name}: {which} state within 0.5 eV of the best estimate", abs(e[k] - ref) <= 0.5
           and (f[k] < 0.01 if which == "lowest" else f[k] > 0.1), f"{e[k]:.2f} eV (f {f[k]:.4f}) vs {ref}")
ok.finish()
