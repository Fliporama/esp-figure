"""--freq --ir --solvent water, checked by total energies only (no Hessian code, no dipole operator): water displaced
along each normal mode q, in a weak electric field F, with the same PCM. omega^2 = d2E/dq2 and d(mu)/dq = -d2E/dq dF
must give the frequencies (5 cm-1) and intensities (2 %) of method.txt; the gas-phase intensities must fail that, so
the check sees the solvent. This is the solute dipole's own derivative with the continuum following the vibration."""
import re, tempfile
import numpy as np
from pyscf import gto, dft
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import SOLVENTS, calc, read_xyz
from espfig.analyses import run_freq
from espfig.constants import IR_KM


def numbers(out):
    log = (out / "method.txt").read_text(encoding="utf-8")
    return [np.array([float(x) for x in re.search(re.escape(k) + r": (.+)", log).group(1).split(",")])
            for k in ("frequencies (cm-1)", "IR intensities (km/mol)")] + [log]


with tempfile.TemporaryDirectory() as root:
    out = calc("O", "w", root=root, opt=True, freq=True, ir=True, solvent="water")
    f, I, log = numbers(out)
    sym, xyz = read_xyz(out / "mol.xyz")
    gas = numbers(calc(str(out / "mol.xyz"), "gas", root=root, freq=True, ir=True))[1]
mol = gto.M(atom=list(zip(sym, map(tuple, xyz))), basis="6-31g*", verbose=0)


def scf(c, F=np.zeros(3)):
    m = mol.set_geom_(c, unit="Bohr", inplace=False)
    mf = dft.RKS(m).density_fit()
    mf.xc = "b3lyp"
    mf = mf.PCM()
    mf.with_solvent.method, mf.with_solvent.eps = "IEF-PCM", SOLVENTS["water"]
    mf.conv_tol = 1e-12
    h = mf.get_hcore() + np.einsum("x,xij->ij", F, m.intor("int1e_r"))   # electron (charge -1) in the field F
    mf.get_hcore = lambda *a: h
    mf.kernel()
    assert mf.converged
    return mf, mf.e_tot - m.atom_charges() @ c @ F


c0 = mol.atom_coords()
mf, e0 = scf(c0)
modes = run_freq(mol, mf, True, None, "", {})[2]
h, fs = 0.01, 2e-3   # step in q (bohr sqrt(amu)); field (a.u.)
k = np.array([(scf(c0 + h * L)[1] - 2 * e0 + scf(c0 - h * L)[1]) / h ** 2 for L in modes])
f_e = np.sqrt(k / 1822.888486) * 219474.6314
dmu = np.array([[-sum(s * t * scf(c0 + s * h * L, t * fs * x)[1] for s in (1, -1) for t in (1, -1)) / (4 * h * fs)
                 for x in np.eye(3)] for L in modes])
I_e = IR_KM * (dmu ** 2).sum(1)
print("PCM frequencies: method.txt", f, "energies only", f_e.round(1))
print("PCM intensities: method.txt", I, "energies only", I_e.round(2), "gas phase, same geometry", gas)
assert np.abs(f - f_e).max() < 5, (f, f_e)
assert np.abs(I / I_e - 1).max() < 0.02, (I, I_e)
assert np.abs(gas / I_e - 1).max() > 0.1, (gas, I_e)
assert "untested" not in log
print("ok")
