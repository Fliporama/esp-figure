"""esp_at() (block integrals, BLAS) equals the ESP computed one point at a time from <mu|1/|r - p||nu>, at random points
from close to a nucleus to far away; HI + H2O, so one atom has an ECP and must enter with its effective charge.
Also: more points than one block, and the free-RAM guess behind the PySCF memory limit."""
import sys
import numpy as np
from pyscf import gto, scf
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from espfig.surface import esp_at
from espfig.calc import free_memory

mol = gto.M(atom="I 0 0 0; H 0 0 1.61; O 4 0 0; H 4.6 0.75 0; H 4.6 -0.75 0", verbose=0,
            basis={"I": "def2-svp", "default": "6-31g*"}, ecp={"I": "def2-svp"})
dm = scf.hf.get_init_guess(mol)
rng = np.random.default_rng(0)
u = rng.normal(size=(60, 3))
pts = mol.atom_coords()[rng.integers(0, mol.natm, 60)] + u / np.linalg.norm(u, axis=1)[:, None] * rng.uniform(0.3, 15, 60)[:, None]
ref = []
for p in pts:
    with mol.with_rinv_origin(p):
        ref.append(sum(z / np.linalg.norm(p - R) for z, R in zip([25, 1, 8, 1, 1], mol.atom_coords()))   # I: 53 - 28 core e
                   - (mol.intor("int1e_rinv") * dm).sum())
d = abs(esp_at(mol, dm, pts) - ref).max()
assert d < 1e-9, d
many = np.tile(pts, (60, 1))   # 3600 points: several blocks
assert abs(esp_at(mol, dm, many) - np.tile(ref, 60)).max() < 1e-9
assert free_memory() > 100 or not sys.platform.startswith("linux"), free_memory()
print(f"ok (max difference {d:.1e} a.u.; free RAM {free_memory()} MB)")
