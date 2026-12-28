"""Input: SMILES or .xyz -> coordinates, with the guards; bonds and H-bonds from coordinates."""
import re, sys
from pathlib import Path
import numpy as np

from .constants import CONFS, HB_CUT, PAM3, ELEMENTS, XYZ_ELEMENTS, HEAVY_BASIS


def read_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    rows = [l.split() for l in lines[2:2 + int(lines[0])]]
    return [r[0] for r in rows], np.array([r[1:4] for r in rows], float)


def xyz_origin(spec):
    """(run name, level of theory) if spec is the mol.xyz of a finished --opt run (method.txt next to it), else None.
    Lets an .xyz single point say where its geometry was optimised, and at which level."""
    p = Path(spec)
    log = p.parent / "method.txt"
    if p.name != "mol.xyz" or not log.exists():
        return None
    t = log.read_text(encoding="utf-8")
    m = re.search(r"level of theory: (.+?), density fitting", t)
    return (p.parent.name, m.group(1)) if m and "optimised geometry (geomeTRIC)" in t else None


def xyz_text(sym, xyz, comment):
    return f"{len(sym)}\n{comment}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz))


def hbond_pairs(m, xyz):
    """Intramolecular H-bonds as (H index, acceptor index): H on N/O within HB_CUT of an N/O more than
    3 bonds away (i.e. not its own amide O)."""
    from rdkit import Chem
    topo = Chem.GetDistanceMatrix(m)
    don = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "H" and a.GetNeighbors()[0].GetSymbol() in "NO"]
    acc = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in ("N", "O")]
    return [(h, a) for h in don for a in acc if topo[h, a] > 3 and np.linalg.norm(xyz[h] - xyz[a]) < HB_CUT]


def hbonds(m, xyz):
    return len(hbond_pairs(m, xyz))


def mol_from_xyz(sym, xyz):
    """Bond graph from coordinates (for H-bond topology when only mol.xyz is available)."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    m = Chem.MolFromXYZBlock(f"{len(sym)}\n\n" + "".join(f"{s} {x:.8f} {y:.8f} {z:.8f}\n" for s, (x, y, z) in zip(sym, xyz)))
    rdDetermineBonds.DetermineConnectivity(m)
    return m


def bond_list(sym, xyz, charge=0):
    """Covalent bonds as (i, j, order), order 1/2/3, from coordinates (RDKit DetermineBondOrders).
    If no valid bond-order assignment exists (e.g. a charged run), every bond comes back as single."""
    from rdkit.Chem import rdDetermineBonds
    m = mol_from_xyz(sym, xyz)
    try:
        rdDetermineBonds.DetermineBondOrders(m, charge=charge)
    except ValueError:
        pass
    return [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), max(1, int(b.GetBondTypeAsDouble()))) for b in m.GetBonds()]


def heavy_atoms(sym):
    """Elements with Z > 36 (sorted), which get HEAVY_BASIS + ECP. Exits if PySCF has no such basis or ECP for one."""
    from pyscf import gto
    from pyscf.data.elements import charge as Z
    heavy = sorted({s for s in sym if Z(s) > 36}, key=Z)
    for s in heavy:
        try:
            ok = gto.basis.load(HEAVY_BASIS.lower(), s) and gto.basis.load_ecp(HEAVY_BASIS.lower(), s)
        except Exception:
            ok = False
        if not ok:
            sys.exit(f"unsupported element {s}: PySCF has no {HEAVY_BASIS} basis + ECP for it")
    return heavy


def check_input(sym, charge, spin=0, xyz=False):
    """Refuse what the method can't do, before any compute: unsupported elements, open-shell (radical) molecules
    without an explicit spin, and spins that don't fit the electron count. xyz=True also allows Z > 36 (def2 + ECP)."""
    from pyscf.data.elements import charge as Z
    bad = sorted(set(sym) - ELEMENTS - ((XYZ_ELEMENTS | set(heavy_atoms(sym))) if xyz else set()))
    if bad:
        sys.exit(f"unsupported element(s) {', '.join(bad)}: MMFF94 + 6-31G(d) cover only {', '.join(sorted(ELEMENTS))}"
                 + (f"; {', '.join(sorted(XYZ_ELEMENTS))} (6-31G(d)) and elements with Z > 36 ({HEAVY_BASIS} + ECP)"
                    " need .xyz input" if not xyz and any(Z(s) > 30 for s in bad) else ""))
    n = sum(Z(s) for s in sym) - charge
    if spin == 0 and n % 2:
        sys.exit("odd number of electrons (radical / open-shell): give --spin (N_alpha - N_beta, e.g. 1 for a "
                 "doublet) to use UKS; or check the charge, or add the missing H")
    if spin < 0:
        sys.exit(f"--spin must be >= 0 (N_alpha - N_beta), got {spin}")
    if (n - spin) % 2 or spin > n:
        sys.exit(f"--spin {spin} does not fit {n} electrons (N_alpha - N_beta must have the parity of the electron count)")


def geometry(spec, charge, no_hbond=False, top=1, spin=0):
    """SMILES or .xyz -> symbols, coords (Å), charge, description, RDKit mol (None for .xyz).
    top > 1: coords is a list of the `top` lowest distinct MMFF conformers instead (for DFT re-ranking)."""
    if spec.endswith(".xyz"):
        if no_hbond or top > 1:
            sys.exit("--no-hbond and --rerank need SMILES input (they pick among conformers)")
        sym, xyz = read_xyz(spec)
        check_input(sym, charge, spin, xyz=True)
        src = xyz_origin(spec)
        return sym, xyz, charge, f"geometry read from {Path(spec).name}" + (
            f" (optimised at {src[1]} in run {src[0]})" if src else ""), None
    if spin:
        sys.exit("--spin needs .xyz input: MMFF94 has no radical atom types, so it can't build an open-shell geometry")
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.MolFromSmiles(spec)
    if m is None:
        sys.exit(f"bad SMILES: {spec}")
    check_input([a.GetSymbol() for a in Chem.AddHs(m).GetAtoms()], Chem.GetFormalCharge(m), spin)
    # Undefined stereo would make each conformer a random stereoisomer, so "lowest energy" compares different molecules.
    loose = [f"{'stereocentre at' if s.type.name.startswith('Atom') else 'double bond'} atom {s.centeredOn}"
             for s in Chem.FindPotentialStereo(m)
             if s.specified != Chem.StereoSpecified.Specified]
    if loose:
        sys.exit(f"unspecified stereo ({', '.join(loose)}): write @/@@ or /\\ into the SMILES, "
                 f"e.g. syndiotactic PAM3 {PAM3}")
    m = Chem.AddHs(m)
    # Conformer search: embed many, keep the lowest MMFF energy, so the figure isn't one random shape.
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=CONFS, randomSeed=7))
    if not cids:
        sys.exit("RDKit could not embed the molecule")
    energies = np.array([e for _, e in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)])
    ok = np.ones(len(cids), bool)
    if no_hbond:
        ok = np.array([hbonds(m, m.GetConformer(c).GetPositions()) == 0 for c in cids])
        if not ok.any():
            sys.exit(f"--no-hbond: all {len(cids)} conformers have an intramolecular H-bond (< {HB_CUT} Å)")
    best = int(np.argmin(np.where(ok, energies, np.inf)))
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    how = (f"lowest-energy of {ok.sum()}/{len(cids)} H-bond-free (no H···N/O < {HB_CUT} Å) conformers"
           if no_hbond else f"lowest-energy of {len(cids)} conformers")
    xyz = m.GetConformer(cids[best]).GetPositions()
    if top > 1:   # the `top` lowest *distinct* minima (MMFF lands many embeddings in the same one), lowest first
        heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
        P = [m.GetConformer(c).GetPositions()[heavy] for c in cids]
        P = [p - p.mean(0) for p in P]
        # Best-fit RMSD over rotations AND reflections (no det fix in Kabsch) AND heavy-atom graph automorphisms:
        # mirror-image conformers are the same shape when the molecule is achiral, incl. meso-like syndiotactic PAM3,
        # whose mirror image maps onto itself only after swapping the two chain ends.
        hm = Chem.RemoveHs(m)                  # keeps heavy-atom order, so its indices match P
        perms = [list(p) for p in hm.GetSubstructMatches(hm, uniquify=False, useChirality=False, maxMatches=1000)]
        fit = lambda a, b: np.sqrt(max(0.0, ((a ** 2).sum() + (b ** 2).sum() - 2 * np.linalg.svd(a.T @ b)[1].sum()) / len(a)))
        rmsd = lambda a, b: min(fit(a[p], b) for p in perms)
        picks = []
        for i in np.argsort(np.where(ok, energies, np.inf))[:ok.sum()]:
            if all(abs(energies[i] - energies[j]) > 0.1 or rmsd(P[i], P[j]) > 0.1 for j in picks):
                picks.append(i)
            if len(picks) == top:
                break
        xyz = [m.GetConformer(cids[i]).GetPositions() for i in picks]
        how = (f"of the {len(picks)} lowest distinct MMFF minima (heavy-atom RMSD or energy apart by > 0.1 Å / "
               f"0.1 kcal/mol) among {ok.sum()}/{len(cids)}{' H-bond-free' if no_hbond else ''} conformers")
    return (sym, xyz, Chem.GetFormalCharge(m),
            ("syndiotactic H-capped PAM trimer, " if spec == PAM3 else "") + f"{how}, RDKit ETKDG + MMFF94 (draft)", m)
