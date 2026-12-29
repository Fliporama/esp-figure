"""Input: SMILES, .xyz, .mol, .sdf or .cdxml -> coordinates, with the guards; bonds and H-bonds from coordinates."""
import os, re, sys, warnings
from pathlib import Path
import numpy as np

from .constants import CONFS, HB_CUT, PAM3, ELEMENTS, XYZ_ELEMENTS, HEAVY_BASIS


def read_text(path):
    if not os.path.isfile(path):
        sys.exit(f"no such file: {path}")
    return Path(path).read_text(encoding="utf-8-sig", errors="replace")   # BOM, Latin-1 comment lines: harmless


def read_xyz(path):
    """Symbols and coordinates (Å) of an .xyz file with one frame. Exits with one line if it is malformed: a short or
    shifted table would otherwise be computed as a different molecule. Element symbols in any case, or atomic numbers."""
    L = read_text(path).splitlines()
    try:
        n = int(L[0])
    except (IndexError, ValueError):
        sys.exit(f"{path}: line 1 must be the number of atoms (then a comment line, then one 'symbol x y z' line per atom)")
    rows = [l.split() for l in L[2:2 + max(n, 0)]]
    if n < 1 or len(rows) < n or not all(rows) or any(l.strip() for l in L[2 + n:]):
        sys.exit(f"{path}: line 1 says {n} atoms, the file has {sum(bool(l.strip()) for l in L[2:])} lines after the comment "
                 "line (wrong count, blank line between atoms, missing comment line, or more than one frame: keep one)")
    sym, xyz = [], []
    for k, r in enumerate(rows, 3):
        try:
            c = [float(v) for v in r[1:4]]
            # a number is an element only in 4 columns: Gaussian tables start "centre, atomic number, type, x, y, z"
            if len(c) < 3 or not np.isfinite(c).all() or (r[0].isdigit() and len(r) != 4):
                raise ValueError
        except ValueError:
            sys.exit(f"{path}: line {k} is not 'symbol x y z': {' '.join(r)[:80]}")
        if r[0].isdigit():
            from pyscf.data.elements import ELEMENTS as TABLE
            r[0] = TABLE[int(r[0])] if 0 < int(r[0]) < len(TABLE) else r[0]
        sym.append(r[0].capitalize())
        xyz.append(c)
    return sym, np.array(xyz)


def read_mol(path):
    """The one molecule of a .mol, .sdf or .cdxml file (RDKit, all H explicit if the file has them), and whether its coordinates
    are a 3D structure. False = a flat drawing: only its connectivity, charges and wedge/cis-trans stereo mean anything."""
    from rdkit import Chem
    text = read_text(path)
    cdx = Path(path).suffix.lower() == ".cdxml"   # ChemDraw: always a drawing
    try:
        if cdx:
            mols = list(Chem.MolsFromCDXML(text))
        else:
            s = Chem.SDMolSupplier()
            s.SetData(text, removeHs=False)
            mols = list(s) if text.strip() else []
    except RuntimeError:   # not XML at all
        mols = []
    if len(mols) != 1:
        sys.exit(f"{path}: RDKit finds {len(mols)} molecules in the file; give exactly one per run")
    m = mols[0]
    if m is None or not m.GetNumAtoms():
        sys.exit(f"{path}: RDKit cannot read it (damaged file, or an impossible valence such as N with 4 bonds and no + charge)")
    if cdx:
        return m, False
    missing = sum(a.GetTotalNumHs() for a in m.GetAtoms())   # H not drawn as atoms
    flat = np.ptp(m.GetConformer().GetPositions()[:, 2]) < 1e-3
    # A planar molecule (benzene) is flat too: believe the "3D" in columns 21-22 of line 2, unless H are missing.
    if flat and (missing or (text.splitlines() + ["", ""])[1][20:22].upper() != "3D"):
        return m, False
    if missing:
        sys.exit(f"{path}: 3D coordinates, but {missing} H atoms are missing; add them in the program that wrote the file")
    Chem.AssignStereochemistryFrom3D(m)
    return m, True


def read_input(spec, charge=None):
    """What the user gave, as (SMILES, None, charge) or (None, (symbols, coords Å, RDKit mol or None), charge). A 2D
    drawing becomes its SMILES. charge: the user's --charge or None; only .xyz files need it, elsewhere it must agree."""
    from rdkit import Chem
    ext = Path(spec).suffix.lower()
    if ext == ".xyz":
        return None, (*read_xyz(spec), None), charge or 0
    smi, given = spec, None
    if ext in (".mol", ".sdf", ".cdxml"):
        m, is3d = read_mol(spec)
        if is3d:
            given = [a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions(), m
        smi = None if is3d else Chem.MolToSmiles(Chem.RemoveHs(m))
    else:
        m = Chem.MolFromSmiles(spec)
        if m is None or not m.GetNumAtoms():
            sys.exit(f"bad SMILES: {spec!r} (input is a SMILES string or an .xyz, .mol, .sdf or .cdxml file)")
    q = Chem.GetFormalCharge(m)
    if charge not in (None, q):
        sys.exit(f"--charge {charge} contradicts the input, whose atoms carry a total charge of {q}; "
                 "write the charge into the SMILES or file, e.g. [NH4+]")
    return smi, given, q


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
    don = [a.GetIdx() for a in m.GetAtoms()
           if a.GetSymbol() == "H" and a.GetDegree() and a.GetNeighbors()[0].GetSymbol() in "NO"]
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


def atomic_number(s):
    """Z, or 0 for anything that is not an element (*, R, D, Bq, C1). PySCF's own charge() reads C1 as C and fails on *."""
    from pyscf.data.elements import ELEMENTS as TABLE
    return TABLE.index(s) if s in TABLE else 0


def no_basis(basis, sym, ecp=False):
    """Elements in sym (sorted by Z) for which PySCF has no such basis (or, with ecp, no such ECP)."""
    from pyscf import gto

    def ok(s):
        try:
            return bool(gto.basis.load(basis.lower(), s) and (not ecp or gto.basis.load_ecp(basis.lower(), s)))
        except Exception:   # PySCF raises different types for "no such basis file" and "element not in it"
            return False
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # its hint to install basis-set-exchange
        return [s for s in sorted(set(sym), key=atomic_number) if not ok(s)]


def no_radius(sym):
    """Elements in sym without a van der Waals radius in PySCF's PCM table (most transition metals): it assumes 2.0 Å."""
    from pyscf.data import radii
    return [s for s in sorted(set(sym), key=atomic_number) if radii.VDW[atomic_number(s)] == radii.VDW[0]]


def heavy_atoms(sym):
    """Elements with Z > 36 (sorted), which get HEAVY_BASIS + ECP. Exits if PySCF has no such basis or ECP for one."""
    heavy = sorted({s for s in sym if atomic_number(s) > 36}, key=atomic_number)
    miss = no_basis(HEAVY_BASIS, heavy, ecp=True)
    if miss:
        sys.exit(f"unsupported element {', '.join(miss)}: PySCF has no {HEAVY_BASIS} basis + ECP for it")
    return heavy


def check_input(sym, charge, spin=0, xyz=False):
    """Refuse what the method can't do, before any compute: unsupported elements, open-shell (radical) molecules
    without an explicit spin, and spins that don't fit the electron count. xyz=True (3D coordinates given) also allows
    Z > 36 (def2 + ECP)."""
    Z = atomic_number
    bad = sorted(set(sym) - ELEMENTS - ((XYZ_ELEMENTS | set(heavy_atoms(sym))) if xyz else set()))
    if bad:
        sys.exit(f"unsupported element(s) {', '.join(bad)}: MMFF94 + 6-31G(d) cover only {', '.join(sorted(ELEMENTS))}"
                 + (f"; {', '.join(sorted(XYZ_ELEMENTS))} (6-31G(d)) and elements with Z > 36 ({HEAVY_BASIS} + ECP)"
                    " need .xyz input" if not xyz and any(Z(s) > 30 for s in bad) else ""))
    n = sum(Z(s) for s in sym) - charge
    if n < 1:
        sys.exit(f"charge {charge} leaves {n} electrons; check the charge")
    if spin == 0 and n % 2:
        sys.exit("odd number of electrons (radical / open-shell): give --spin (N_alpha - N_beta, e.g. 1 for a "
                 "doublet) to use UKS; or check the charge, or add the missing H")
    if spin < 0:
        sys.exit(f"--spin must be >= 0 (N_alpha - N_beta), got {spin}")
    if (n - spin) % 2 or spin > n:
        sys.exit(f"--spin {spin} does not fit {n} electrons (N_alpha - N_beta must have the parity of the electron count)")


def smiles_mol(smi, spin=0):
    """SMILES -> RDKit mol with explicit H, after the guards (elements, electron count, one molecule, no radicals, stereo)."""
    from rdkit import Chem
    m = Chem.MolFromSmiles(smi)
    if m is None or not m.GetNumAtoms():
        sys.exit(f"bad SMILES: {smi!r}")
    check_input([a.GetSymbol() for a in Chem.AddHs(m).GetAtoms()], Chem.GetFormalCharge(m), spin)
    if len(Chem.GetMolFrags(m)) > 1:   # RDKit embeds the parts on top of each other (O.O: 0.00 Å) and MMFF ignores their contacts
        sys.exit(f"{smi} holds {len(Chem.GetMolFrags(m))} separate molecules or ions, and a SMILES does not say where they sit: "
                 "drop the counter-ion or solvent, or give the complex as .xyz")
    if sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()):   # even count, e.g. [CH2]: would silently run as a singlet
        sys.exit(f"{smi} has radical atoms: give the geometry as .xyz, with --spin (N_alpha - N_beta) if it is open-shell")
    # Undefined stereo would make each conformer a random stereoisomer, so "lowest energy" compares different molecules.
    # Files with 3D coordinates don't come here: they define the stereo themselves.
    loose = [f"{'stereocentre at' if s.type.name.startswith('Atom') else 'double bond'} atom {s.centeredOn}"
             for s in Chem.FindPotentialStereo(m)
             if s.specified != Chem.StereoSpecified.Specified]
    if loose:
        sys.exit(f"unspecified stereo ({', '.join(loose)}): write @/@@ or /\\ into the SMILES, "
                 f"e.g. syndiotactic PAM3 {PAM3}")
    return Chem.AddHs(m)


def conformers(m, n=CONFS):
    """Conformer search: embed n random shapes (added to m), relax each with MMFF94. Returns conformer ids and energies (kcal/mol)."""
    from rdkit.Chem import AllChem
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=7))
    if not cids:
        sys.exit("RDKit could not embed the molecule")
    return cids, np.array([e for _, e in AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)])


def fit_rmsd(a, b, perms, parity=0):
    """Best-fit RMSD (Å) of coordinates a onto b for each atom permutation. parity 0: rotations and reflections (no det fix
    in Kabsch), 1: rotations only, -1: reflections only."""
    a, b = a - a.mean(0), b - b.mean(0)
    u, s, vt = np.linalg.svd(np.einsum("pni,nj->pij", a[np.asarray(perms)], b))
    if parity:
        s[np.sign(np.linalg.det(u) * np.linalg.det(vt)) != parity, -1] *= -1
    return np.sqrt(np.maximum(0.0, (a ** 2).sum() + (b ** 2).sum() - 2 * s.sum(1)) / len(a))


def distinct_minima(P, energies, perms, top=None):
    """Indices of the (`top`) lowest distinct shapes, lowest first, and how many conformers landed in each: MMFF lands many
    embeddings in the same minimum. Distinct = energy (kcal/mol) or best-fit RMSD (Å) apart by > 0.1; mirror images and
    shapes that differ by a relabelling of equivalent atoms (perms) are the same."""
    picks, found = [], []
    for i in np.argsort(energies):
        same = next((k for k, j in enumerate(picks) if abs(energies[i] - energies[j]) <= 0.1
                     and fit_rmsd(P[i], P[j], perms).min() <= 0.1), None)
        if same is not None:
            found[same] += 1
        elif len(picks) == top:
            break
        else:
            picks.append(i)
            found.append(1)
    return picks, found


def geometry(spec, charge=None, no_hbond=False, top=1, spin=0):
    """SMILES or .xyz/.mol/.sdf/.cdxml file -> symbols, coords (Å), charge, description, RDKit mol (None for .xyz).
    top > 1: coords is a list of the `top` lowest distinct MMFF conformers instead (for DFT re-ranking)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    smi, given, charge = read_input(spec, charge)
    if given:
        sym, xyz, m = given
        if no_hbond or top > 1:
            sys.exit("--no-hbond and --rerank need SMILES input (they pick among conformers)")
        check_input(sym, charge, spin, xyz=True)
        d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2) + 9 * np.eye(len(xyz))
        i, j = np.unravel_index(d.argmin(), d.shape)
        if d[i, j] < 0.5:   # shortest real bond: H2, 0.74 Å
            sys.exit(f"{spec}: atoms {i + 1} ({sym[i]}) and {j + 1} ({sym[j]}) are {d[i, j]:.2f} Å apart: "
                     "duplicate atom, or coordinates not in Å")
        src = xyz_origin(spec)
        return sym, xyz, charge, f"geometry read from {Path(spec).name}" + (
            f" (optimised at {src[1]} in run {src[0]})" if src else ""), m
    if spin:
        sys.exit("--spin needs .xyz input (or a .mol or .sdf file with 3D coordinates): MMFF94 has no radical atom types, so it can't build an open-shell geometry")
    m = smiles_mol(smi, spin)
    # Conformer search: embed many, keep the lowest MMFF energy, so the figure isn't one random shape.
    cids, energies = conformers(m)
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
        # Heavy-atom graph automorphisms: mirror-image conformers are the same shape when the molecule is achiral, incl.
        # meso-like syndiotactic PAM3, whose mirror image maps onto itself only after swapping the two chain ends.
        hm = Chem.RemoveHs(m)                  # keeps heavy-atom order, so its indices match the coordinates
        perms = hm.GetSubstructMatches(hm, uniquify=False, useChirality=False, maxMatches=1000)
        keep = np.flatnonzero(ok)
        picks = [keep[k] for k in distinct_minima([m.GetConformer(cids[c]).GetPositions()[heavy] for c in keep],
                                                  energies[keep], perms, top)[0]]
        xyz = [m.GetConformer(cids[i]).GetPositions() for i in picks]
        how = (f"of the {len(picks)} lowest distinct MMFF minima (heavy-atom RMSD or energy apart by > 0.1 Å / "
               f"0.1 kcal/mol) among {ok.sum()}/{len(cids)}{' H-bond-free' if no_hbond else ''} conformers")
    ff = "RDKit ETKDG + MMFF94 (draft)"
    if not AllChem.MMFFHasAllMoleculeParams(m):   # e.g. HCl, CO, O3, SF6: RDKit leaves the raw embedding, all energies -1
        ff = "raw RDKit ETKDG embedding, MMFF94 has no parameters for it: rough bond lengths and no conformer ranking, use --opt"
        print(f"WARNING: {smi}: {ff}", file=sys.stderr)
        how = how.replace("lowest-energy of", "one of")
    if any(a.GetIsotope() for a in m.GetAtoms()):
        how += "; isotope labels ignored (natural-abundance masses, also in --freq)"
    if smi != spec:
        how = f"2D drawing {Path(spec).name} read as {smi} (its flat coordinates discarded), {how}"
    return (sym, xyz, charge,
            ("syndiotactic H-capped PAM trimer, " if smi == PAM3 else "") + f"{how}, {ff}", m)
