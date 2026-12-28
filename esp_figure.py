#!/usr/bin/env python3
"""ESP figures in two stages: `calc` does the chemistry once, `render` makes PNGs in seconds.

  python esp_figure.py calc "C[C@@H](C(N)=O)C[C@H](C(N)=O)C[C@H](C)C(N)=O" --name pam3 [--charge 0] [--opt] [--d3] [--solvent water] [--rerank 5] [--orbitals] [--charges mk|chelpg] [--nci] [--fukui] [--force]
  (SMILES must specify all stereo; that one is the syndiotactic PAM trimer, esp_figure.PAM3)
  python esp_figure.py render pam3 [--style rwb|rainbow|both] [--limit 0.06] [--view=x,y,z] [--extrema [all]] [--hbonds]

Results live in runs/<name>/: mol.xyz, dens.cube, surf.vtk (with ESP), method.txt,
and after render: ball.png, <style>_esp.png, caption.txt (+ homo/lumo .cube/.png with --orbitals).
"""
import argparse, os, re, sys, time
from pathlib import Path
import numpy as np

B2A = 0.529177   # bohr -> Å
ISO = 0.001      # density isovalue for the surface, a.u.
GRID = 100       # density grid points per axis
# ponytail: fixed point count, so spacing grows with molecule size; raise GRID if big molecules look faceted
MARGIN = 6.0     # bohr of empty space around the molecule; less -> holes near the O atoms
LIMITS = {"rainbow": 0.06, "rwb": 0.03}
EXT_R = 0.5      # Å; render --extrema all: a local ESP extremum beats every surface vertex within this radius
EXT_COLORS = {"min": "#00bcd4", "max": "#e6b800"}   # local extrema balls, as in Multiwfn/VMD pictures
# Caption sentence with --solvent. Adding the continuum's own charges nearly cancels the solvent shift of the
# extrema (espmap, chlorobenzene: -3.60 -> +0.05 kcal/mol), so a reader must know which quantity is shown.
SOLV_NOTE = (" The ESP is that of the solute polarised by the implicit solvent; the solvent's own surface charges are "
             "not included (the convention of Gaussian cubegen and Multiwfn).")
H2EV = 27.211386 # Hartree -> eV
OPT_CONV = {  # geomeTRIC rules, recorded in method.txt
    "gau": "gau (geomeTRIC default, Gaussian-like: energy 1e-6 Eh, gradient rms/max 3e-4/4.5e-4, displacement rms/max 1.2e-3/1.8e-3, all five)",
    "qchem": "qchem (geomeTRIC qccnv: RMS gradient 3e-4 AND either energy change 1e-6 Eh or RMS displacement 1.2e-3; max criteria not used)",
}
FREQ_NOISE = 50  # cm-1; imaginary modes smaller than this are reported as likely noise (soft torsions)
# --ir (user, 2026-11-15): scale 0.960 (NIST CCCBDB, B3LYP/6-31G*) on the plotted spectrum only; Lorentzian FWHM 10 cm-1
IR_SCALE, IR_FWHM, IR_STEP = 0.960, 10.0, 1e-3   # IR_STEP: finite-difference step for the dipole derivatives (bohr)
IR_KM = 974.88   # (e/sqrt(amu))^2 -> km/mol
ORB_ISO = 0.02   # orbital isovalue (a.u.) for the HOMO/LUMO pictures, a common GaussView-like choice
ORB_COLORS = ("#2e8b57", "#8e44ad")   # +/- phase: green/purple, so no one reads them as ESP red/blue
ORB_OPACITY = 0.3   # lower than the ESP surface (0.7): lobes in front must not tint the atoms' element colours
CONFS = 50       # conformers tried in the MMFF conformer search (SMILES input only)
HB_CUT = 2.5     # Å; H···N/O closer than this (and >3 bonds apart) counts as an intramolecular H-bond
LEVEL = "B3LYP/6-31G(d)"
# --ref-level: analysis single point at the level checked against Gaussian 16 + Multiwfn on acrylic acid (2026-11-16:
# ESP at their surface vertices MAE 0.03 kcal/mol). PySCF has no 6-311+G(d,p) for Br.
REF_BASIS = "6-311+G(d,p)"
# ESP-fitted charges (--charges): Merz-Singh-Kollman radii (Å) on 4 shells, and Breneman-Wiberg CHelpG radii (Å) on a grid
MK_RADII = {"H": 1.20, "C": 1.50, "N": 1.50, "O": 1.40, "F": 1.35, "P": 1.80, "S": 1.75, "Cl": 1.70}
MK_SHELLS, MK_DENSITY = (1.4, 1.6, 1.8, 2.0), 5          # radius multiples; points per Å²
CHELPG_RADII = {"H": 1.45, "C": 1.50, "N": 1.70, "O": 1.70}   # other elements 2.0
CHELPG_STEP, CHELPG_SHELL = 0.3, 2.8                       # Å grid spacing; Å beyond the radius spheres
NCI_S, NCI_RHO, NCI_LIM = 0.5, 0.05, 0.04   # --nci picture: RDG isovalue, density cutoff, sign(lambda2) rho colour limit (a.u.)
# --igm: IGMH by Multiwfn (installed by hand, docs/multiwfn-nci-check.md); grid all atoms + 3 bohr at 0.2 bohr;
# igm.png isosurface delta-g_inter = 0.005 a.u. (Multiwfn's usual IGMH value), coloured like nci.png
# --uvvis (user, 2026-11-15): TD-DFT, 10 singlet states, in 6-31+G(d) (ground state redone there; diffuse functions for
# Rydberg-like states); Gaussian broadening FWHM 0.3 eV; epsilon from Gaussian's formula 1.3062974e8 * f / sigma(cm-1)
UV_BASIS, UV_STATES, UV_FWHM = "6-31+G(d)", 10, 0.3
EV2CM = 8065.544   # eV -> cm-1
# Multiwfn_noGUI executable for --igm: environment variable MULTIWFN (a path or a glob; the newest match is used)
MULTIWFN = os.environ.get("MULTIWFN", "/root/multiwfn/*/Multiwfn_noGUI")
IGM_EXT, IGM_STEP, IGM_ISO = 3.0, 0.2, 0.005
SOLVENTS = {"water": 78.3553}   # dielectric constants for --solvent (PySCF/Gaussian value for water)
# H-capped PAM trimer, syndiotactic (adjacent CONH2 alternate sides of the zigzag backbone; checked by tests/sanity/stereo.py).
# Free-radical PAM is atactic; syndiotactic is the model choice (user decision 2026-11-11).
PAM3 = "C[C@@H](C(N)=O)C[C@H](C(N)=O)C[C@H](C)C(N)=O"
# Elements with both MMFF94 parameters and a 6-31G(d) basis in PySCF (no I: 6-31G(d) stops before it)
ELEMENTS = {"H", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br"}
# .xyz input only (no MMFF94 types): 4p elements that PySCF's 6-31G(d) still covers, kept at 6-31G(d) (no ECP)
XYZ_ELEMENTS = {"Ga", "Ge", "As", "Se", "Kr"}
# .xyz input only (no MMFF): Z > 36 atoms get this basis + its ECP, every other atom keeps 6-31G(d) (user, 2026-11-13)
HEAVY_BASIS = "def2-SVP"
# Jmol-style colours; unknown elements fall back to pink (#ff69b4) so they stand out
COLORS = {"H": "#f2f2f2", "C": "#7f7f7f", "N": "#1f3fff", "O": "#ff1f1f", "S": "#e6c619", "Cl": "#1fd01f",
          "F": "#90e050", "P": "#ff8000", "Si": "#f0c8a0", "Br": "#a62929", "I": "#940094", "B": "#ffb5b5",
          "Li": "#cc80ff", "Na": "#ab5cf2", "K": "#8f40d4", "Mg": "#8aff00", "Ca": "#3dff00", "Al": "#bfa6a6",
          "Fe": "#e06633", "Cu": "#c88033", "Zn": "#7d80b0", "Se": "#ffa100"}


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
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


def read_cube(path):
    """Gaussian cube (bohr) -> PyVista grid (Å) with point data 'rho'."""
    import pyvista as pv
    L = Path(path).read_text().split("\n")
    n, *o = L[2].split()
    ax = [L[3 + i].split() for i in range(3)]
    shape = [int(a[0]) for a in ax]
    step = np.array([a[1:4] for a in ax], float)
    data = np.array(" ".join(L[6 + abs(int(n)):]).split(), float).reshape(shape)
    g = pv.ImageData(dimensions=shape, spacing=np.diag(step) * B2A, origin=np.array(o[:3], float) * B2A)
    g.point_data["rho"] = data.ravel(order="F")
    return g


def fukui_scf(scf, mol, dm0):
    """N+-1 UKS for Fukui: start from the neutral density (half per spin), then a level shift, then second-order SCF,
    each continuing from the last density. The default atomic guess failed for the PAM3 cation in PCM (2026-11-15)."""
    f = scf(mol, dm0)
    if f.converged:
        return f, "neutral-density start"
    f = scf(mol, f.make_rdm1(), level_shift=0.3)
    if f.converged:
        return f, "neutral-density start, level shift 0.3"
    return scf(mol, f.make_rdm1(), second_order=True), "neutral-density start, level shift 0.3, second-order SCF"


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


def stick_offsets(xyz, bonds, i, j, order, view):
    """Sideways shifts (Å) of the sticks for one bond: one stick for single, two for double, three for triple.
    Multiple sticks lie in the plane of a neighbouring atom (e.g. the amide plane for C=O),
    or perpendicular to the view direction when there is no usable neighbour."""
    if order == 1:
        return [np.zeros(3)]
    d = (xyz[j] - xyz[i]) / np.linalg.norm(xyz[j] - xyz[i])
    nbr = [(a, b) for a, b, _ in bonds for a, b in ((a, b), (b, a)) if a in (i, j) and b not in (i, j)]
    for a, b in nbr + [(None, None)]:
        v = xyz[b] - xyz[a] if a is not None else np.cross(d, view)
        v = v - (v @ d) * d
        if np.linalg.norm(v) > 0.1:
            break
    else:
        v = np.cross(d, [1.0, 0, 0]) if abs(d[0]) < 0.9 else np.cross(d, [0, 1.0, 0])
    v /= np.linalg.norm(v)
    return [k * 0.11 * v for k in ((-1, 1) if order == 2 else (-1.4, 0, 1.4))]


def esp_extrema(surf, sym, xyz):
    """Most negative and most positive ESP on the surface, with the nearest atom (e.g. 'O12', 1-based)."""
    out = []
    for kind, i in (("min", int(surf["esp"].argmin())), ("max", int(surf["esp"].argmax()))):
        p = surf.points[i]
        k = int(np.linalg.norm(xyz - p, axis=1).argmin())
        out.append({"kind": kind, "value": float(surf["esp"][i]), "point": p, "atom": f"{sym[k]}{k + 1}"})
    return out


def esp_local_extrema(surf, sym, xyz, r=EXT_R):
    """All local ESP minima/maxima on the surface, like Multiwfn's surface analysis: a vertex lower (higher) than every
    vertex within r Å of it. The radius, not the mesh's one-ring, decides, so small ripples between neighbouring
    vertices don't count. Sorted minima first, most negative first, then maxima, most positive first."""
    from scipy.spatial import cKDTree
    p, v = np.asarray(surf.points), np.asarray(surf["esp"])
    rank = np.empty(len(v), int)
    rank[np.argsort(v, kind="stable")] = np.arange(len(v))   # ties broken by index: two equal vertices can't both win
    out = []
    for i, nb in enumerate(cKDTree(p).query_ball_point(p, r)):
        kind = "min" if rank[i] == rank[nb].min() else "max" if rank[i] == rank[nb].max() else None
        if kind:
            k = int(np.linalg.norm(xyz - p[i], axis=1).argmin())
            out.append({"kind": kind, "value": float(v[i]), "point": p[i], "atom": f"{sym[k]}{k + 1}"})
    return sorted(out, key=lambda e: (e["kind"] == "max", e["value"] * (1 if e["kind"] == "min" else -1)))


def esp_at(mol, dm, pts):
    """ESP (a.u.) of nuclei + electrons at points (bohr). Nuclear charges are mol.atom_charges() (effective with an ECP)."""
    from pyscf import gto, df
    V = np.zeros(len(pts))
    for i in range(0, len(pts), 1500):   # chunked to limit memory
        p = pts[i:i + 1500]
        V[i:i + 1500] = -np.einsum("ijp,ij->p", df.incore.aux_e2(mol, gto.fakemol_for_charges(p)), dm)  # electrons
    for zc, R in zip(mol.atom_charges(), mol.atom_coords()):
        V += zc / np.linalg.norm(pts - R, axis=1)                                                      # nuclei
    return V


def fit_points(scheme, sym, xyz):
    """ESP fit points (Å) for MK or CHelpG, and the radii text for method.txt."""
    radii, other = (MK_RADII, None) if scheme == "mk" else (CHELPG_RADII, 2.0)
    miss = sorted(set(sym) - set(radii))
    r = np.array([radii.get(s, 2.0) for s in sym])
    # ponytail: MK has no published radius for e.g. Si/Br here; 2.0 Å is assumed and named in method.txt
    note = ", ".join(f"{s} {radii[s]:.2f}" for s in radii if s in sym) + " Å" + (
        f"; {', '.join(miss)} {other or 2.0:.2f} Å ({'CHelpG default' if other else 'assumed, not in the MK table'})" if miss else "")

    def gap(p, k=1.0):   # distance from p to the nearest atom's scaled radius sphere (negative = inside)
        g = np.full(len(p), np.inf)
        for c, ri in zip(xyz, r):
            g = np.minimum(g, np.linalg.norm(p - c, axis=1) - k * ri)
        return g
    if scheme == "mk":   # 4 shells, 5 points per Å² (Fibonacci sphere), points inside another atom's shell dropped
        pts = []
        for k in MK_SHELLS:
            for c, ri in zip(xyz, r):
                n = max(int(MK_DENSITY * 4 * np.pi * (k * ri) ** 2), 1)
                t = np.arange(n) + 0.5
                phi, th = np.arccos(1 - 2 * t / n), np.pi * (1 + 5 ** 0.5) * t
                s = c + k * ri * np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
                pts.append(s[gap(s, k) > -1e-6])
        return np.vstack(pts), note
    # grid centred on the box middle, so a mirror-symmetric molecule gets a mirror-symmetric point set
    c = (xyz.min(0) + xyz.max(0)) / 2
    half = np.ceil(((xyz.max(0) - xyz.min(0)) / 2 + r.max() + CHELPG_SHELL) / CHELPG_STEP)
    g = c + CHELPG_STEP * np.stack(np.meshgrid(*(np.arange(-h, h + 1) for h in half), indexing="ij"), -1).reshape(-1, 3)
    d = gap(g)
    return g[(d > 0) & (d <= CHELPG_SHELL)], note


def fit_charges(pts, V, xyz, total):
    """Least-squares atomic charges reproducing V at pts (Å), sum constrained to total (Lagrange multiplier).
    Returns charges and the relative RMS error sqrt(sum (V_fit - V)^2 / sum V^2)."""
    A = B2A / np.linalg.norm(pts[:, None] - xyz[None], axis=2)   # 1/r in bohr^-1
    n = len(xyz)
    M = np.zeros((n + 1, n + 1))
    M[:n, :n], M[:n, n], M[n, :n] = A.T @ A, 1, 1
    q = np.linalg.solve(M, np.r_[A.T @ V, total])[:n]
    return q, float(np.sqrt(((A @ q - V) ** 2).sum() / (V ** 2).sum()))


def igm_fragments(frags, sym, xyz):
    """--igm fragments as lists of 1-based atom indices: given ("1-3;4-6" or [[1, 2, 3], [4, 5, 6]]) or, if None, the
    covalently bonded molecules. Exits with a message unless there are >= 2 disjoint fragments of valid atoms."""
    if frags is None:
        from rdkit import Chem
        frags = [[i + 1 for i in f] for f in Chem.GetMolFrags(mol_from_xyz(sym, xyz))]
        if len(frags) < 2:
            sys.exit("--igm: only one molecule here; give the fragments with --igm-frags, e.g. \"1-3;4-6\" (1-based, mol.xyz order)")
    elif isinstance(frags, str):
        try:
            frags = [[k for part in f.split(",") for k in range(int(part.split("-")[0]), int(part.split("-")[-1]) + 1)]
                     for f in frags.split(";")]
        except ValueError:
            sys.exit(f'--igm-frags: cannot read "{frags}"; expected e.g. "1-3;4-6" or "1,2,5;3-4,6"')
    flat = [k for f in frags for k in f]
    if (len(frags) < 2 or not all(frags) or len(flat) != len(set(flat))
            or not all(1 <= k <= len(sym) for k in flat)):
        sys.exit(f"--igm-frags: need >= 2 disjoint, non-empty fragments of atoms 1..{len(sym)}, got {frags}")
    return [list(map(int, f)) for f in frags]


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


def calc(spec, name, charge=0, opt=False, force=False, no_hbond=False, root="runs", d3=False, solvent=None, rerank=0,
         orbitals=False, opt_conv="gau", freq=False, spin=0, charges=None, nci=False, fukui=False, nci_step=None, ir=False, igm=False, igm_frags=None, uvvis=False, ref_level=False):
    if uvvis and (solvent or spin):   # ponytail: TD-DFT with PCM and UKS TD-DFT are untested; refused for now
        sys.exit("--uvvis is not supported yet with --solvent or --spin")
    import glob
    if igm_frags is not None and not igm:
        sys.exit("--igm-frags needs --igm")
    if igm and not glob.glob(MULTIWFN):
        sys.exit(f"--igm needs Multiwfn (noGUI) at {MULTIWFN}; install it by hand (docs/multiwfn-nci-check.md) "
                 "and/or set the MULTIWFN environment variable to the Multiwfn_noGUI executable")
    if ir and not freq:
        sys.exit("--ir needs --freq (intensities are projected on its normal modes)")
    if charges not in (None, "mk", "chelpg"):
        sys.exit(f"--charges must be mk or chelpg, got {charges}")
    if fukui and spin:   # ponytail: N+-1 of a radical would be singlet or triplet; not decided, so refused
        sys.exit("--fukui needs a closed-shell molecule (--spin 0): N+1 and N-1 are then doublets")
    out = Path(root) / name
    log = out / "method.txt"
    level = "B3LYP-D3(BJ)/6-31G(d)" if d3 else LEVEL
    heavy = heavy_atoms(read_xyz(spec)[0]) if spec.endswith(".xyz") else []   # SMILES with Z > 36: refused in geometry()
    if heavy:
        level += f" + {HEAVY_BASIS}/ECP ({', '.join(heavy)})"
    if heavy and uvvis:   # ponytail: 6-31+G(d) next to def2/ECP untested
        sys.exit(f"--uvvis is not supported yet with {HEAVY_BASIS}/ECP atoms ({', '.join(heavy)})")
    if heavy and (nci or freq or igm):   # ponytail: ECP removes core density (fake RDG/IGM lobes); ECP Hessian untested
        sys.exit(f"--nci, --igm and --freq are not supported yet with {HEAVY_BASIS}/ECP atoms ({', '.join(heavy)})")
    if spin:   # multiplicity in the level string: caption, run cache and restart tag all tell spin states apart
        level = f"U{level} ({ {1: 'doublet', 2: 'triplet', 3: 'quartet'}.get(spin, f'multiplicity {spin + 1}') })"
    if ref_level and (heavy or spin):   # ponytail: ECP next to 6-311+G(d,p) and UKS + SMD untested
        sys.exit("--ref-level is not supported yet with --spin or heavy (ECP) atoms")
    if spin and (orbitals or freq or igm):   # ponytail: HOMO/LUMO indexing, UKS Hessian, UKS molden -> Multiwfn untested
        sys.exit("--spin with --orbitals, --freq or --igm is not supported yet")
    rerank = rerank if rerank > 1 else 0       # 0 and 1 both mean: take the lowest-MMFF conformer
    if solvent:
        if solvent not in SOLVENTS:
            sys.exit(f"unknown solvent {solvent}; supported: {', '.join(SOLVENTS)}")
        level += f" + IEF-PCM({solvent}, eps {SOLVENTS[solvent]})"
    if log.exists() and not force:
        text = log.read_text(encoding="utf-8")
        first = text.splitlines()[0]
        if first != f"input: {spec}":
            sys.exit(f"{out} holds a different molecule ({first}). Use another --name, or --force.")
        if f"level of theory: {level}," not in text:
            sys.exit(f"{out} was computed at a different level of theory (not {level}). Use another --name, or --force.")
        if ("\nanalysis level: " in text) != ref_level:
            sys.exit(f"{out} was computed with a different --ref-level setting. Use another --name, or --force.")
        if (f"--rerank {rerank})" not in text) if rerank else ("DFT re-ranking energies" in text):
            sys.exit(f"{out} was computed with a different --rerank setting. Use another --name, or --force.")
        # a recompute (for --orbitals/--freq) must not silently swap an optimised geometry for a draft one, or vice versa
        if ("optimised geometry (geomeTRIC)" in text) != opt or ("H-bond-free" in text) != no_hbond:
            sys.exit(f"{out} was computed with different --opt/--no-hbond settings. Use another --name, or --force.")
        if ((not orbitals or (out / "homo.cube").exists()) and (not freq or "frequencies (cm-1)" in text)
                and (not ir or ("IR intensities" in text and (out / "ir_spectrum.csv").exists()))
                and (not uvvis or ("\nUV-Vis: " in text and (out / "uvvis.csv").exists()))
                and (not igm or ("\nIGM: " in text and (out / "dg_inter.cube").exists() and (out / "igm_sl2rho.cube").exists()
                                 and (igm_frags is None or f"fragments {igm_fragments(igm_frags, *read_xyz(out / 'mol.xyz'))} " in text)
                                 and (igm_frags is not None or "; covalently bonded molecules)" in text)))
                and (not charges or f"atomic charges: {'MK' if charges == 'mk' else 'CHelpG'} " in text)
                and (not nci or ("\nNCI: " in text and (out / "rdg.cube").exists() and (out / "sl2rho.cube").exists()))
                and (not fukui or ("\nFukui: " in text and (out / "fukui.txt").exists()))):
            print(f"{out} already computed (use --force to redo)")
            return out
    out.mkdir(parents=True, exist_ok=True)
    import os, pyscf, rdkit
    from pyscf import gto, dft
    from pyscf.tools import cubegen
    if not os.environ.get("PYSCF_TMPDIR"):    # scratch on disk: /tmp may be a RAM disk (7.7 GB in this WSL), and the
        pyscf.lib.param.TMPDIR = str(Path.home() / ".cache" / "esp-scratch")   # PAM3 DF Hessian needs > 9 GB of it
        Path(pyscf.lib.param.TMPDIR).mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    sym, xyz, charge, geo, rdm = geometry(spec, charge, no_hbond, top=rerank, spin=spin)
    frags = igm_fragments(igm_frags, sym, xyz[0] if rerank else xyz) if igm else None   # before any SCF: fail fast
    if ref_level and "Br" in sym:
        sys.exit(f"--ref-level: PySCF has no {REF_BASIS} basis for Br")
    src = xyz_origin(spec) if spec.endswith(".xyz") else None   # (run, level) of an optimised mol.xyz input
    # Restart: --opt appends every step to opt_traj.xyz; a rerun resumes from the last frame (after a crash: no method.txt;
    # or a finished run recomputed for --orbitals/--freq).
    traj, tag, done = out / "opt_traj.xyz", f"{spec} | {level} | charge {charge} | no-hbond {no_hbond} | rerank {rerank}", 0
    if force:
        traj.unlink(missing_ok=True)
        log.unlink(missing_ok=True)   # else a --force run killed mid-opt would later be "continued" as a finished one
    rr = out / "rerank.txt"   # kept on disk so a restarted --opt still reports the re-ranking it started from
    if opt and traj.exists():
        if rerank and not rr.exists():
            sys.exit(f"{traj} exists but {rr.name} is missing. Delete the trajectory, or use --force.")
        L = traj.read_text(encoding="utf-8").splitlines()
        done = len(L) // (len(sym) + 2)                  # complete frames; a frame cut off by a kill is dropped
        last = L[(done - 1) * (len(sym) + 2):done * (len(sym) + 2)]
        if not done or last[0] != str(len(sym)) or not last[1].startswith(tag + " |") or [r.split()[0] for r in last[2:]] != sym:
            sys.exit(f"{traj} is from a different molecule, charge, conformer choice or level of theory. "
                     "Delete it, or use --force.")
        traj.write_text("\n".join(L[:done * (len(sym) + 2)]) + "\n", encoding="utf-8")
        xyz = np.array([r.split()[1:4] for r in last[2:]], float)
        geo = f"{geo}; {'continued from step' if log.exists() else 'restarted from step'} {done} of " \
              f"{'a finished' if log.exists() else 'an interrupted'} optimisation"
    hb = HEAVY_BASIS.lower()   # mixed basis only when needed: runs without heavy atoms build exactly the old mol
    basis, ecp = ({**{s: hb for s in heavy}, "default": "6-31g*"}, {s: hb for s in heavy}) if heavy else ("6-31g*", {})
    build = lambda x, q=charge, s=spin: gto.M(atom=[(a, tuple(map(float, r))) for a, r in zip(sym, x)], charge=q, spin=s,
                                              basis=basis, ecp=ecp, verbose=0)

    def scf(mol, dm0=None, level_shift=0, second_order=False):
        mf = (dft.UKS if mol.spin else dft.RKS)(mol).density_fit()
        mf.xc = "b3lyp"
        mf.level_shift = level_shift
        if d3:
            mf.disp = "d3bj"   # pip install pyscf-dispersion; post-SCF energy term, density and ESP unchanged
        if solvent:            # IEF-PCM: polarises the density, so it changes energy, geometry (with --opt) and ESP
            mf = mf.PCM()
            mf.with_solvent.method = "IEF-PCM"
            mf.with_solvent.eps = SOLVENTS[solvent]
        if second_order:
            mf = mf.newton()
        mf.kernel(dm0)
        return mf

    if rerank and not done:
        # DFT re-ranking at the run's own level (D3/solvent included), since MMFF and DFT can order conformers differently.
        es, bad, mf = [], [], None
        for k, x in enumerate(xyz, 1):
            f = scf(build(x))
            es.append(f.e_tot)
            if not f.converged:
                bad.append(f"#{k}")       # never picked
            elif mf is None or f.e_tot < mf.e_tot:
                mf, pick = f, k           # keep only the best SCF (each holds a large density-fitting tensor)
        if mf is None:
            sys.exit("--rerank: no candidate SCF converged")
        rr.write_text(f"DFT re-ranking energies: {', '.join(f'{e:.8f}' for e in es)} Eh (MMFF order; picked #{pick}"
                      f"{'; unconverged, not picked: ' + ' '.join(bad) if bad else ''}; --rerank {rerank})\n", encoding="utf-8")
        mol = mf.mol
    else:
        mol = build(xyz)
        mf = scf(mol)
    if rerank:
        geo = f"lowest {level} single-point energy {geo}"
    if opt:
        from pyscf.geomopt.geometric_solver import optimize   # pip install geometric
        steps = []

        def frame(env):                        # called by geomeTRIC once per step
            if done and not frame.seen:        # a resumed run first re-evaluates the last frame: already in the file
                frame.seen = True
                return
            steps.append(env["energy"])
            with traj.open("a", encoding="utf-8") as f:
                f.write(xyz_text(sym, env["mol"].atom_coords() * B2A, f"{tag} | step {done + len(steps)} E {env['energy']:.10f}"))
        frame.seen = False
        # qchem: GAU gradient criteria AND (energy OR displacement); floppy chains otherwise creep on displacement
        mol = optimize(mf, callback=frame, **({"qccnv": True} if opt_conv == "qchem" else {}))
        mf = scf(mol)
        geo = f"{level} optimised geometry (geomeTRIC), started from {geo}"
    mol_g, mf_g, scf_g, alevel = mol, mf, scf, level   # geometry level: --freq, --ir and --uvvis stay on it
    if ref_level:   # one single point at the reference level; surface, ESP and the other analyses use it
        alevel = f"PBE0-D3(BJ)/{REF_BASIS}" + (f" + SMD({solvent})" if solvent else "")
        build = lambda x, q=charge, s=spin: gto.M(atom=[(a, tuple(map(float, r))) for a, r in zip(sym, x)], charge=q,
                                                  spin=s, basis=REF_BASIS.lower(), verbose=0)

        def scf(mol, dm0=None, level_shift=0, second_order=False):
            mf = (dft.UKS if mol.spin else dft.RKS)(mol).density_fit()
            mf.xc = "pbe0"
            mf.level_shift = level_shift
            mf.disp = "d3bj"
            if solvent:   # SMD only here: the geometry stays IEF-PCM, as in the Gaussian reference (PCM opt, SMD single point)
                mf = mf.SMD()
                mf.with_solvent.solvent = solvent
            if second_order:
                mf = mf.newton()
            mf.kernel(dm0)
            return mf
        mol = build(mol_g.atom_coords() * B2A)
        mf = scf(mol)
    if not mf.converged:
        print("WARNING: SCF did not converge; results are not trustworthy", file=sys.stderr)
    dm = mf.make_rdm1()
    if spin:
        dm = dm[0] + dm[1]   # total (alpha + beta) density: surface and ESP
    xyz = mol.atom_coords() * B2A
    (out / "mol.xyz").write_text(xyz_text(sym, xyz, name))

    # Surface: isosurface of the density. ESP only at its vertices (full-grid ESP is >10x slower).
    cubegen.density(mol, str(out / "dens.cube"), dm, nx=GRID, ny=GRID, nz=GRID, margin=MARGIN)
    surf = read_cube(out / "dens.cube").contour([ISO], scalars="rho").smooth_taubin(n_iter=30).compute_normals()
    for k in ("rdg", "sl2rho"):   # method.txt is rewritten: no NCI cubes it doesn't describe (render draws nci.png from them)
        (out / f"{k}.cube").unlink(missing_ok=True)
    nci_line = ""
    if nci:   # Johnson et al. 2010 NCI index, on the dens.cube grid, from analytic AO 1st/2nd derivatives
        from pyscf.dft import numint
        # default: the dens.cube grid (sanity contract); --nci-step: own grid, atoms' box + 3 bohr, like NCIPLOT
        cube = (cubegen.Cube(mol, GRID, GRID, GRID, margin=MARGIN) if nci_step is None
                else cubegen.Cube(mol, resolution=nci_step, margin=3.0))
        c = cube.get_coords()
        S, L = np.empty(len(c)), np.empty(len(c))
        pairs = {(0, 0): 4, (0, 1): 5, (0, 2): 6, (1, 1): 7, (1, 2): 8, (2, 2): 9}   # eval_ao order: xx xy xz yy yz zz
        for i in range(0, len(c), 4000):
            ao = numint.eval_ao(mol, c[i:i + 4000], deriv=2)
            d = [a @ dm for a in ao[:4]]
            rho = np.einsum("pi,pi->p", d[0], ao[0])
            g = 2 * np.einsum("pi,xpi->xp", d[0], ao[1:4])
            H = np.empty((len(rho), 3, 3))
            for (a, b), k in pairs.items():
                H[:, a, b] = H[:, b, a] = 2 * (np.einsum("pi,pi->p", d[0], ao[k]) + np.einsum("pi,pi->p", d[1 + a], ao[1 + b]))
            # s capped at 100 where rho -> 0 (only s < 0.5 matters)
            S[i:i + 4000] = np.minimum(np.linalg.norm(g, axis=0) / (2 * (3 * np.pi ** 2) ** (1 / 3) * np.maximum(rho, 1e-30) ** (4 / 3)), 100)
            L[i:i + 4000] = np.sign(np.linalg.eigvalsh(H)[:, 1]) * rho
        cube.write(S.reshape(cube.nx, cube.ny, cube.nz), str(out / "rdg.cube"), comment="reduced density gradient s")
        cube.write(L.reshape(cube.nx, cube.ny, cube.nz), str(out / "sl2rho.cube"), comment="sign(lambda2) rho (a.u.)")
        nci_line = (f"NCI: rdg.cube (reduced density gradient s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3))) and sl2rho.cube "
                    f"(sign(lambda2) rho, a.u.) on "
                    + (f"the density grid (spacing up to {np.diag(cube.box).max() / (GRID - 1):.2f} bohr; NCIPLOT uses ~0.1, "
                       f"so weak lobes may look blocky)" if nci_step is None else
                       f"its own grid ({cube.nx}x{cube.ny}x{cube.nz}, spacing {nci_step} bohr, atoms' box + 3.0 bohr)")
                    + f", analytic AO derivatives; nci.png: s = {NCI_S} where "
                    f"rho < {NCI_RHO} a.u., coloured by sign(lambda2) rho on +/-{NCI_LIM} a.u. (Johnson et al. 2010)\n")
    pts = surf.points / B2A
    V = esp_at(mol, dm, pts)
    surf.point_data["esp"] = V
    surf.save(out / "surf.vtk")
    orb = nci_line
    for k in ("dg_inter.cube", "igm_sl2rho.cube", "wfn.molden", "igm.png"):   # none that this method.txt doesn't describe
        (out / k).unlink(missing_ok=True)
    if igm:   # IGMH (Lu & Chen 2022) by Multiwfn from a molden export: main menu 20 -> 11, prompts as in the sanity docstring
        import resource, subprocess
        from pyscf.tools import molden
        molden.from_scf(mf, str(out / "wfn.molden"))
        exe = sorted(glob.glob(MULTIWFN))[-1]
        keys = (f"20\n11\n{len(frags)}\n" + "".join(",".join(map(str, f)) + "\n" for f in frags)
                + f"-10\n{IGM_EXT}\n4\n{IGM_STEP}\n3\n0\n0\nq\n")   # extension, spacing, export cubes, back, quit
        for k in out.glob("*.cub"):   # Multiwfn's own names; a leftover must not pass for tonight's output
            k.unlink()
        hard = resource.getrlimit(resource.RLIMIT_STACK)[1]   # Multiwfn crashes on a small stack (its manual, 2.1.2);
        resource.setrlimit(resource.RLIMIT_STACK, (hard, hard))   # set here, inherited by the child
        try:
            r = subprocess.run([exe, "wfn.molden"], input=keys, text=True, capture_output=True, cwd=out, timeout=7200,
                               env={**os.environ, "OMP_STACKSIZE": "200M", "Multiwfnpath": str(Path(exe).parent)})
        except subprocess.TimeoutExpired:
            sys.exit("--igm: Multiwfn did not finish within 2 h")
        integ = re.search(r"Integral of delta-g_inter over whole space:\s+(\S+)", r.stdout)
        if r.returncode or not integ or not all((out / k).exists() for k in ("dg_inter.cub", "sl2r.cub")):
            sys.exit(f"--igm: Multiwfn failed (exit {r.returncode}):\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        fid = {k: n for n, f in enumerate(frags) for k in f}
        cross = [f"{sym[a]}{a + 1}-{sym[b]}{b + 1}" for a, b in (sorted(t[:2]) for t in bond_list(sym, xyz))
                 if a + 1 in fid and b + 1 in fid and fid[a + 1] != fid[b + 1]]
        if cross:
            print(f"WARNING: --igm: fragments are covalently bonded ({', '.join(cross)}); delta-g_inter shows those bonds",
                  file=sys.stderr)
        (out / "dg_inter.cub").replace(out / "dg_inter.cube")
        (out / "sl2r.cub").replace(out / "igm_sl2rho.cube")
        for k in ("dg.cub", "dg_intra.cub"):   # not used; large
            (out / k).unlink(missing_ok=True)
        ver = re.search(r"Version (\S+)", r.stdout)
        orb += (f"IGM: IGMH (IGM on a Hirshfeld partition of this run's density; Lu & Chen, J. Comput. Chem. 43, 539 (2022)) by "
                f"Multiwfn {ver.group(1) if ver else '(version not found)'} noGUI from wfn.molden; fragments {frags} "
                f"(1-based, mol.xyz order; {'given' if igm_frags is not None else 'covalently bonded molecules'})"
                + (f"; WARNING: fragments covalently bonded to each other ({', '.join(cross)}), so delta-g_inter also shows "
                   f"those covalent bonds, not only noncovalent contacts" if cross else "") + f"; grid all "
                f"atoms + {IGM_EXT} bohr (Multiwfn rounds the point count, so one side may reach ~0.3 bohr less), spacing {IGM_STEP} bohr; Integral of delta-g_inter: {integ.group(1)} a.u.; "
                f"dg_inter.cube (delta-g_inter, interfragment only) and igm_sl2rho.cube (sign(lambda2) rho); Multiwfn must be "
                f"cited (Lu & Chen, J. Comput. Chem. 33, 580 (2012); Lu, J. Chem. Phys. 161, 082503 (2024))\n")
    (out / "charges.txt").unlink(missing_ok=True)   # method.txt is rewritten: no charges file it doesn't describe
    if charges:   # same ESP (nuclei + density of this run) at MK / CHelpG points, fitted by constrained least squares
        cp, note = fit_points(charges, sym, xyz)
        q, rrms = fit_charges(cp, esp_at(mol, dm, cp / B2A), xyz, charge)
        cname = {"mk": "MK", "chelpg": "CHelpG"}[charges]
        how = (f"{len(MK_SHELLS)} shells at {'/'.join(map(str, MK_SHELLS))} x radius, {MK_DENSITY} points per Å²"
               if charges == "mk" else f"{CHELPG_STEP} Å cubic grid, outside the radii and within {CHELPG_SHELL} Å of them")
        (out / "charges.txt").write_text(f"# {cname} ESP-fitted charges (e), {alevel}; atom index (0-based, mol.xyz order), "
                                         "element, charge\n" + "".join(f"{i} {s} {x:.6f}\n" for i, (s, x) in enumerate(zip(sym, q))),
                                         encoding="utf-8")
        orb += (f"atomic charges: {cname} (ESP fit, {how}, {len(cp)} fit points; radii {note}; sum constrained to the "
                f"total charge, no restraints, so not RESP; charges.txt)\nESP fit RRMS: {rrms:.4f}\n")
    (out / "fukui.txt").unlink(missing_ok=True)
    if fukui:   # vertical N+1 / N-1 doublets at this geometry, same level; condensed with Mulliken populations
        q0, qi, s2, how, bad = mf.mulliken_pop(verbose=0)[1], {}, {}, {}, []
        d0 = mf.make_rdm1() / 2
        for dq, k in ((-1, "N+1"), (1, "N-1")):   # charge -1 = N+1 electrons (anion); keep only populations, not the SCF
            f, how[k] = fukui_scf(scf, build(xyz, charge + dq, 1), np.array((d0, d0)))   # array: PCM rejects a tuple
            if not f.converged:
                bad.append(f"{k} (charge {charge + dq})")
                continue
            qi[k], s2[k] = f.mulliken_pop(verbose=0)[1], f.spin_square()[0]
    if fukui and bad:   # keep the main results; no fukui.txt, so the run is not cached as done and a rerun retries
        print(f"WARNING: --fukui: the {' and '.join(bad)} UKS SCF did not converge; no Fukui values written", file=sys.stderr)
        orb += (f"Fukui: not computed: the {' and '.join(bad)} UKS SCF did not converge (tried: start from the neutral "
                f"density, then level shift 0.3, then second-order SCF)\n")
    elif fukui:
        fp, fm = q0 - qi["N+1"], qi["N-1"] - q0   # p = Z - q
        (out / "fukui.txt").write_text(f"# condensed Fukui functions (Mulliken), {alevel}; atom index (0-based, mol.xyz order), "
                                       "element, f+ (nucleophilic attack), f- (electrophilic attack); Mulliken-condensed "
                                       "values can be slightly negative (basis artefact), rank sites by the large ones\n" +
                                       "".join(f"{i} {s} {a:.6f} {b:.6f}\n" for i, (s, a, b) in enumerate(zip(sym, fp, fm))),
                                       encoding="utf-8")
        cont = [k for k in s2 if abs(s2[k] - 0.75) > 0.075]
        if cont:
            print(f"WARNING: Fukui {' and '.join(cont)} <S^2> off by > 10 %: spin contamination", file=sys.stderr)
        orb += (f"Fukui: f+ = p(N+1) - p(N), f- = p(N) - p(N-1), Mulliken-condensed; N+-1 as UKS doublets at this geometry "
                f"(vertical, same level; SCF: {how['N+1']} (N+1) / {how['N-1']} (N-1)), <S^2> {s2['N+1']:.4f} (N+1) / {s2['N-1']:.4f} (N-1), pure doublet 0.7500"
                f"{'; WARNING: spin contamination > 10 % in ' + ' and '.join(cont) if cont else ''}; "
                + (f"{REF_BASIS} has diffuse functions for the anion's extra electron" if ref_level else "f+ is basis-limited "
                   "(6-31G(d) has no diffuse functions, so the anion's extra electron is squeezed onto the molecule)")
                + "; fukui.txt\n")
    if orbitals:   # closed-shell RKS: HOMO = nelectron//2 - 1; same grid as the density cube
        h = mol.nelectron // 2 - 1
        for k, i in (("homo", h), ("lumo", h + 1)):
            cubegen.orbital(mol, str(out / f"{k}.cube"), mf.mo_coeff[:, i], nx=GRID, ny=GRID, nz=GRID, margin=MARGIN)
        orb += f"HOMO: {mf.mo_energy[h] * H2EV:.4f} eV\nLUMO: {mf.mo_energy[h + 1] * H2EV:.4f} eV\n"
    if freq:   # analytic Hessian (incl. D3/PCM terms of mf); translations/rotations projected out, imaginary -> negative
        from pyscf.hessian import thermo
        ha = thermo.harmonic_analysis(mol_g, mf_g.Hessian().kernel(), imaginary_freq=False)
        order = np.argsort(ha["freq_wavenumber"])
        f = ha["freq_wavenumber"][order]
        # The count stays raw (sanity contract); small ones are split off: soft torsions of a floppy chain give a few
        # tens of cm-1 of numerical noise (grid, loose convergence), not a saddle point.
        small = int(((f < 0) & (f > -FREQ_NOISE)).sum())
        if opt:
            where = ""
        elif src and src[1] == level:
            where = f"; geometry optimised at this level in run {src[0]}"
        elif src:
            where = (f"; WARNING: geometry optimised at {src[1]} (run {src[0]}), not at this level: it is not a "
                     f"stationary point here, so imaginary modes may be artefacts")
        else:
            where = "; geometry not optimised here"
        orb += (f"frequencies (cm-1): {', '.join(f'{x:.1f}' for x in f)}\nimaginary frequencies: {int((f < 0).sum())}"
                f" (raw count of negative harmonic modes, unscaled; {small} of them within {FREQ_NOISE} cm-1 of zero, "
                f"likely numerical noise on soft torsions; {int((f <= -FREQ_NOISE).sum())} clearly imaginary; "
                f"0 clearly imaginary = minimum{where})\n")
    for k in ("ir_spectrum.csv", "ir.png"):   # method.txt is rewritten: no spectrum it doesn't describe
        (out / k).unlink(missing_ok=True)
    if ir:   # double-harmonic intensities: d(mu)/dx by central differences of the SCF dipole, projected on the modes
        c0, h, ref = mol_g.atom_coords(), IR_STEP, mf_g.make_rdm1()
        dmu = np.zeros((len(sym), 3, 3))
        for a in range(len(sym)):
            for k in range(3):
                mu = []
                for s in (1, -1):
                    c = c0.copy()
                    c[a, k] += s * h
                    m = scf_g(mol_g.set_geom_(c, unit="Bohr", inplace=False), dm0=ref)
                    if not m.converged:
                        sys.exit(f"--ir: SCF at displaced geometry (atom {a + 1}, axis {'xyz'[k]}) did not converge")
                    mu.append(m.dip_moment(unit="AU", verbose=0))
                dmu[a, k] = (mu[0] - mu[1]) / (2 * h)
        # ions: the origin term q*dR/dx drops out, since vibrations are orthogonal to translations in mass-weighted coords
        I = IR_KM * (np.einsum("akx,iak->ix", dmu, ha["norm_mode"][order]) ** 2).sum(1)   # e^2/amu -> km/mol
        x = np.arange(400.0, 4001.0)
        y = sum(i * (IR_FWHM / 2) ** 2 / ((x - IR_SCALE * v) ** 2 + (IR_FWHM / 2) ** 2) for v, i in zip(f, I) if v > 0)
        np.savetxt(out / "ir_spectrum.csv", np.c_[x, y], fmt="%.1f,%.6g", comments="",
                   header=f"wavenumber (cm-1, scaled x {IR_SCALE:.3f}),intensity (sum of Lorentzians; peak height = band "
                          f"intensity in km/mol where bands do not overlap)")
        orb += (f"IR intensities (km/mol): {', '.join(f'{v:.2f}' for v in I)}\n"
                f"IR: harmonic frequencies and double-harmonic intensities (dipole derivatives by central differences, "
                f"step {h} bohr, {6 * len(sym)} SCFs){'; dipole of the solvated density, no cavity/local-field correction, so not comparable to gas-phase intensities (untested in PCM)' if solvent else ''}; "
                f"scale factor {IR_SCALE:.3f} (NIST CCCBDB, B3LYP/6-31G*) applied to the plotted spectrum only, frequencies "
                f"above unscaled; Lorentzian FWHM {IR_FWHM:g} cm-1; imaginary modes left out; ir_spectrum.csv covers "
                f"400-4000 cm-1" + "".join(f"; band at {v:.1f} cm-1 ({i:.1f} km/mol) is below it, not plotted"
                                           for v, i in zip(f, I) if 0 < IR_SCALE * v < 400) + "\n")
    for k in ("uvvis.csv", "uvvis.png"):
        (out / k).unlink(missing_ok=True)
    if uvvis:   # vertical singlet excitations at this geometry; ground state recomputed in the diffuse basis
        gs = scf_g(gto.M(atom=[(s, tuple(r)) for s, r in zip(sym, mol.atom_coords())], unit="Bohr", charge=charge,
                       basis=UV_BASIS.lower().replace("(d)", "*"), verbose=0))
        if not gs.converged:   # keep the main results (as Fukui does); no uvvis.csv, so a rerun retries
            print(f"WARNING: --uvvis: the {UV_BASIS} ground-state SCF did not converge; no UV-Vis written", file=sys.stderr)
            orb += f"UV-Vis: not computed: the {UV_BASIS} ground-state SCF did not converge\n"
    if uvvis and gs.converged:
        td = gs.TDDFT()   # full TD-DFT (RPA), not Tamm-Dancoff; density fitting as in the SCF
        td.nstates = UV_STATES
        td.kernel()
        ue, uf = td.e * H2EV, td.oscillator_strength(gauge="length")
        sig = UV_FWHM / (2 * np.sqrt(np.log(2))) * EV2CM   # 1/e half-width, cm-1
        e = np.arange(1.0, ue.max() + 1.0, 0.01)   # whole last band; render greys out what lies beyond the highest state
        eps = sum(1.3062974e8 * b / sig * np.exp(-((e - a) * EV2CM / sig) ** 2) for a, b in zip(ue, uf))
        np.savetxt(out / "uvvis.csv", np.c_[e, 1239.84193 / e, eps], fmt="%.3f,%.2f,%.6g", comments="",
                   header=f"energy (eV),wavelength (nm),molar absorptivity epsilon (L mol-1 cm-1); highest computed state "
                          f"{ue.max():.4f} eV: above it states are missing")
        bad = int((~np.asarray(td.converged)).sum())
        orb += (f"excitation energies (eV): {', '.join(f'{x:.4f}' for x in ue)}\n"
                f"oscillator strengths: {', '.join(f'{x:.4f}' for x in uf)}\n"
                f"UV-Vis: TD-DFT (full, not Tamm-Dancoff) B3LYP/{UV_BASIS}, density fitting, {UV_STATES} lowest singlet states, "
                f"vertical at this geometry (ground state recomputed in {UV_BASIS}, E {gs.e_tot:.8f} Eh"
                f"{' incl. D3, which does not change the excitations' if d3 else ''}; ESP and geometry stay in 6-31G(d)), "
                f"gas phase, length-gauge oscillator strengths; Gaussian broadening FWHM {UV_FWHM} eV in energy, epsilon = "
                f"1.3062974e8 f / sigma(cm-1) per band; only {UV_STATES} states, so the spectrum is incomplete above "
                f"{ue.max():.2f} eV (below {1239.84193 / ue.max():.0f} nm; greyed out in uvvis.png); uvvis.csv; "
                f"unvalidated (no locked sanity check)"
                + (f"; WARNING: {bad} of {UV_STATES} states not converged" if bad else "") + "\n")
    disp = f" (includes dispersion)\ndispersion energy: {mf.get_dispersion():.8f} Eh (D3(BJ), pyscf-dispersion)" if d3 or ref_level else ""
    if heavy:
        disp += (f"\nbasis: {HEAVY_BASIS} + {HEAVY_BASIS} ECP on {', '.join(heavy)}, 6-31G(d) on all other atoms; ESP nuclear "
                 f"term uses the effective charges (" + ", ".join(f"{s} {mol.atom_charges()[sym.index(s)]}" for s in heavy) + ")")
    if spin:
        s2, ideal = mf.spin_square()[0], spin / 2 * (spin / 2 + 1)
        bad = abs(s2 - ideal) > 0.1 * ideal
        if bad:
            print(f"WARNING: <S^2> {s2:.4f} vs {ideal:.4f}: spin contamination > 10 %", file=sys.stderr)
        disp += (f"\n<S^2>: {s2:.4f} (UKS, N_alpha - N_beta = {spin}; pure spin state {ideal:.4f}"
                 f"{'; WARNING: spin contamination > 10 %' if bad else ''}; ESP from the total density)")
    if solvent:
        ws = mf_g.with_solvent
        disp += (f"\nsolvent: implicit {solvent}, IEF-PCM eps {ws.eps} (PySCF; default vdW radii x {ws.vdw_scale}, "
                 f"Lebedev order {ws.lebedev_order}), in the SCF"
                 f"{' and the optimisation' if opt else f' and the optimisation of run {src[0]}' if src and 'IEF-PCM' in src[1] else ' only (geometry not optimised in solvent)'}; "
                 "SCF energy is the total energy in solvent; mapped ESP is "
                 "nuclei + solvated electron density (PCM surface charges not included)")
        if ref_level:
            disp += (f"; the analysis single point uses SMD ({solvent}, PySCF; Marenich, Cramer & Truhlar 2009) instead, and "
                     "its SCF energy above includes the SMD non-electrostatic (CDS) term")
    if ref_level:
        disp += (f"\nanalysis level: {alevel}, density fitting; single point at the final geometry (see geometry above); surface, ESP and "
                 f"--charges/--orbitals/--nci/--fukui/--igm use it, --freq/--ir/--uvvis stay at the geometry level\n"
                 f"geometry-level SCF energy: {mf_g.e_tot:.8f} Eh (converged: {mf_g.converged})")

    log.write_text(f"""input: {spec}
name: {name}
charge: {charge}
atoms: {len(sym)}
geometry: {geo}{f"{chr(10)}optimisation steps: {len(steps)} (this run; trajectory in opt_traj.xyz)" if opt else ""}{f"{chr(10)}optimisation convergence: {OPT_CONV[opt_conv]}" if opt else ""}
intramolecular H-bonds in final geometry (H···N/O < {HB_CUT} Å): {hbonds(rdm, xyz) if rdm else "n/a"}
level of theory: {level}, density fitting (PySCF default auxiliary basis); ESP integrals exact
SCF energy: {mf.e_tot:.8f} Eh (converged: {mf.converged}){disp}
{rr.read_text(encoding="utf-8") if rerank else ""}surface: electron density isosurface rho = {ISO} a.u. (grid {GRID}^3, margin {MARGIN} bohr), {len(pts)} vertices
ESP range on surface: {V.min():.4f} to {V.max():.4f} a.u.
{orb}software: PySCF {pyscf.__version__}, RDKit {rdkit.__version__}, NumPy {np.__version__}
wall time: {time.time() - t0:.0f} s
caption: Electrostatic potential mapped onto the {ISO} a.u. electron-density isosurface, computed at the {alevel} level with PySCF {pyscf.__version__} ({geo}).{SOLV_NOTE if solvent else ""}
""")
    print(log.read_text())
    return out


def auto_view(surf, sym, xyz, n=600):
    """Camera direction that shows V_s,min (weight 2) and V_s,max, C=O double bonds and H-bonds side-on, few overlapping
    heavy atoms, and stays near the chain-flat default (thinnest axis), which the day-session search showed matters:
    without it the top picks looked tangled. Same front/back ray test as render()."""
    c0 = xyz.mean(0)
    ev = np.linalg.svd(xyz - c0)[2]
    ex, bonds = esp_extrema(surf, sym, xyz), bond_list(sym, xyz)
    hb = hbond_pairs(mol_from_xyz(sym, xyz), xyz)
    nrm = surf.compute_normals(point_normals=True, cell_normals=False).point_data["Normals"]
    starts = []
    for x in ex:
        nv = nrm[surf.find_closest_point(x["point"])]
        starts.append(x["point"] + 0.3 * (nv if nv @ (x["point"] - c0) > 0 else -nv))
    dbl = [(i, j) for i, j, o in bonds if o == 2]
    heavy = [k for k, s_ in enumerate(sym) if s_ != "H"]
    k = np.arange(n) + 0.5                     # Fibonacci sphere
    phi, th = np.arccos(1 - 2 * k / n), np.pi * (1 + 5 ** 0.5) * k
    best = (-1e9, ev[2])
    for d in np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]:
        vis = [not len(surf.ray_trace(st, st + 100 * d)[0]) for st in starts]
        co = [(1 - abs((xyz[j] - xyz[i]) @ d) / np.linalg.norm(xyz[j] - xyz[i]))
              * (1 - abs(stick_offsets(xyz, bonds, i, j, 2, d)[1] @ d) / 0.11) for i, j in dbl] or [1.0]
        hbs = [1 - abs((xyz[a] - xyz[h]) @ d) / np.linalg.norm(xyz[a] - xyz[h]) for h, a in hb] or [1.0]
        P = xyz[heavy] - np.outer(xyz[heavy] @ d, d)
        ov = (np.linalg.norm(P[:, None] - P[None], axis=2) < 0.6).sum() - len(heavy)
        score = 2.0 * vis[0] + vis[1] + np.mean(co) + np.mean(hbs) - 0.15 * ov + 1.5 * abs(d @ ev[2])
        best = max(best, (score, d), key=lambda t: t[0])
    return best[1]


def method_text(out):
    """method.txt of a run, with the solvent-convention sentence added to its caption when the run used a solvent but
    was made before the code wrote that sentence (SOLV_NOTE, 2026-11-18). The file itself is not changed."""
    t = (Path(out) / "method.txt").read_text(encoding="utf-8")
    if re.search(r"^solvent: implicit", t, re.M) and SOLV_NOTE.strip() not in t:
        t = re.sub(r"^(caption: .*)$", lambda m: m.group(1) + SOLV_NOTE, t, count=1, flags=re.M)
    return t


def colormap(style):
    """Same convention in every style: red = negative, blue = positive."""
    from matplotlib.colors import LinearSegmentedColormap
    return {"rainbow": LinearSegmentedColormap.from_list("gv", ["#ff0000", "#ffff00", "#00ff00", "#00ffff", "#0000ff"]),
            "rwb": LinearSegmentedColormap.from_list("rwb", ["#e8413a", "#ffffff", "#3a4fe8"])}[style]


def panel(names, labels=None, style="rainbow", out="runs/panel.png", root="runs"):
    """Rendered ESP maps side by side with one shared colour bar, plus a caption file (<out>.txt).
    Refuses maps rendered with different colour limits; gives energy differences only at one level of theory."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    runs = []
    for n in names:
        d = Path(root) / n
        cap, log = (d / "caption.txt").read_text(encoding="utf-8"), method_text(d)
        m = re.search(rf"^{style}_esp\.png: colour scale -(\S+) to", cap, re.M)
        if not m:
            sys.exit(f"panel: {d} has no {style}_esp.png in caption.txt; render it first")
        sym, xyz = read_xyz(d / "mol.xyz")
        img = plt.imread(d / f"{style}_esp.png")[..., :3]
        img = img[:, : int(img.shape[1] * 0.86)]           # drop the render's own colour bar (title starts at x ~ 0.866)
        ink = img.min(axis=2) < 0.97                         # crop the white margins
        r, c = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
        img = img[max(r[0] - 15, 0): r[-1] + 15, max(c[0] - 15, 0): c[-1] + 15]
        runs.append(dict(label=n, lim=float(m.group(1)), img=img, cap=re.search(r"^caption: (.+)", log, re.M).group(1),
                         e=float(re.search(r"SCF energy: (\S+)", log).group(1)),
                         level=re.search(r"level of theory: (.+)", log).group(1), atoms=sym,
                         esp=re.search(r"ESP range on surface: (\S+) to (\S+)", log).groups(),
                         hb=len(hbond_pairs(mol_from_xyz(sym, xyz), xyz))))
    for k, lab in enumerate(labels or []):
        runs[k]["label"] = lab
    if len({x["lim"] for x in runs}) > 1:
        sys.exit("panel: colour limits differ (" + ", ".join(f"{x['label']} {x['lim']}" for x in runs) +
                 "); maps meant to be compared must share them: re-render with the same --limit")
    same = len({x["level"] for x in runs}) == 1 and len({tuple(sorted(x["atoms"])) for x in runs}) == 1
    e0, lim = min(x["e"] for x in runs), runs[0]["lim"]
    asp = max(x["img"].shape[0] / x["img"].shape[1] for x in runs)    # pad to one shape so titles line up
    for x in runs:
        h, w = x["img"].shape[:2]
        H, W = max(h, int(round(w * asp))), max(w, int(round(h / asp)))
        pad = np.ones((H, W, 3))
        pad[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = x["img"]
        x["img"] = pad
    fig, axs = plt.subplots(1, len(runs), figsize=(5.2 * len(runs) + 1.0, 5.2 * asp + 1.1), dpi=200, squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.9, top=0.84, bottom=0.02, wspace=0.04)
    for k, (ax, x) in enumerate(zip(axs[0], runs)):
        x["de"] = f"ΔE(elec.) = {(x['e'] - e0) * 627.5095:+.2f} kcal/mol" if same else "ΔE n/a (different molecule or level)"
        ax.imshow(x["img"])
        ax.axis("off")
        ax.set_title(f"({chr(97 + k)}) {x['label']}", loc="left", fontsize=13, pad=30)
        ax.text(0, 1.01, f"{x['de']}  ·  {x['hb']} H-bond{'s' if x['hb'] != 1 else ''}\n"
                f"ESP {float(x['esp'][0]):+.3f} to {float(x['esp'][1]):+.3f} a.u.", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=10, color="#333333")
    cb = fig.colorbar(ScalarMappable(Normalize(-lim, lim), colormap(style)), cax=fig.add_axes([0.92, 0.12, 0.015, 0.62]))
    cb.set_label("ESP (a.u.)")
    out = Path(out)
    fig.savefig(out, bbox_inches="tight", pad_inches=0.15, facecolor="white")
    plt.close(fig)
    txt = [f"{out.name}: ESP maps, {style} colour scale -{lim} to +{lim} a.u. (red = negative, blue = positive), "
           f"same limits in every panel; ΔE = electronic energy (SCF, incl. solvation and D3 if used) relative to the lowest-energy panel, not a free energy: no zero-point, thermal or entropy terms, one conformer each" + ("" if same else " (not given: runs differ)")]
    txt += [f"({chr(97 + k)}) {x['label']} [{n}]: {x['de']}; {x['hb']} H-bond(s); {x['cap']}" for k, (x, n) in enumerate(zip(runs, names))]
    out.with_suffix(".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print(f"wrote {out} and {out.with_suffix('.txt')}")


def render(name, style="both", limit=None, view=None, root="runs", extrema=False, hbond_lines=False):
    import pyvista as pv
    from matplotlib.colors import LinearSegmentedColormap
    out = Path(root) / name
    sym, xyz = read_xyz(out / "mol.xyz")
    surf = pv.read(out / "surf.vtk")

    col = COLORS
    bonds = bond_list(sym, xyz)
    ev = np.linalg.svd(xyz - xyz.mean(0))[2]   # principal axes: long, middle, thin

    def molecule(p):
        for s, r in zip(sym, xyz):
            p.add_mesh(pv.Sphere(radius=0.17 if s == "H" else 0.30, center=r,theta_resolution=40, phi_resolution=40),
                       color=col.get(s, "#ff69b4"), smooth_shading=True, specular=0.8, specular_power=40)
        for i, j, order in bonds:
            off = stick_offsets(xyz, bonds, i, j, order, ev[2])
            mid = (xyz[i] + xyz[j]) / 2   # two-tone bond, like GaussView
            for o in off:
                for a, b, s in ((xyz[i], mid, sym[i]), (mid, xyz[j], sym[j])):
                    p.add_mesh(pv.Cylinder(center=(a + b) / 2 + o, direction=b - a, radius=0.08 if order == 1 else 0.05,
                                           height=np.linalg.norm(b - a), resolution=30),
                               color=col.get(s, "#ff69b4"), smooth_shading=True, specular=0.6)
        for h, a in hb:                       # dashed H-bond: 0.12 Å dashes with 0.08 Å gaps
            d = xyz[a] - xyz[h]
            n = int(np.linalg.norm(d) / 0.2)
            for t in range(n):
                c = xyz[h] + d * (t + 0.3) / n
                p.add_mesh(pv.Cylinder(center=c, direction=d, radius=0.035, height=0.12, resolution=16), color="#555555")

    hb = hbond_pairs(mol_from_xyz(sym, xyz), xyz) if hbond_lines else []
    auto = isinstance(view, str) and view == "auto"
    if auto:
        view = auto_view(surf, sym, xyz)
        print("--view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    ex = esp_extrema(surf, sym, xyz) if extrema else []
    loc = esp_local_extrema(surf, sym, xyz) if extrema == "all" else []
    def markers(p):   # a label drawn over the molecule for a back-side point would sit on the wrong atoms
        front = [e for e in ex if e["front"]]
        for e in front if not loc else []:    # with all extrema the global ones get a coloured ball below
            p.add_mesh(pv.Sphere(radius=0.15, center=e["point"]), color="#222222")
        for e in loc:                         # Multiwfn colours: cyan minima, gold maxima (contrast on red and blue)
            if e["drawn"]:
                p.add_mesh(pv.Sphere(radius=0.12, center=e["point"] + 0.12 * e["normal"]), color=EXT_COLORS[e["kind"]], smooth_shading=True,
                           specular=0.6)
        nb, nw = sum(not e["front"] for e in loc), sum(e["front"] and not e["drawn"] for e in loc)
        if nb or nw:
            p.add_text(f"{len(loc)} local extrema" + (f", {nb} on the back side" if nb else "") +
                       (f", {nw} of unexpected sign not drawn" if nw else "") + ": see extrema.txt", position=(30, 950),
                       font_size=14, color="black")
        if front:
            p.add_point_labels(np.array([e["point"] for e in front]), [f"{e['value']:+.3f}" for e in front], font_size=22,
                               point_size=1, shape_opacity=0.7, always_visible=True, show_points=False)
        back = [f"V_s,{e['kind']} {e['value']:+.3f} a.u. at {e['atom']}: back side, not visible" for e in ex if not e["front"]]
        if back:
            p.add_text("\n".join(back), position=(30, 25), font_size=14, color="black")   # pixels: keep off the edge

    def aim(p, tilt=0.0, axis=1, shift=0.0, flat=False):
        if view is None:                      # look down the thinnest axis, long axis horizontal
            p.view_vector(ev[2] + tilt * ev[axis], viewup=ev[1])
        else:
            v = np.asarray(view, float)
            up = np.cross(v, ev[0]) if flat else None   # flat: long axis horizontal (if v is not along it)
            if up is None or np.linalg.norm(up) < 0.3 * np.linalg.norm(v):
                up = ev[1] if abs(v @ ev[1]) < 0.9 * np.linalg.norm(v) else ev[0]
            p.view_vector(v, viewup=up)
        p.camera.zoom(1.5)
        p.camera.SetWindowCenter(shift, 0)   # > 0 moves the molecule left, clear of the colour bar

    def front_layer(mesh):
        """Only the triangles nearest the camera. Through a 70 % surface, a lobe hidden behind another shows its
        edge-on rim as dark ribbons (worst on folded shapes, off-axis views). Visible triangles are found by
        drawing triangle ids as flat colours, without anti-aliasing, at twice the picture size.
        A triangle with one visible pixel is kept whole, so where a near lobe's outline crosses a far one, the far
        triangles poke out under it as two stacked layers: dark sawtooth seams one triangle wide. Hence the mesh is
        first split 16-fold (seams ~1 px), then closed (grown by one ring of triangles and shrunk back), which fills
        the pinholes left by tiny edge-on triangles that cover no pixel centre without widening the overlap."""
        mesh = mesh.triangulate().subdivide(2, "linear")   # ESP interpolated linearly, as Gouraud shading does anyway
        ids = np.arange(mesh.n_cells)
        m = mesh.copy()
        m.cell_data["id"] = np.c_[ids & 255, ids >> 8 & 255, ids >> 16 & 255].astype(np.uint8)
        p = pv.Plotter(off_screen=True, window_size=(3200, 2000))
        p.disable_anti_aliasing()
        p.set_background("white")             # 0xffffff is never a triangle id
        p.add_mesh(m, scalars="id", rgb=True, lighting=False, preference="cell")
        aim(p)
        img = p.screenshot(return_img=True).astype(np.int64)
        p.close()
        code = img[..., 0] + (img[..., 1] << 8) + (img[..., 2] << 16)
        tri = mesh.faces.reshape(-1, 4)[:, 1:]
        vis = np.zeros(len(tri), bool)
        vis[np.unique(code[code < mesh.n_cells])] = True
        grown = np.isin(tri, tri[vis]).any(axis=1)           # + every triangle touching a visible one
        keep = grown & ~np.isin(tri, tri[~grown]).any(axis=1)   # - the outer ring again: holes stay filled, edges don't move
        return mesh.extract_cells(np.flatnonzero(keep | vis)).extract_surface(algorithm="dataset_surface")

    def shoot(path, add_surface=None, tilt=0.0, axis=1, shift=0.0, flat=False):
        p = pv.Plotter(off_screen=True, window_size=(1600, 1000))
        p.set_background("white")
        p.enable_depth_peeling(20)            # without it the transparent surface bands
        p.enable_anti_aliasing("ssaa")
        molecule(p)
        if add_surface:
            add_surface(p)
        aim(p, tilt, axis, shift, flat)
        p.screenshot(path)
        p.close()

    if ex:   # on the back if the surface lies between the point and the camera
        p = pv.Plotter(off_screen=True, window_size=(1600, 1000))   # the ESP pictures' camera (tilt 0), for its position
        p.add_mesh(surf)
        aim(p)
        eye = np.array(p.camera.position)
        p.close()
        nrm = surf.compute_normals(point_normals=True, cell_normals=False).point_data["Normals"]
    for e in ex + loc:
        n = nrm[surf.find_closest_point(e["point"])]
        n = n if n @ (e["point"] - xyz.mean(0)) > 0 else -n   # outward
        e["normal"] = n
        # From just off the surface (a ray from a rim point would graze it) to the camera itself: the camera has
        # perspective, so a ray parallel to the view direction misses lobes in front of off-centre points (2026-11-18).
        start = e["point"] + 0.24 * n         # top of the 0.12 Å ball drawn 0.12 Å off the surface
        e["front"] = not len(surf.ray_trace(start, eye)[0])
        e["view"] = ",".join(f"{c:.2f}" for c in (e["point"] - xyz.mean(0)) / np.linalg.norm(e["point"] - xyz.mean(0)))
    # Drawn only with the expected sign: a minimum at V > 0 (a dip between C-H groups) or a maximum at V < 0 (an H inside
    # a negative region) says little. Prominence over the surroundings can't tell them apart: on PAM3 the carbonyl O
    # minima stand out by only 1.2-1.8 kcal/mol, like the trivial ones (1.0-2.0). extrema.txt still lists all.
    for e in loc:
        e["drawn"] = e["front"] and (e["value"] < 0) == (e["kind"] == "min")

    cmaps = {st: colormap(st) for st in ("rainbow", "rwb")}
    shoot(out / "ball.png")
    styles = ["rainbow", "rwb"] if style == "both" else [style]
    lims = dict(LIMITS)
    if limit is not None:                     # one value for both styles, or [rainbow, rwb]
        lv = list(limit) if isinstance(limit, (list, tuple)) else [limit]
        lims.update(rainbow=lv[0], rwb=lv[-1])
    cap = out / "caption.txt"                 # keep the line of a style rendered earlier and not redone now
    notes = [l for l in (cap.read_text(encoding="utf-8").splitlines() if cap.exists() else [])
             if re.match(r"(rainbow|rwb)_esp\.png:", l) and l.split("_")[0] not in styles and (out / l.split(":")[0]).exists()]
    front = front_layer(surf)                 # same camera for every ESP style
    if auto:
        notes.append("view: --view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    for st in styles:
        lim = lims[st]
        shoot(out / f"{st}_esp.png", lambda p: markers(p) or p.add_mesh(
            # no specular: a white glint reads as V ~ 0 in rwb (on the red C=O lobe of PAM3) or as an extremum
            front, scalars="esp", cmap=cmaps[st], clim=(-lim, lim), opacity=0.7, smooth_shading=True, specular=0.0,
            scalar_bar_args=dict(title="ESP (a.u.)\n", fmt="%.3f", n_labels=5, color="black", vertical=True,
                                 position_x=0.88, position_y=0.2, width=0.05, height=0.6,
                                 title_font_size=28, label_font_size=24)))
        notes.append(f"{st}_esp.png: colour scale -{lim} to +{lim} a.u. ({st}; red = negative, blue = positive; "
                     f"values beyond the limits are shown at the end colours; only the surface layer facing the "
                     f"viewer is drawn)")
    for k in ("homo", "lumo"):
        if not (out / f"{k}.cube").exists():
            continue
        g = read_cube(out / f"{k}.cube")
        e = float(re.search(rf"{k.upper()}: (\S+) eV", (out / "method.txt").read_text(encoding="utf-8")).group(1))

        def lobes(p, g=g, label=f"{k.upper()} ({e:.2f} eV)".replace("-", "\u2212")):
            for v, c in zip((ORB_ISO, -ORB_ISO), ORB_COLORS):
                lobe = g.contour([v], scalars="rho")
                if lobe.n_points:
                    p.add_mesh(lobe.smooth_taubin(n_iter=30).compute_normals(), color=c, opacity=ORB_OPACITY,
                               smooth_shading=True, specular=0.3, culling="back")
            p.add_text(label, position="upper_left", font_size=20, color="black")
        shoot(out / f"{k}.png", lobes, tilt=0.6)   # ~30 deg tilt: pi lobes above/below a planar molecule both show
        notes.append(f"{k}.png: {k.upper()} isosurfaces at +/-{ORB_ISO} a.u. (orbital value); colours show the phase "
                     f"(green +, purple -), not ESP sign; "
                     f"default view tilted ~30 deg from the ESP view")
    nmap = LinearSegmentedColormap.from_list("nci", ["#0000ff", "#00c000", "#ff0000"])   # nci.png and igm.png
    nbar = dict(title="sign(lambda2)*rho\n(a.u.)\n", fmt="%.3f", n_labels=5, color="black", vertical=True, position_x=0.86,
                position_y=0.2, width=0.05, height=0.6, title_font_size=28, label_font_size=24)
    if (out / "rdg.cube").exists() and (out / "sl2rho.cube").exists():
        g = read_cube(out / "rdg.cube")
        g.point_data["sl2rho"] = read_cube(out / "sl2rho.cube")["rho"]
        g.point_data["absl"] = abs(g["sl2rho"])
        # s = 0.5 everywhere, then keep only the weak-density part (rho < 0.05): drops the shells around nuclei/bonds
        # and drop rho < 1e-4: at the box corners rho ~ 0, so s = |grad rho| / rho^(4/3) is noise (a spurious lobe
        # 8 A from PAM3 also stretched the camera framing)
        lobe = (g.contour([NCI_S], scalars="rho").clip_scalar(scalars="absl", value=NCI_RHO)
                .clip_scalar(scalars="absl", value=1e-4, invert=False))

        def nci_surface(p):
            if lobe.n_points:
                p.add_mesh(lobe.extract_surface(algorithm="dataset_surface").smooth_taubin(n_iter=20).compute_normals(),
                           scalars="sl2rho", cmap=nmap, clim=(-NCI_LIM, NCI_LIM), smooth_shading=True, specular=0.3,
                           scalar_bar_args=nbar)
            else:
                p.add_text("no NCI surface (s = 0.5, rho < 0.05 a.u.)", position="upper_left", font_size=16, color="black")
        # tilted ~35 deg about the middle axis: an H-bond disc lies across the long axis, so the default view sees it
        # edge-on; the tilt shows it face-on and shortens the molecule, the shift keeps it off the colour bar
        shoot(out / "nci.png", nci_surface, tilt=0.7, axis=0, shift=0.15, flat=True)
        notes.append(f"nci.png: NCI isosurface, reduced density gradient s = {NCI_S} where rho < {NCI_RHO} a.u., coloured by "
                     f"sign(lambda2) rho from -{NCI_LIM} (blue, attractive, e.g. H-bonds) via 0 (green, weak van der Waals) "
                     f"to +{NCI_LIM} a.u. (red, steric repulsion), interpolated across the surface; these colours are not "
                     f"ESP (blue = negative here, unlike the ESP maps)" + ("" if lobe.n_points else "; no NCI surface found")
                     + ("; default view tilted ~35 deg about the middle axis from the ESP view" if view is None else ""))
    if (out / "dg_inter.cube").exists() and (out / "igm_sl2rho.cube").exists():
        g = read_cube(out / "dg_inter.cube")
        g.point_data["sl2rho"] = read_cube(out / "igm_sl2rho.cube")["rho"]
        iso = g.contour([IGM_ISO], scalars="rho")

        def igm_surface(p):
            if iso.n_points:
                p.add_mesh(iso.smooth_taubin(n_iter=20).compute_normals(), scalars="sl2rho", cmap=nmap,
                           clim=(-NCI_LIM, NCI_LIM), smooth_shading=True, specular=0.3, scalar_bar_args=nbar)
            else:
                p.add_text(f"no IGM surface (delta-g_inter = {IGM_ISO} a.u.)", position="upper_left", font_size=16, color="black")
        shoot(out / "igm.png", igm_surface, tilt=0.7, axis=0, shift=0.15, flat=True)   # same view as nci.png
        notes.append(f"igm.png: IGMH isosurface delta-g_inter = {IGM_ISO} a.u. (interfragment only, fragments in the IGM line "
                     f"above), coloured by sign(lambda2) rho from -{NCI_LIM} (blue, attractive) via 0 (green, van der Waals) to "
                     f"+{NCI_LIM} a.u. (red, repulsive); these colours are not ESP" + ("" if iso.n_points else "; no IGM surface found")
                     + ("; default view tilted ~35 deg about the middle axis from the ESP view" if view is None else ""))
    if (out / "ir_spectrum.csv").exists():   # wavenumber decreasing to the right, the usual IR convention
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x, y = np.loadtxt(out / "ir_spectrum.csv", delimiter=",", skiprows=1, unpack=True)
        fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
        ax.plot(x, y, color="#1f2a44", lw=1.2)
        ax.set_xlim(4000, 400)
        ax.set_ylim(0, y.max() * 1.08 if y.max() > 0 else 1)
        ax.set_xlabel(f"wavenumber (cm$^{{-1}}$, scaled × {IR_SCALE:.3f})")
        ax.set_ylabel("IR intensity (km/mol, peak height)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        fig.savefig(out / "ir.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        notes.append(f"ir.png: harmonic IR spectrum, frequencies scaled by {IR_SCALE:.3f}, Lorentzian FWHM {IR_FWHM:g} cm-1, "
                     f"peak height = band intensity (km/mol) where bands don't overlap; 400-4000 cm-1 only (see the IR line "
                     f"above for bands outside it)")
    if (out / "uvvis.csv").exists():
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        _, nm, eps = np.loadtxt(out / "uvvis.csv", delimiter=",", skiprows=1, unpack=True)
        top = float(re.search(r"highest computed state (\S+) eV", (out / "uvvis.csv").read_text().splitlines()[0]).group(1))
        fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
        ax.plot(nm, eps, color="#1f2a44", lw=1.2)
        ax.set_xlim(nm.min(), nm[eps > 1e-3 * eps.max()].max() + 50 if eps.max() > 0 else nm.max())
        ax.axvspan(nm.min(), 1239.84193 / top, color="#d9d9d9", lw=0)
        ax.set_title(f"TD-DFT B3LYP/{UV_BASIS}, {UV_STATES} states, FWHM {UV_FWHM} eV (unvalidated); grey: higher states "
                     f"not computed", fontsize=9,
                     color="#555555", loc="left")
        ax.set_ylim(0, eps.max() * 1.08 if eps.max() > 0 else 1)
        ax.set_xlabel("wavelength (nm)")
        ax.set_ylabel("ε (L mol$^{-1}$ cm$^{-1}$)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        fig.savefig(out / "uvvis.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        notes.append(f"uvvis.png: TD-DFT UV-Vis spectrum ({UV_STATES} states, {UV_BASIS}, Gaussian FWHM {UV_FWHM} eV; see the "
                     f"UV-Vis line above); grey: wavelengths below the highest computed state, where states are missing; unvalidated")
    for e in ex:
        notes.append(f"ESP {'minimum' if e['kind'] == 'min' else 'maximum'} on the surface (V_s,{e['kind']}): "
                     f"{e['value']:+.4f} a.u., nearest atom {e['atom']}; "
                     + ("marked on the map" if e["front"] else f"on the back side, listed in the corner (--view={e['view']} faces it)"))
        if not e["front"]:
            print(f"V_s,{e['kind']} is on the back side; --view={e['view']} faces it")
    if loc:
        (out / "extrema.txt").write_text(
            f"# local ESP extrema on the surface (vertex beats every vertex within {EXT_R} Å), {len(loc)} found; "
            f"x y z in Å (mol.xyz frame); front = visible in the ESP pictures; drawn = front and of the expected sign "
            f"(minimum V < 0, maximum V > 0)\n"
            "# kind  V (a.u.)  V (kcal/mol)  nearest atom  x y z  front  drawn\n" + "".join(
                f"{e['kind']} {e['value']:+.5f} {e['value'] * 627.5095:+8.2f} {e['atom']} "
                f"{e['point'][0]:.3f} {e['point'][1]:.3f} {e['point'][2]:.3f} {'yes' if e['front'] else 'no'} "
                f"{'yes' if e['drawn'] else 'no'}\n" for e in loc),
            encoding="utf-8")
        nmin = sum(e["kind"] == "min" for e in loc)
        notes.append(f"local ESP extrema: {nmin} minima (cyan balls), {len(loc) - nmin} maxima (gold balls), "
                     f"{sum(not e['front'] for e in loc)} on the back side and "
                     f"{sum(e['front'] and not e['drawn'] for e in loc)} of unexpected sign (minimum V > 0 or maximum "
                     f"V < 0) not drawn; a vertex counts if it is lower (higher) than every surface vertex within {EXT_R} Å; "
                     f"all values in extrema.txt")
    if hbond_lines:
        notes.append("H-bonds drawn: " + (", ".join(f"{sym[h]}{h + 1}···{sym[a]}{a + 1} {np.linalg.norm(xyz[h] - xyz[a]):.2f} Å"
                                                for h, a in hb) or "none") + f" (H on N/O, acceptor > 3 bonds away, < {HB_CUT} Å)")
    cap.write_text(method_text(out) + "\n".join(notes) +
                   f"\nrendering: PyVista {pv.__version__}, VTK {'.'.join(map(str, pv.vtk_version_info))}\n", encoding="utf-8")
    print(f"wrote PNGs to {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("calc", help="geometry + DFT + ESP surface (minutes)")
    c.add_argument("input", help="SMILES string or .xyz file")
    c.add_argument("--name", required=True, help="run name; results go to runs/<name>/")
    c.add_argument("--charge", type=int, default=0, help="total charge (.xyz input only; SMILES carries its own)")
    c.add_argument("--opt", action="store_true", help="DFT geometry optimisation first (pip install geometric; 30-60 min)")
    c.add_argument("--force", action="store_true", help="recompute even if results exist")
    c.add_argument("--no-hbond", action="store_true", help="take the lowest-MMFF conformer with no intramolecular H-bond")
    c.add_argument("--d3", action="store_true", help="add D3(BJ) dispersion (pip install pyscf-dispersion); changes energies, not the ESP")
    c.add_argument("--solvent", choices=sorted(SOLVENTS), help="implicit solvent (IEF-PCM) for SCF, --opt and ESP (slower)")
    c.add_argument("--rerank", type=int, default=0, metavar="N",
                   help="DFT single points on the N lowest distinct MMFF conformers, continue with the lowest (PAM3: ~2 min each in gas phase)")
    c.add_argument("--orbitals", action="store_true", help="also write HOMO/LUMO cubes + energies; render then draws homo/lumo.png")
    c.add_argument("--spin", type=int, default=0, metavar="N",
                   help="N_alpha - N_beta (1 = doublet radical); N > 0 uses UKS, ESP from the total density")
    c.add_argument("--freq",action="store_true",
                   help="harmonic frequencies after the SCF/--opt; 0 imaginary = minimum (analytic Hessian: slow, hours for PAM3)")
    c.add_argument("--opt-conv",choices=sorted(OPT_CONV), default="gau",
                   help="--opt convergence: gau (geomeTRIC default) or qchem (gradient AND energy-or-displacement; for floppy chains)")
    c.add_argument("--charges", choices=["mk", "chelpg"],
                   help="ESP-fitted atomic charges (MK shells or CHelpG grid, total-charge constraint) -> charges.txt")
    c.add_argument("--nci", action="store_true",
                   help="RDG / sign(lambda2) rho cubes for NCI analysis; render then draws nci.png (PAM3: tens of minutes)")
    c.add_argument("--nci-step", type=float, metavar="BOHR",
                   help="with --nci: own NCI grid at this spacing (NCIPLOT ~0.1), atoms' box + 3 bohr; default the density grid")
    c.add_argument("--fukui", action="store_true",
                   help="condensed Fukui f+/f- (Mulliken) from UKS N+1/N-1 at the final geometry -> fukui.txt (closed shell only; two extra SCFs)")
    c.add_argument("--ir", action="store_true",
                   help="with --freq: IR intensities (finite-difference dipole derivatives, 6N extra SCFs) -> ir_spectrum.csv, ir.png")
    c.add_argument("--igm", action="store_true",
                   help="IGMH via Multiwfn (env MULTIWFN, default /root/multiwfn/*/Multiwfn_noGUI): delta-g_inter + sign(lambda2) rho cubes; render then draws igm.png")
    c.add_argument("--igm-frags", metavar="FRAGS",
                   help='with --igm: fragments, 1-based mol.xyz indices, e.g. "1-3;4-6"; default the covalently bonded molecules')
    c.add_argument("--uvvis", action="store_true",
                   help="TD-DFT UV-Vis (10 states, 6-31+G(d), FWHM 0.3 eV; gas phase, closed shell) -> uvvis.csv, uvvis.png")
    c.add_argument("--ref-level", action="store_true",
                   help=f"surface, ESP and analyses from one PBE0-D3(BJ)/{REF_BASIS} single point (SMD with --solvent), the level "
                        "checked against Gaussian 16; geometry, --freq, --ir stay at the run's level (PAM3: ~5x the SCF time)")
    r = sub.add_parser("render", help="PNGs from an existing run (seconds)")
    r.add_argument("name")
    r.add_argument("--style", choices=["rwb", "rainbow", "both"], default="both")
    r.add_argument("--limit", type=lambda s: [float(x) for x in s.split(",")],
                   help="colour limit in a.u.: one value for both styles, or rainbow,rwb e.g. 0.10,0.05 (default 0.06,0.03)")
    r.add_argument("--view", type=lambda s: s if s == "auto" else [float(x) for x in s.split(",")],
                   help="camera direction, e.g. --view=0,0,1, or auto (scores 600 directions: extrema, C=O, H-bonds, chain flat); "
                        "default: along the thinnest molecular axis")
    r.add_argument("--extrema", nargs="?", const=True, choices=["all"],
                   help="mark the most negative/positive ESP point (V_s,min/max) with values; --extrema all also marks every "
                        "local minimum (cyan) and maximum (gold) and lists them in extrema.txt")
    r.add_argument("--hbonds", action="store_true", help="draw intramolecular H-bonds as dashed lines")
    q = sub.add_parser("panel", help="rendered ESP maps side by side, one colour bar (seconds)")
    q.add_argument("names", nargs="+", help="run names, already rendered with the same --limit")
    q.add_argument("--labels", type=lambda s: s.split(","), help="panel titles, comma-separated, e.g. folded,extended")
    q.add_argument("--style", choices=["rwb", "rainbow"], default="rainbow")
    q.add_argument("--out", default="runs/panel.png")
    a = ap.parse_args()
    if a.cmd == "calc":
        calc(a.input, a.name, a.charge, a.opt, a.force, a.no_hbond, d3=a.d3, solvent=a.solvent, rerank=a.rerank,
             orbitals=a.orbitals, opt_conv=a.opt_conv, freq=a.freq, spin=a.spin, charges=a.charges, nci=a.nci, fukui=a.fukui, nci_step=a.nci_step, ir=a.ir, igm=a.igm, igm_frags=a.igm_frags, uvvis=a.uvvis, ref_level=a.ref_level)
    elif a.cmd == "panel":
        panel(a.names, a.labels, a.style, a.out)
    else:
        render(a.name, a.style, a.limit, a.view, extrema=a.extrema, hbond_lines=a.hbonds)
