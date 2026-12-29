"""`ensemble`: K conformers of one SMILES, each a normal `calc` run in runs/<name>/cNN/, then Boltzmann-weighted ESP statistics."""
import re, sys, traceback
from pathlib import Path
import numpy as np

from .constants import CONFS, HB_CUT
from .geometry import conformers, distinct_minima, fit_rmsd, hbonds, read_input, read_xyz, smiles_mol, xyz_text

KCAL = 627.5095          # Eh -> kcal/mol
R = 1.987204e-3          # gas constant, kcal/(mol K)
QRRHO = 100.0            # cm-1; Grimme 2012 damping between harmonic and free-rotor entropy (PySCF default)


def frame(m):
    """What defines a conformer's shape: every atom except H on C (methyl spins don't count, an O-H or N-H direction does).
    Returns those atom indices, their graph automorphisms (relabellings of equivalent atoms), and an equivalence-class
    number for every atom of m. Bond orders and charges are ignored, so both O of a carboxylate are equivalent."""
    from rdkit import Chem
    g = Chem.RWMol()
    for a in m.GetAtoms():
        b = Chem.Atom(a.GetAtomicNum())
        b.SetNoImplicit(True)
        g.AddAtom(b)
    for b in m.GetBonds():
        g.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    Chem.FastFindRings(g)
    site = list(Chem.CanonicalRankAtoms(g, breakTies=False))
    drop = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "H" and a.GetNeighbors() and a.GetNeighbors()[0].GetSymbol() == "C"]
    for a in m.GetAtoms():
        if a.GetSymbol() == "C":     # remember the H count, else CH2= and CH3- look alike once their H are gone
            g.GetAtomWithIdx(a.GetIdx()).SetIsotope(100 + a.GetTotalNumHs(includeNeighbors=True))
    for i in reversed(drop):
        g.RemoveAtom(i)
    perms = g.GetSubstructMatches(g, uniquify=False, maxMatches=20000)
    if len(perms) == 20000:
        print("WARNING: too many equivalent-atom relabellings; duplicates and symmetry factors may be wrong", file=sys.stderr)
    return [i for i in range(m.GetNumAtoms()) if i not in set(drop)], np.array(perms), site


def achiral(m):
    """True if the mirror image of the molecule is the same molecule (no stereocentres, or meso): its chiral conformers then
    come in mirror-image pairs of equal energy."""
    from rdkit import Chem
    a = Chem.RemoveHs(m)
    b = Chem.Mol(a)
    for x in b.GetAtoms():
        x.InvertChirality()
    return a.HasSubstructMatch(b, useChirality=True)


def shape_weight(p, perms, meso):
    """(copies, sigma): copies = 2 for a chiral shape of an achiral molecule (it and its mirror image are separate minima),
    sigma = rotations that map the shape onto itself. The shape's statistical weight is copies / sigma: gauche butane
    2/2 against anti 1/2, i.e. 2:1."""
    sigma = int((fit_rmsd(p, p, perms, 1) <= 0.1).sum())
    return (2 if meso and fit_rmsd(p, p, perms, -1).min() > 0.1 else 1), sigma


def gyration(m, x):
    """Mass-weighted radius of gyration (Å), all atoms."""
    w = np.array([a.GetMass() for a in m.GetAtoms()])
    return float(np.sqrt((w * ((x - w @ x / w.sum()) ** 2).sum(1)).sum() / w.sum()))


def search(m, spec, confs, path):
    """All distinct MMFF minima as [(coordinates, MMFF energy above the lowest, times found)], lowest first. Kept in path: a
    rerun, another --pick or a larger -k reuses the same numbering, even with another RDKit version."""
    tag = f"{spec} | {confs} conformers searched"
    if not path.exists():
        sym = [a.GetSymbol() for a in m.GetAtoms()]
        cids, e = conformers(m, confs)
        fr, perms, _ = frame(m)
        X = [m.GetConformer(c).GetPositions() for c in cids]
        picks, found = distinct_minima([x[fr] for x in X], e, perms)
        tmp = path.with_suffix(".tmp")       # renamed when complete, so a kill can't leave half a list
        tmp.write_text("".join(xyz_text(sym, X[i], f"{tag} | MMFF94 +{e[i] - e.min():.3f} kcal/mol | found {n} times")
                               for i, n in zip(picks, found)), encoding="utf-8")
        tmp.replace(path)
    L = path.read_text(encoding="utf-8").splitlines()
    n = m.GetNumAtoms() + 2
    if not L[1].startswith(tag + " |"):
        sys.exit(f"{path} is from another search ({L[1].split(' | MMFF')[0]}). Use another --name.")
    return [(np.array([r.split()[1:4] for r in L[k + 2:k + n]], float), *map(float, re.search(r"\+(\S+) kcal/mol \| found (\d+)", L[k + 1]).groups()))
            for k in range(0, len(L), n)]


def choose(minima, k, pick, window, fr, perms):
    """Indices of k minima. lowest: by MMFF energy. spread: the lowest, then repeatedly the one whose nearest already
    chosen shape is farthest away in RMSD (greedy max-min), among those within window kcal/mol of the lowest: without a
    window it picks strained outliers (PAM3: +10 to +14 kcal/mol) that get no weight."""
    if pick == "lowest":
        return list(range(min(k, len(minima))))
    P = [x[fr] for x, e, _ in minima if e <= window]
    out, near = [0], np.full(len(P), np.inf)
    while len(out) < min(k, len(P)):
        near = np.minimum(near, [fit_rmsd(p, P[out[-1]], perms).min() for p in P])
        near[out] = -1
        out.append(int(near.argmax()))
    return out


def free_energy(sym, xyz, e, cm, T, qrrho=True):
    """Gibbs energy (Eh, 1 atm) from an energy and the harmonic frequencies of method.txt (cm-1, unscaled), rigid rotor,
    WITHOUT the symmetry number: that is in shape_weight(), because PySCF's 1e-5 tolerance misses it on optimised geometries."""
    from types import SimpleNamespace
    from pyscf import gto
    from pyscf.data import nist
    from pyscf.hessian import thermo
    mol = gto.M(atom=list(zip(sym, map(tuple, xyz))), basis="sto-3g", verbose=0)   # only masses and coordinates are used
    au2cm = (nist.HARTREE2J / (nist.ATOMIC_MASS * nist.BOHR_SI ** 2)) ** .5 / (2 * np.pi) / nist.LIGHT_SPEED_SI * 1e-2
    r = thermo.thermo(SimpleNamespace(mol=mol, e_tot=e), np.asarray(cm) / au2cm, T, 101325, qrrho=qrrho, qrrho_freq0=QRRHO)
    return r["G_tot"][0] - R / KCAL * T * np.log(r["sym_number"][0])


def boltzmann(e, g, T):
    """Weights g exp(-e/RT) / sum, e in kcal/mol."""
    x = np.log(g) - np.asarray(e, float) / (R * T)
    w = np.exp(x - x.max())
    return w / w.sum()


def read_member(d, m, fr, perms, meso, site, T):
    """Everything the statistics need from one finished run folder."""
    import pyvista as pv
    from .surface import esp_extrema, esp_local_extrema
    t = (d / "method.txt").read_text(encoding="utf-8")
    sym, x = read_xyz(d / "mol.xyz")
    surf = pv.read(d / "surf.vtk")
    f = re.search(r"^frequencies \(cm-1\): (.+)", t, re.M)
    cm = [float(v) for v in f.group(1).split(",")] if f else None
    e = float(re.search(r"^SCF energy: (\S+)", t, re.M).group(1))
    bad = ["SCF not converged"] if "(converged: False)" in t else []
    copies, sigma = shape_weight(x[fr], perms, meso)
    sites = {}                                   # (class, kind) -> strongest local extremum of the expected sign
    for q in esp_local_extrema(surf, sym, x):
        k = (site[int(re.sub(r"\D", "", q["atom"])) - 1], q["kind"])
        if (q["value"] < 0) == (q["kind"] == "min"):
            sites.setdefault(k, q["value"])      # the list is sorted strongest first
    return dict(run=d.name, e=e, cm=cm, bad=bad, x=x, hb=hbonds(m, x), rg=gyration(m, x), copies=copies, sigma=sigma, sites=sites,
                ex=esp_extrema(surf, sym, x), level=re.search(r"computed at the (.+?) level with", t).group(1),
                **({"G": free_energy(sym, x, e, cm, T), "Grrho": free_energy(sym, x, e, cm, T, False)} if cm and min(cm) > 0 else {}))


def merge(runs, fr, perms):
    """One entry per distinct final minimum (same rule as the MMFF search), lowest energy first; 'same' lists the runs that
    ended in it. Without this, a minimum reached twice would count double in the averages."""
    picks, _ = distinct_minima([r["x"][fr] for r in runs], np.array([r["e"] for r in runs]) * KCAL, perms)
    out = [{**runs[i], "same": []} for i in picks]
    for i, r in enumerate(runs):
        if i not in picks:
            near = [u for u in out if abs(u["e"] - r["e"]) * KCAL <= 0.1]
            min(near, key=lambda u: fit_rmsd(r["x"][fr], u["x"][fr], perms).min())["same"].append(r["run"])
    return out


def report(m, spec, uniq, bad, missing, minima, picks, pick, window, confs, T, meso, site):
    """The text of ensemble.txt."""
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    g = np.array([u["copies"] / u["sigma"] for u in uniq])
    use_g = all("G" in u for u in uniq)
    dE = (np.array([u["e"] for u in uniq]) - min(u["e"] for u in uniq)) * KCAL
    en = dE
    if use_g:
        G, GR = (np.array([u[k] for u in uniq]) * KCAL for k in ("G", "Grrho"))
        en = G - G.min()
    w = boltzmann(en, g, T)
    shift = lambda grp, d: boltzmann(en + d * grp, g, T)
    one = [shift(np.arange(len(uniq)) == i, d) for i in range(len(uniq)) for d in (1, -1)]
    rgs = [gyration(m, x) for x, *_ in minima]
    lo, hi = min(rgs), max(rgs)
    ext = np.array([u["rg"] > (lo + hi) / 2 for u in uniq])
    flat = hi / lo < 1.05                         # all shapes equally big: the label would be noise
    mean = lambda v, w: (w @ v, np.sqrt(w @ (v - w @ v) ** 2))
    once = sum(n == 1 for *_, n in minima)
    out = [f"input: {spec}", f"level of theory: {uniq[0]['level']}; geometries as in each run's method.txt",
           f"search: {confs} RDKit/MMFF94 conformers -> {len(minima)} distinct minima, {once} of them found only once"
           + (" (many found once: the search is not complete, raise --confs)" if once > 0.2 * len(minima) and once > 1 else ""),
           f"picked: {len(picks)} by --pick {pick} ("
           + ("lowest MMFF94 energy" if pick == "lowest" else f"the lowest MMFF94 energy, then greedy max-min RMSD: each next one is the shape farthest from all chosen, within {window:g} kcal/mol of the lowest")
           + "); cNN = rank by MMFF94 energy in conformers.xyz"]
    for r in bad:
        out.append(f"WARNING: {r['run']} left out: {'; '.join(r['bad'])}")
    if missing:
        out.append(f"WARNING: INCOMPLETE, no result for {', '.join(missing)}: weights below ignore them; rerun the same command")
    out += [f"distinct final minima: {len(uniq)}" + (f" (merged: {'; '.join(u['run'] + ' = ' + ', '.join(u['same']) for u in uniq if u['same'])})" if any(u["same"] for u in uniq) else ""),
            "",
            f"weights at {T:g} K from " + (f"FREE ENERGIES dG: rigid rotor + harmonic frequencies (unscaled, at the level of the geometry) with quasi-RRHO entropy (Grimme 2012, {QRRHO:.0f} cm-1), 1 atm" if use_g
             else "ELECTRONIC ENERGIES dE (SCF, incl. D3 and solvation if used). These are not free energies: no zero-point, thermal or entropy terms"
                  + ("; free energies need --opt --freq with 0 imaginary modes in every conformer" if any(u["cm"] for u in uniq) else ""))]
    out += [f"weight = (mirror / sigma) exp(-{'dG' if use_g else 'dE'}/RT). mirror 2: a chiral shape whose mirror image is a second minimum of equal energy, counted"
            f" in the weight, not as an extra row" + ("" if meso else " (never here: the molecule itself is chiral)")
            + "; sigma: rotations mapping the shape onto itself (within 0.1 Å; C-H atoms ignored)",
            "size: " + (f"n/a, all minima of the search have nearly the same radius of gyration ({lo:.2f} to {hi:.2f} Å)" if flat else
                        f"extended if Rg > {(lo + hi) / 2:.2f} Å, the middle of the {lo:.2f} to {hi:.2f} Å found in the search, else folded"),
            f"H-bonds: intramolecular, H···N/O < {HB_CUT} Å", "",
            f"{'run':<5}{'dE':>7}" + (f"{'dG':>7}{'dG(RRHO)':>10}" if use_g else "") + f"{'mirror':>8}{'sigma':>6}{'weight':>8}{'+1 / -1 kcal/mol':>18}{'H-bonds':>9}{'Rg':>6}  "
            f"{'size':<9}{'V_min':>8} {'atom':<5}{'V_max':>8} {'atom':<5}"]
    for i, u in enumerate(uniq):
        out.append(f"{u['run']:<5}{dE[i]:7.2f}" + (f"{en[i]:7.2f}{GR[i] - GR.min():10.2f}" if use_g else "")
                   + f"{u['copies']:8d}{u['sigma']:6d}{w[i]:8.3f}{one[2 * i][i]:10.3f} / {one[2 * i + 1][i]:.3f}{u['hb']:9d}{u['rg']:6.2f}  "
                   + f"{'n/a' if flat else 'extended' if ext[i] else 'folded':<9}{u['ex'][0]['value']:8.4f} {u['ex'][0]['atom']:<5}{u['ex'][1]['value']:8.4f} {u['ex'][1]['atom']:<5}")
    out += ["(energies kcal/mol above the lowest; Rg Å; V a.u.; '+1 / -1': the weight if this conformer's energy alone is wrong by that much)", "",
            f"effective number of conformers 1/sum(w^2): {1 / (w ** 2).sum():.2f} of {len(uniq)} (mirror images not counted separately)"]
    for i, k in enumerate(("V_min", "V_max")):
        v = np.array([u["ex"][i]["value"] for u in uniq])
        a, sd = mean(v, w)
        r = [mean(v, x)[0] for x in one]
        out.append(f"{k}: weighted mean {a:+.4f} a.u. ({a * KCAL:+.1f} kcal/mol), weighted SD {sd:.4f}, range over conformers {v.min():+.4f} to {v.max():+.4f}; "
                   f"mean moves within {min(r):+.4f} to {max(r):+.4f} for a 1 kcal/mol error in any one energy")
    hb = np.array([u["hb"] > 0 for u in uniq])
    for name, grp in ([] if flat else [("extended", ext)]) + [("with an intramolecular H-bond", hb)]:
        if 0 < grp.sum() < len(uniq):
            out.append(f"population {name}: {w[grp].sum():.3f}; {shift(grp, 1)[grp].sum():.3f} / {shift(grp, -1)[grp].sum():.3f} if the whole group is +1 / -1 kcal/mol off")
    out += ["", "ESP sites: strongest local surface extremum nearest to each atom, or group of equivalent atoms; minima < 0 and maxima > 0 only. "
            "Mean and SD over the conformers that have the site ('seen': their summed weight)",
            f"{'site':<26} {'kind':<5}{'seen':>6}{'mean':>9}{'SD':>8}{'lowest':>9}{'highest':>9}"]
    rows = []
    for c, kind in {k for u in uniq for k in u["sites"]}:
        has = np.array([(c, kind) in u["sites"] for u in uniq])
        v, x = np.array([u["sites"][c, kind] for u in uniq if (c, kind) in u["sites"]]), w[has] / w[has].sum()
        a, sd = mean(v, x)
        rows.append((kind == "max", -abs(a), f"{','.join(f'{s}{i + 1}' for i, s in enumerate(sym) if site[i] == c):<26} {kind:<5}{w[has].sum():6.2f}{a:+9.4f}{sd:8.4f}{v.min():+9.4f}{v.max():+9.4f}"))
    out += [r[2] for r in sorted(rows)]
    out += ["", "What these numbers cannot show:",
            f"- Sampling: only {len(uniq)} of at least {len(minima)} minima. A shape the search missed or that was not picked has weight 0 here"
            + (", and --pick spread chooses unusual shapes on purpose, so the averages describe this set, not the real population." if pick == "spread" else "."),
            "- Pre-selection: ranked by gas-phase MMFF94, which favours internal H-bonds; low-energy shapes in solution can be ranked too low to be picked.",
            "- Solvent, if used, is a continuum: no explicit H-bonds to water, which compete with the internal ones.",
            "- The DFT energies have no error bar. 1 kcal/mol is an assumed size, not an estimate; the +1/-1 columns show whether a conclusion survives it.",
            "- SD is the spread between conformers, not an uncertainty of the mean."]
    return "\n".join(out) + "\n"


def ensemble(spec, name, k=5, pick="lowest", window=6.0, temp=298.15, confs=CONFS, root="runs", opt=False, freq=False, **options):
    """Run calc() on k conformers of a SMILES (options go to calc) and write runs/<name>/ensemble.txt. Finished conformers
    are not recomputed, an interrupted one continues, so the same command resumes, or adds conformers with a larger k."""
    from .calc import calc
    spec, given, _ = read_input(spec)   # a 2D drawing becomes its SMILES
    if given:
        sys.exit("ensemble needs a SMILES or a 2D drawing (a file with 3D coordinates is one conformer)")
    if k < 2 or temp <= 0 or confs < 1:
        sys.exit("ensemble needs -k >= 2, --temp > 0 and --confs >= 1")
    if freq and not opt:
        sys.exit("ensemble --freq needs --opt: free energies are only defined at a minimum of the same level of theory")
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = smiles_mol(spec)
    if not AllChem.MMFFHasAllMoleculeParams(m):
        sys.exit(f"{spec}: MMFF94 has no parameters for it, so its conformers can't be ranked")
    out = Path(root) / name
    if (out / "method.txt").exists():
        sys.exit(f"{out} is a single calc run. Use another --name.")
    out.mkdir(parents=True, exist_ok=True)
    minima = search(m, spec, confs, out / "conformers.xyz")
    fr, perms, site = frame(m)
    picks = choose(minima, k, pick, window, fr, perms)
    if len(picks) < k:
        print(f"only {len(picks)} distinct minima to pick from, fewer than -k {k}")
    if len(picks) < 2:
        sys.exit("only one conformer found: use calc")
    sym, missing = [a.GetSymbol() for a in m.GetAtoms()], []
    for n, i in enumerate(picks, 1):
        run, start = f"c{i + 1:02d}", out / f"c{i + 1:02d}.xyz"
        if not start.exists():
            start.write_text(xyz_text(sym, minima[i][0], f"MMFF94 minimum {i + 1} of {spec}"), encoding="utf-8")
        print(f"--- conformer {n}/{len(picks)}: {out / run}", flush=True)
        try:
            calc(str(start), run, charge=Chem.GetFormalCharge(m), root=out, opt=opt, freq=freq, **options)
        except (Exception, SystemExit) as err:   # one failed conformer must not stop a night's work; wrong options must
            if isinstance(err, SystemExit) and "not converged after" not in str(err):
                raise
            traceback.print_exc()
            missing.append(run)
    meso = achiral(m)
    runs = [read_member(out / f"c{i + 1:02d}", m, fr, perms, meso, site, temp) for i in picks if f"c{i + 1:02d}" not in missing]
    good = [r for r in runs if not r["bad"]]
    if not good:
        sys.exit("no conformer finished with a converged result")
    uniq = merge(good, fr, perms)
    text = report(m, spec, uniq, [r for r in runs if r["bad"]], missing, minima, picks, pick, window, confs, temp, meso, site)
    (out / "ensemble.txt").write_text(text, encoding="utf-8")
    print(text)
    if missing:
        sys.exit(f"{out / 'ensemble.txt'} is incomplete: {', '.join(missing)} failed")
    return out
