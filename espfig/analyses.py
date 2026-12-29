"""Optional analyses of calc() (--nci --igm --charges --fukui --orbitals --freq --ir --uvvis). Each run_*
writes its own files into the run folder, returns its lines for method.txt, and puts its numbers (for results.json) into rec."""
import os, re, sys
from pathlib import Path
import numpy as np

from .constants import (B2A, GRID, MARGIN, H2EV, FREQ_NOISE, IR_SCALE, IR_FWHM, IR_STEP, IR_KM, REF_BASIS, MK_RADII, MK_SHELLS,
                        MK_DENSITY, CHELPG_RADII, CHELPG_STEP, CHELPG_SHELL, NCI_S, NCI_RHO, NCI_LIM,
                        UV_BASIS, UV_FWHM, EV2CM, MULTIWFN, IGM_EXT, IGM_STEP, PAM3)
from .geometry import mol_from_xyz, bond_list, geometry
from .surface import esp_at
from .figures import render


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


def run_nci(mol, dm, out, rec, nci_step=None, grid=GRID):
    """--nci: writes rdg.cube and sl2rho.cube; returns the method.txt line."""
    from pyscf.tools import cubegen
    # Johnson et al. 2010 NCI index, on the dens.cube grid, from analytic AO 1st/2nd derivatives
    from pyscf.dft import numint
    # default: the dens.cube grid (sanity contract); --nci-step: own grid, atoms' box + 3 bohr, like NCIPLOT
    cube = (cubegen.Cube(mol, grid, grid, grid, margin=MARGIN) if nci_step is None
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
    n = [cube.nx, cube.ny, cube.nz]
    rec["nci"] = {"grid": n, "spacing_bohr": np.diag(cube.box) / (np.array(n) - 1), "origin_bohr": cube.boxorig}
    nci_line = (f"NCI: rdg.cube (reduced density gradient s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3))) and sl2rho.cube "
                f"(sign(lambda2) rho, a.u.) on "
                + (f"the density grid (spacing up to {np.diag(cube.box).max() / (grid - 1):.2f} bohr; NCIPLOT uses ~0.1, "
                   f"so weak lobes may look blocky)" if nci_step is None else
                   f"its own grid ({cube.nx}x{cube.ny}x{cube.nz}, spacing {nci_step} bohr, atoms' box + 3.0 bohr)")
                + f", analytic AO derivatives; nci.png: s = {NCI_S} where "
                f"rho < {NCI_RHO} a.u., coloured by sign(lambda2) rho on +/-{NCI_LIM} a.u. (Johnson et al. 2010)\n")
    return nci_line


def run_igm(mf, sym, xyz, frags, given, out, rec):
    """--igm: writes dg_inter.cube and igm_sl2rho.cube; returns the method.txt line. given: fragments came from --igm-frags."""
    # IGMH (Lu & Chen 2022) by Multiwfn from a molden export: main menu 20 -> 11, prompts as in the sanity docstring
    import glob, resource, subprocess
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
    rec["igm"] = {"fragments": frags, "delta_g_inter_integral_au": float(integ.group(1)), "grid_spacing_bohr": IGM_STEP,
                  "multiwfn_version": ver and ver.group(1)}
    return (f"IGM: IGMH (IGM on a Hirshfeld partition of this run's density; Lu & Chen, J. Comput. Chem. 43, 539 (2022)) by "
            f"Multiwfn {ver.group(1) if ver else '(version not found)'} noGUI from wfn.molden; fragments {frags} "
            f"(1-based, mol.xyz order; {'given' if given else 'covalently bonded molecules'})"
            + (f"; WARNING: fragments covalently bonded to each other ({', '.join(cross)}), so delta-g_inter also shows "
               f"those covalent bonds, not only noncovalent contacts" if cross else "") + f"; grid all "
            f"atoms + {IGM_EXT} bohr (Multiwfn rounds the point count, so one side may reach ~0.3 bohr less), spacing {IGM_STEP} bohr; Integral of delta-g_inter: {integ.group(1)} a.u.; "
            f"dg_inter.cube (delta-g_inter, interfragment only) and igm_sl2rho.cube (sign(lambda2) rho); Multiwfn must be "
            f"cited (Lu & Chen, J. Comput. Chem. 33, 580 (2012); Lu, J. Chem. Phys. 161, 082503 (2024))\n")


def run_charges(charges, mol, dm, sym, xyz, charge, alevel, out, rec):
    """--charges: writes charges.txt; returns the method.txt lines."""
    # same ESP (nuclei + density of this run) at MK / CHelpG points, fitted by constrained least squares
    cp, note = fit_points(charges, sym, xyz)
    q, rrms = fit_charges(cp, esp_at(mol, dm, cp / B2A), xyz, charge)
    cname = {"mk": "MK", "chelpg": "CHelpG"}[charges]
    rec["atomic_charges"] = {"scheme": cname, "charges_e": q, "fit_points": len(cp), "relative_rms_error": rrms}
    how = (f"{len(MK_SHELLS)} shells at {'/'.join(map(str, MK_SHELLS))} x radius, {MK_DENSITY} points per Å²"
           if charges == "mk" else f"{CHELPG_STEP} Å cubic grid, outside the radii and within {CHELPG_SHELL} Å of them")
    (out / "charges.txt").write_text(f"# {cname} ESP-fitted charges (e), {alevel}; atom index (0-based, mol.xyz order), "
                                     "element, charge\n" + "".join(f"{i} {s} {x:.6f}\n" for i, (s, x) in enumerate(zip(sym, q))),
                                     encoding="utf-8")
    return (f"atomic charges: {cname} (ESP fit, {how}, {len(cp)} fit points; radii {note}; sum constrained to the "
            f"total charge, no restraints, so not RESP; charges.txt)\nESP fit RRMS: {rrms:.4f}\n")


def run_fukui(mf, scf, build, sym, xyz, charge, alevel, ref_level, out, rec):
    """--fukui: writes fukui.txt (not if an SCF failed); returns the method.txt line."""
    # vertical N+1 / N-1 doublets at this geometry, same level; condensed with Mulliken populations
    q0, qi, s2, how, bad = mf.mulliken_pop(verbose=0)[1], {}, {}, {}, []
    d0 = mf.make_rdm1() / 2
    for dq, k in ((-1, "N+1"), (1, "N-1")):   # charge -1 = N+1 electrons (anion); keep only populations, not the SCF
        f, how[k] = fukui_scf(scf, build(xyz, charge + dq, 1), np.array((d0, d0)))   # array: PCM rejects a tuple
        if not f.converged:
            bad.append(f"{k} (charge {charge + dq})")
            continue
        qi[k], s2[k] = f.mulliken_pop(verbose=0)[1], f.spin_square()[0]
    rec["fukui"] = None
    if bad:   # keep the main results; no fukui.txt, so the run is not cached as done and a rerun retries
        print(f"WARNING: --fukui: the {' and '.join(bad)} UKS SCF did not converge; no Fukui values written", file=sys.stderr)
        return (f"Fukui: not computed: the {' and '.join(bad)} UKS SCF did not converge (tried: start from the neutral "
                f"density, then level shift 0.3, then second-order SCF)\n")
    fp, fm = q0 - qi["N+1"], qi["N-1"] - q0   # p = Z - q
    (out / "fukui.txt").write_text(f"# condensed Fukui functions (Mulliken), {alevel}; atom index (0-based, mol.xyz order), "
                                   "element, f+ (nucleophilic attack), f- (electrophilic attack); Mulliken-condensed "
                                   "values can be slightly negative (basis artefact), rank sites by the large ones\n" +
                                   "".join(f"{i} {s} {a:.6f} {b:.6f}\n" for i, (s, a, b) in enumerate(zip(sym, fp, fm))),
                                   encoding="utf-8")
    rec["fukui"] = {"condensation": "Mulliken", "f_plus": fp, "f_minus": fm, "spin_square": s2}
    cont = [k for k in s2 if abs(s2[k] - 0.75) > 0.075]
    if cont:
        print(f"WARNING: Fukui {' and '.join(cont)} <S^2> off by > 10 %: spin contamination", file=sys.stderr)
    return (f"Fukui: f+ = p(N+1) - p(N), f- = p(N) - p(N-1), Mulliken-condensed; N+-1 as UKS doublets at this geometry "
            f"(vertical, same level; SCF: {how['N+1']} (N+1) / {how['N-1']} (N-1)), <S^2> {s2['N+1']:.4f} (N+1) / {s2['N-1']:.4f} (N-1), pure doublet 0.7500"
            f"{'; WARNING: spin contamination > 10 % in ' + ' and '.join(cont) if cont else ''}; "
            + (f"{REF_BASIS} has diffuse functions for the anion's extra electron" if ref_level else "f+ is basis-limited "
               "(6-31G(d) has no diffuse functions, so the anion's extra electron is squeezed onto the molecule)")
            + "; fukui.txt\n")


def run_orbitals(mol, mf, out, rec, grid=GRID):
    """--orbitals: writes homo.cube and lumo.cube; returns the method.txt lines."""
    from pyscf.tools import cubegen
    # closed-shell RKS: HOMO = nelectron//2 - 1; same grid as the density cube
    h = mol.nelectron // 2 - 1
    rec["orbitals"] = {"homo_ev": mf.mo_energy[h] * H2EV, "lumo_ev": mf.mo_energy[h + 1] * H2EV}
    for k, i in (("homo", h), ("lumo", h + 1)):
        cubegen.orbital(mol, str(out / f"{k}.cube"), mf.mo_coeff[:, i], nx=grid, ny=grid, nz=grid, margin=MARGIN)
    return f"HOMO: {mf.mo_energy[h] * H2EV:.4f} eV\nLUMO: {mf.mo_energy[h + 1] * H2EV:.4f} eV\n"


def run_freq(mol_g, mf_g, opt, src, level, rec):
    """--freq: returns the method.txt lines, the frequencies (cm-1, ascending) and the normal modes in that order."""
    # analytic Hessian (incl. D3/PCM terms of mf); translations/rotations projected out, imaginary -> negative
    from pyscf.hessian import thermo
    ha = thermo.harmonic_analysis(mol_g, mf_g.Hessian().kernel(), imaginary_freq=False)
    order = np.argsort(ha["freq_wavenumber"])
    f = ha["freq_wavenumber"][order]
    rec["frequencies"] = {"harmonic_unscaled_cm-1": f, "imaginary_raw_count": (f < 0).sum()}   # imaginary: negative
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
    text = (f"frequencies (cm-1): {', '.join(f'{x:.1f}' for x in f)}\nimaginary frequencies: {int((f < 0).sum())}"
            f" (raw count of negative harmonic modes, unscaled; {small} of them within {FREQ_NOISE} cm-1 of zero, "
            f"likely numerical noise on soft torsions; {int((f <= -FREQ_NOISE).sum())} clearly imaginary; "
            f"0 clearly imaginary = minimum{where})\n")
    return text, f, ha["norm_mode"][order]


def run_ir(mol_g, mf_g, scf_g, f, modes, sym, solvent, out, rec):
    """--ir: writes ir_spectrum.csv; returns the method.txt lines. f, modes: from run_freq."""
    # double-harmonic intensities: d(mu)/dx by central differences of the SCF dipole, projected on the modes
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
    I = IR_KM * (np.einsum("akx,iak->ix", dmu, modes) ** 2).sum(1)   # e^2/amu -> km/mol
    rec["ir"] = {"intensities_km_per_mol": I}   # order of frequencies
    x = np.arange(400.0, 4001.0)
    y = sum(i * (IR_FWHM / 2) ** 2 / ((x - IR_SCALE * v) ** 2 + (IR_FWHM / 2) ** 2) for v, i in zip(f, I) if v > 0)
    np.savetxt(out / "ir_spectrum.csv", np.c_[x, y], fmt="%.1f,%.6g", comments="",
               header=f"wavenumber (cm-1, scaled x {IR_SCALE:.3f}),intensity (sum of Lorentzians; peak height = band "
                      f"intensity in km/mol where bands do not overlap)")
    return (f"IR intensities (km/mol): {', '.join(f'{v:.2f}' for v in I)}\n"
            f"IR: harmonic frequencies and double-harmonic intensities (dipole derivatives by central differences, "
            f"step {h} bohr, {6 * len(sym)} SCFs){'; dipole of the solvated density, the continuum follows the vibration (equilibrium solvation), no cavity/local-field correction, so not directly comparable to gas-phase or measured solution intensities' if solvent else ''}; "
            f"scale factor {IR_SCALE:.3f} (NIST CCCBDB, B3LYP/6-31G*) applied to the plotted spectrum only, frequencies "
            f"above unscaled; Lorentzian FWHM {IR_FWHM:g} cm-1; imaginary modes left out; ir_spectrum.csv covers "
            f"400-4000 cm-1" + "".join(f"; band at {v:.1f} cm-1 ({i:.1f} km/mol) is {'below' if IR_SCALE * v < 400 else 'above'} it, not plotted"
                                       for v, i in zip(f, I) if v > 0 and not 400 <= IR_SCALE * v <= 4000) + "\n")


def uv_window_warning(ue, uf):
    """Text if the strongest band lies within one FWHM of the highest computed state, else "". Such a "peak" is where
    the calculation stopped, not an absorption maximum: PAM3 with 10 states gave 6.38 eV, top state 6.42 eV
    (2026-11-16), and its pi->pi* was never reached."""
    k = int(np.argmax(uf))
    if max(ue) - ue[k] > UV_FWHM:
        return ""
    return (f"WARNING: the strongest band ({ue[k]:.2f} eV, f {uf[k]:.4f}) is within {UV_FWHM} eV of the highest computed "
            f"state ({max(ue):.2f} eV): the states cut off above may be stronger, so it is not an absorption maximum; "
            f"raise --uvvis-states")


def run_uvvis(mol, scf_g, sym, charge, d3, ref_level, nstates, out, rec):
    """--uvvis: writes uvvis.csv (not if the SCF failed); returns the method.txt lines."""
    # vertical singlet excitations at this geometry; ground state recomputed in the diffuse basis
    from pyscf import gto
    gs = scf_g(gto.M(atom=[(s, tuple(r)) for s, r in zip(sym, mol.atom_coords())], unit="Bohr", charge=charge,
                   basis=UV_BASIS.lower().replace("(d)", "*"), verbose=0))
    rec["uvvis"] = None
    if not gs.converged:   # keep the main results (as Fukui does); no uvvis.csv, so a rerun retries
        print(f"WARNING: --uvvis: the {UV_BASIS} ground-state SCF did not converge; no UV-Vis written", file=sys.stderr)
        return f"UV-Vis: not computed: the {UV_BASIS} ground-state SCF did not converge\n"
    td = gs.TDDFT()   # full TD-DFT (RPA), not Tamm-Dancoff; density fitting as in the SCF
    td.nstates = nstates
    td.kernel()
    ue, uf = td.e * H2EV, td.oscillator_strength(gauge="length")
    warn = []
    if len(ue) == nstates:   # fewer: a tiny basis, every state is there
        warn.append(uv_window_warning(ue, uf))
    bad = int((~np.asarray(td.converged)).sum())
    if bad:
        warn.append(f"WARNING: {bad} of {len(ue)} states not converged")
    if not gs.stability(internal=False, external=True, return_status=True)[3]:   # RKS -> UKS: diradical-like
        warn.append("WARNING: the closed-shell ground state is unstable towards a spin-polarised one (triplet "
                    "instability): these excitation energies are not reliable")
    warn = [w for w in warn if w]
    for w in warn:
        print(f"{w[:9]}--uvvis: {w[9:]}", file=sys.stderr)
    sig = UV_FWHM / (2 * np.sqrt(np.log(2))) * EV2CM   # 1/e half-width, cm-1
    e = np.arange(1.0, ue.max() + 1.0, 0.01)   # whole last band; render greys out what lies beyond the highest state
    eps = sum(1.3062974e8 * b / sig * np.exp(-((e - a) * EV2CM / sig) ** 2) for a, b in zip(ue, uf))
    np.savetxt(out / "uvvis.csv", np.c_[e, 1239.84193 / e, eps], fmt="%.3f,%.2f,%.6g", comments="",
               header=f"energy (eV),wavelength (nm),molar absorptivity epsilon (L mol-1 cm-1); highest computed state "
                      f"{ue.max():.4f} eV ({len(ue)} states): above it states are missing")
    rec["uvvis"] = {"level": f"TD-DFT B3LYP/{UV_BASIS}", "excitation_energies_ev": ue, "oscillator_strengths": uf,
                    "state_converged": np.asarray(td.converged), "ground_state_hartree": gs.e_tot, "validated": False, "warnings": warn}
    return (f"excitation energies (eV): {', '.join(f'{x:.4f}' for x in ue)}\n"
            f"oscillator strengths: {', '.join(f'{x:.4f}' for x in uf)}\n"
            f"UV-Vis: TD-DFT (full, not Tamm-Dancoff) B3LYP/{UV_BASIS}, density fitting, {nstates} lowest singlet states, "
            f"vertical at this geometry (ground state recomputed in {UV_BASIS}, E {gs.e_tot:.8f} Eh"
            f"{' incl. D3, which does not change the excitations' if d3 else ''}; {'geometry stays' if ref_level else 'ESP and geometry stay'} in 6-31G(d)), "
            f"gas phase, length-gauge oscillator strengths; Gaussian broadening FWHM {UV_FWHM} eV in energy, epsilon = "
            f"1.3062974e8 f / sigma(cm-1) per band; only {len(ue)} states, so the spectrum is incomplete above "
            f"{ue.max():.2f} eV (below {1239.84193 / ue.max():.0f} nm; greyed out in uvvis.png); uvvis.csv; "
            f"unvalidated (no locked sanity check)"
            + "".join(f"; {w}" for w in warn) + "\n")
