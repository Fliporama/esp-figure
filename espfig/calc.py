"""`calc`: geometry, DFT, density surface with the ESP, optional analyses; writes runs/<name>/ and method.txt."""
import os, sys, time
from pathlib import Path
import numpy as np

from .constants import (B2A, H2EV, ISO, GRID, MARGIN, SOLV_NOTE, OPT_CONV, HB_CUT, LEVEL, REF_BASIS, UV_BASIS, MULTIWFN, SOLVENTS, PAM3, HEAVY_BASIS)
from .geometry import read_input, read_xyz, xyz_origin, xyz_text, hbonds, heavy_atoms, no_basis, no_radius, geometry
from .surface import read_cube, esp_at
from .analyses import (igm_fragments, run_nci, run_igm, run_charges, run_fukui, run_orbitals, run_freq, run_ir, run_uvvis)


def calc(spec, name, charge=None, opt=False, force=False, no_hbond=False, root="runs", d3=False, solvent=None, rerank=0,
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
    if nci_step is not None and not (nci and nci_step > 0):
        sys.exit("--nci-step needs --nci and a spacing > 0 (bohr)")
    if not name.strip(" .") or "/" in name or "\\" in name:   # "" would write into runs/ itself, "../x" outside it
        sys.exit(f"--name must be a plain folder name, got {name!r}; results go to runs/<name>/")
    smi, given, charge = read_input(spec, charge)   # smi: SMILES (also of a 2D drawing); given: 3D coordinates from a file
    out = Path(root) / name
    log = out / "method.txt"
    level = "B3LYP-D3(BJ)/6-31G(d)" if d3 else LEVEL
    heavy = heavy_atoms(given[0]) if given else []   # SMILES with Z > 36: refused in geometry()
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

    def check_start(start):   # same path, edited file: no finished or half-done run may stand in for the new geometry
        if not given or not start.exists():
            return
        old = [l.split() for l in start.read_text(encoding="utf-8").splitlines()[2:2 + len(given[0])]]
        if [r[0] for r in old] != given[0] or not np.allclose([[float(v) for v in r[1:4]] for r in old], given[1], atol=1e-4):
            sys.exit(f"{spec} is not the geometry {start} started from (file edited since?). Use another --name, or --force.")
    if log.exists() and not force:
        text = log.read_text(encoding="utf-8")
        first = text.splitlines()[0]
        if first != f"input: {spec}":
            sys.exit(f"{out} holds a different molecule ({first}). Use another --name, or --force.")
        if f"\ncharge: {charge}\n" not in text:
            sys.exit(f"{out} was computed with a different charge (not {charge}). Use another --name, or --force.")
        if f"level of theory: {level}," not in text:
            sys.exit(f"{out} was computed at a different level of theory (not {level}). Use another --name, or --force.")
        if ("\nanalysis level: " in text) != ref_level:
            sys.exit(f"{out} was computed with a different --ref-level setting. Use another --name, or --force.")
        if (f"--rerank {rerank})" not in text) if rerank else ("DFT re-ranking energies" in text):
            sys.exit(f"{out} was computed with a different --rerank setting. Use another --name, or --force.")
        # a recompute (for --orbitals/--freq) must not silently swap an optimised geometry for a draft one, or vice versa
        if ("optimised geometry (geomeTRIC)" in text) != opt or ("H-bond-free" in text) != no_hbond:
            sys.exit(f"{out} was computed with different --opt/--no-hbond settings. Use another --name, or --force.")
        check_start(out / ("opt_traj.xyz" if opt else "mol.xyz"))   # the first frame of the trajectory is the input
        if smi and smi != spec and f"read as {smi} " not in text:
            sys.exit(f"{spec} has changed since {out} was computed. Use another --name, or --force.")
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
    import pyscf, rdkit
    from pyscf import gto, dft
    from pyscf.tools import cubegen
    if not os.environ.get("PYSCF_TMPDIR"):    # scratch on disk: /tmp may be a RAM disk (7.7 GB in this WSL), and the
        pyscf.lib.param.TMPDIR = str(Path.home() / ".cache" / "esp-scratch")   # PAM3 DF Hessian needs > 9 GB of it
        Path(pyscf.lib.param.TMPDIR).mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    sym, xyz, charge, geo, rdm = geometry(spec, charge, no_hbond, top=rerank, spin=spin)
    frags = igm_fragments(igm_frags, sym, xyz[0] if rerank else xyz) if igm else None   # before any SCF: fail fast
    for option, on, basis in (("--ref-level", ref_level, REF_BASIS), ("--uvvis", uvvis, UV_BASIS)):   # 4p elements
        miss = no_basis(basis, sym) if on else []
        if miss:
            sys.exit(f"{option}: PySCF has no {basis} basis for {', '.join(miss)}")
    guess = ", ".join(no_radius(sym)) if solvent else ""
    if guess:
        print(f"WARNING: no van der Waals radius for {guess} in PySCF's solvent model; 2.0 Å assumed", file=sys.stderr)
    out.mkdir(parents=True, exist_ok=True)   # only now: refused input leaves no empty run folder
    src = xyz_origin(spec)   # (run, level) of an optimised mol.xyz input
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
        check_start(traj)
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
    nci_line = run_nci(mol, dm, out, nci_step) if nci else ""
    pts = surf.points / B2A
    V = esp_at(mol, dm, pts)
    surf.point_data["esp"] = V
    surf.save(out / "surf.vtk")
    orb = nci_line
    for k in ("dg_inter.cube", "igm_sl2rho.cube", "wfn.molden", "igm.png"):   # none that this method.txt doesn't describe
        (out / k).unlink(missing_ok=True)
    if igm:
        orb += run_igm(mf, sym, xyz, frags, igm_frags is not None, out)
    (out / "charges.txt").unlink(missing_ok=True)   # method.txt is rewritten: no charges file it doesn't describe
    if charges:
        orb += run_charges(charges, mol, dm, sym, xyz, charge, alevel, out)
    (out / "fukui.txt").unlink(missing_ok=True)
    if fukui:
        orb += run_fukui(mf, scf, build, sym, xyz, charge, alevel, ref_level, out)
    if orbitals:
        orb += run_orbitals(mol, mf, out)
    if freq:
        text, freqs, modes = run_freq(mol_g, mf_g, opt, src, level)
        orb += text
    for k in ("ir_spectrum.csv", "ir.png"):   # method.txt is rewritten: no spectrum it doesn't describe
        (out / k).unlink(missing_ok=True)
    if ir:
        orb += run_ir(mol_g, mf_g, scf_g, freqs, modes, sym, solvent, out)
    for k in ("uvvis.csv", "uvvis.png"):
        (out / k).unlink(missing_ok=True)
    if uvvis:
        orb += run_uvvis(mol, scf_g, sym, charge, d3, out)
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
    homo = mf.mo_energy[mf.mo_occ > 0].max() * H2EV   # same expression for RKS and UKS (alpha and beta rows)
    if charge < 0 and not solvent and homo > 0:
        warn = (f"gas-phase anion with its HOMO above zero ({homo:+.2f} eV): the extra electron is not bound at this level and "
                "only held by the finite basis, so the ESP map depends on the basis set; use --solvent water")
        print(f"WARNING: {warn}", file=sys.stderr)
        disp += f"\nWARNING: {warn}"
    if solvent:
        ws = mf_g.with_solvent
        disp += (f"\nsolvent: implicit {solvent}, IEF-PCM eps {ws.eps} (PySCF; default vdW radii x {ws.vdw_scale}, "
                 + (f"WARNING: no tabulated radius for {guess}, 2.0 Å assumed, " if guess else "") +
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
