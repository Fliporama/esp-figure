"""ESP figures in two stages: `calc` does the chemistry once, `render` makes PNGs in seconds.

  python esp_figure.py calc "C[C@@H](C(N)=O)C[C@H](C(N)=O)C[C@H](C)C(N)=O" --name pam3 [--charge 0] [--opt] [--d3] [--solvent water] [--rerank 5] [--orbitals] [--charges mk|chelpg] [--nci] [--fukui] [--force]
  (after `pip install .` the same command is: esp-figure calc ...)
  (SMILES must specify all stereo; that one is the syndiotactic PAM trimer, esp_figure.PAM3)
  python esp_figure.py render pam3 [--style rwb|rainbow|both] [--limit 0.06] [--view=x,y,z] [--extrema [all]] [--hbonds]
  python esp_figure.py compare pam3_fold pam3_ext [--out runs/compare.md]

Results live in runs/<name>/: mol.xyz, dens.cube, surf.vtk (with ESP), method.txt, results.json,
and after render: ball.png, <style>_esp.png, caption.txt (+ homo/lumo .cube/.png with --orbitals).
"""
import argparse

from .constants import CONFS, GRID, OPT_CONV, REF_BASIS, MULTIWFN, SOLVENTS, PAM3, UV_STATES
from .calc import calc
from .ensemble import ensemble
from .figures import panel, render
from .records import compare


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("calc", help="geometry + DFT + ESP surface (minutes)")
    c.add_argument("input", help="SMILES string, or .xyz, .mol, .sdf or .cdxml file (one molecule; a 2D drawing gets a generated conformer)")
    c.add_argument("--name", required=True, help="run name; results go to runs/<name>/")
    c.add_argument("--charge", type=int, help="total charge for .xyz input (default 0); the other inputs carry their own")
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
                   help="IGMH via Multiwfn (env MULTIWFN, default ~/multiwfn/*/Multiwfn_noGUI): delta-g_inter + sign(lambda2) rho cubes; render then draws igm.png")
    c.add_argument("--igm-frags", metavar="FRAGS",
                   help='with --igm: fragments, 1-based mol.xyz indices, e.g. "1-3;4-6"; default the covalently bonded molecules')
    c.add_argument("--uvvis", action="store_true",
                   help="TD-DFT UV-Vis (10 states, 6-31+G(d), FWHM 0.3 eV; gas phase, closed shell) -> uvvis.csv, uvvis.png")
    c.add_argument("--uvvis-states", type=int, default=UV_STATES, metavar="N",
                   help=f"with --uvvis: number of singlet states (default {UV_STATES}); raise it if calc warns that the "
                        "strongest band sits at the top of the computed window")
    c.add_argument("--ref-level", action="store_true",
                   help=f"surface, ESP and analyses from one PBE0-D3(BJ)/{REF_BASIS} single point (SMD with --solvent), the level "
                        "checked against Gaussian 16; geometry, --freq, --ir stay at the run's level (PAM3: ~5x the SCF time)")
    c.add_argument("--grid", type=int, default=GRID, metavar="N",
                   help=f"points per axis of the density, orbital and default NCI grids (default {GRID}); finer for big molecules")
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
    r.add_argument("--labels", nargs="?", const=True, choices=["heavy"],
                   help="write element + number (as in mol.xyz) at the atoms in front; --labels heavy: no hydrogens")
    r.add_argument("--opacity", type=float, default=0.7, help="ESP surface opacity, 0-1 (default 0.7; 1 hides the molecule)")
    r.add_argument("--size", type=int, default=1600, metavar="PX",
                   help="picture width in pixels, height 5/8 of it, everything scaled in proportion (default 1600)")
    r.add_argument("--text", type=float, default=1.0, metavar="FACTOR",
                   help="text size factor; 1.6 gives ~6 pt colour-bar numbers in a one-column (85 mm) figure")
    r.add_argument("--transparent", action="store_true", help="transparent instead of white background (.png with alpha)")
    r.add_argument("--html", action="store_true",
                   help="also write esp.html: the map in 3D (rotate, zoom, ESP value under the pointer), one offline file of ~1-2 MB")
    r.add_argument("--movie", action="store_true", help="also write <style>_movie.gif: one full turn, looping (~1 min per style)")
    q = sub.add_parser("panel", help="rendered ESP maps side by side, one colour bar (seconds)")
    q.add_argument("names", nargs="+", help="run names, already rendered with the same --limit")
    q.add_argument("--labels", type=lambda s: s.split(","), help="panel titles, comma-separated, e.g. folded,extended")
    q.add_argument("--style", choices=["rwb", "rainbow"], default="rainbow")
    q.add_argument("--out", default="runs/panel.png")
    q.add_argument("--same-scale", action="store_true", help="draw every molecule at the same scale, with a scale bar in Å")
    q.add_argument("--cols", type=int, choices=range(1, 7), metavar="N", help="panels per row (default: all in one row)")
    m = sub.add_parser("compare", help="energies, ESP extrema, dipole, H-bonds of finished runs in one Markdown table (seconds)")
    m.add_argument("names", nargs="+", help="two or more run names")
    m.add_argument("--out", default="runs/compare.md")
    e = sub.add_parser("ensemble", help="calc on several conformers of one SMILES + Boltzmann-weighted ESP statistics (resumable)")
    e.add_argument("input", help="SMILES string")
    e.add_argument("--name", required=True, help="results go to runs/<name>/: ensemble.txt, and one calc run per conformer in cNN/ (render <name>/cNN works)")
    e.add_argument("-k", type=int, default=5, help="number of conformers (default 5); a larger -k later only computes the new ones")
    e.add_argument("--pick", choices=["lowest", "spread"], default="lowest",
                   help="lowest: the k lowest MMFF94 energies; spread: k shapes as different as possible (greedy max-min RMSD) within --window")
    e.add_argument("--window", type=float, default=6.0, metavar="KCAL", help="with --pick spread: highest MMFF94 energy above the lowest (default 6)")
    e.add_argument("--confs", type=int, default=CONFS, metavar="N",
                   help=f"conformers embedded in the MMFF94 search (default {CONFS}; floppy molecules need hundreds, takes seconds to minutes)")
    e.add_argument("--temp", type=float, default=298.15, metavar="K", help="temperature of the Boltzmann weights (default 298.15)")
    e.add_argument("--opt", action="store_true", help="as in calc, for every conformer; those that end in the same minimum count once")
    e.add_argument("--opt-conv", choices=sorted(OPT_CONV), default="gau", help="as in calc")
    e.add_argument("--freq", action="store_true", help="as in calc (needs --opt): weights from quasi-RRHO free energies instead of electronic energies")
    e.add_argument("--d3", action="store_true", help="as in calc")
    e.add_argument("--solvent", choices=sorted(SOLVENTS), help="as in calc")
    e.add_argument("--ref-level", action="store_true", help="as in calc")
    a = ap.parse_args()
    if a.cmd == "calc":
        calc(a.input, a.name, a.charge, a.opt, a.force, a.no_hbond, d3=a.d3, solvent=a.solvent, rerank=a.rerank,
             orbitals=a.orbitals, opt_conv=a.opt_conv, freq=a.freq, spin=a.spin, charges=a.charges, nci=a.nci, fukui=a.fukui, nci_step=a.nci_step, ir=a.ir, igm=a.igm, igm_frags=a.igm_frags, uvvis=a.uvvis, ref_level=a.ref_level, grid=a.grid, uvvis_states=a.uvvis_states)
    elif a.cmd == "ensemble":
        ensemble(a.input, a.name, a.k, a.pick, a.window, a.temp, a.confs, opt=a.opt, freq=a.freq, opt_conv=a.opt_conv, d3=a.d3,
                 solvent=a.solvent, ref_level=a.ref_level)
    elif a.cmd == "panel":
        panel(a.names, a.labels, a.style, a.out, same_scale=a.same_scale, cols=a.cols)
    elif a.cmd == "compare":
        compare(a.names, a.out)
    else:
        render(a.name, a.style, a.limit, a.view, extrema=a.extrema, hbond_lines=a.hbonds, labels=a.labels, opacity=a.opacity,
               size=a.size, text=a.text, transparent=a.transparent, html=a.html, movie=a.movie)
