"""Every fixed choice of the method and the figures, with its reason. Changing one changes published numbers."""
import os

B2A = 0.529177   # bohr -> Å
KCAL = 627.5095  # Hartree -> kcal/mol
UV_NOTE = "checked only on valence states of 3 small molecules, up to 0.5 eV off; not on Rydberg or charge-transfer states"   # tests/sanity/uvvis.py
ISO = 0.001      # density isovalue for the surface, a.u.
GRID = 100       # density grid points per axis
# ponytail: fixed point count, so spacing grows with molecule size; raise it (calc --grid) if big molecules look faceted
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
# IR_STEP: finite-difference step for the dipole derivatives (bohr). 1e-3 (until 2026-12-28) divided the SCF's leftover
# error by too little: HCN's two equal bends came out 35.17/33.74 km/mol (35.14 converged), weak bands up to 17 % off
IR_SCALE, IR_FWHM, IR_STEP = 0.960, 10.0, 1e-2
IR_KM = 974.88   # (e/sqrt(amu))^2 -> km/mol
ORB_ISO = 0.02   # orbital isovalue (a.u.) for the HOMO/LUMO pictures, a common GaussView-like choice
ORB_COLORS = ("#2e8b57", "#8e44ad")   # +/- phase: green/purple, so no one reads them as ESP red/blue
ORB_OPACITY = 0.3   # lower than the ESP surface (0.7): lobes in front must not tint the atoms' element colours
CONFS = 50       # conformers tried in the MMFF conformer search (SMILES input only)
HB_CUT = 2.5     # Å; H···N/O closer than this (and >3 bonds apart) counts as an intramolecular H-bond
LEVEL = "B3LYP/6-31G(d)"
# --ref-level: analysis single point at the level checked against Gaussian 16 + Multiwfn on acrylic acid (2026-11-16:
# ESP at their surface vertices MAE 0.03 kcal/mol). PySCF has no 6-311+G(d,p) for Sc-Kr.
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
MULTIWFN = os.path.abspath(os.path.expanduser(os.environ.get("MULTIWFN") or "~/multiwfn/*/Multiwfn_noGUI"))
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
          "F": "#90e050", "P": "#ff8000", "Si": "#f0c8a0", "Br": "#a62929", "B": "#ffb5b5",
          "Li": "#cc80ff", "Na": "#ab5cf2", "K": "#8f40d4", "Mg": "#8aff00", "Ca": "#3dff00", "Al": "#bfa6a6",
          "Fe": "#e06633", "Cu": "#c88033", "Zn": "#7d80b0", "Se": "#ffa100",
          # everything else .xyz input accepts, from Jmol's table (argbsCpk in org/jmol/c/PAL.java), checked 2026-12-28
          "Ga": "#c28f8f", "Ge": "#668f8f", "As": "#bd80e3", "Kr": "#5cb8d1", "Rb": "#702eb0", "Sr": "#00ff00",
          "Y": "#94ffff", "Zr": "#94e0e0", "Nb": "#73c2c9", "Mo": "#54b5b5", "Tc": "#3b9e9e", "Ru": "#248f8f",
          "Rh": "#0a7d8c", "Pd": "#006985", "Ag": "#c0c0c0", "Cd": "#ffd98f", "In": "#a67573", "Sn": "#668080",
          "Sb": "#9e63b5", "Te": "#d47a00", "I": "#940094", "Xe": "#429eb0", "Cs": "#57178f", "Ba": "#00c900",
          "La": "#70d4ff", "Hf": "#4dc2ff", "Ta": "#4da6ff", "W": "#2194d6", "Re": "#267dab", "Os": "#266696",
          "Ir": "#175487", "Pt": "#d0d0e0", "Au": "#ffd123", "Hg": "#b8b8d0", "Tl": "#a6544d", "Pb": "#575961",
          "Bi": "#9e4fb5", "Po": "#ab5c00", "At": "#754f45", "Rn": "#428296"}
