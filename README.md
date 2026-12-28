# esp-figure

Publication-quality molecule figures — ball-and-stick structures and
electrostatic potential (ESP) maps — **using only free software**.

Made for researchers on a limited budget who need a figure of the chemical
structure they work with for a paper or thesis, but don't have access to
paid packages like Gaussian + GaussView. One command does the quantum
chemistry; a second makes the images in seconds.

![Ball-and-stick, red-white-blue ESP and rainbow ESP of a polyacrylamide trimer](docs/esp_demo.png)

*Polyacrylamide trimer: structure, ESP (red-white-blue), ESP (rainbow).
Red = negative, blue = positive.*

## Install

New to the tool? Follow the short guide: [docs/guide.md](docs/guide.md).

Everything is free and comes from `pip`; nothing else has to be downloaded by hand,
except Multiwfn for the optional `--igm` (see below).
Needs Python 3.10 or newer on Linux (macOS should work but is not tested). **On Windows, use WSL** (PySCF does
not run natively on Windows): `wsl --install -d Ubuntu` in an admin PowerShell, reboot, then
do the rest inside Ubuntu.

```bash
sudo apt update && sudo apt install -y git python3-venv libegl1 libgl1 libxrender1    # Ubuntu/WSL; graphics libraries for the pictures
git clone https://github.com/Fliporama/esp-figure.git && cd esp-figure
python3 -m venv ~/esp-venv && source ~/esp-venv/bin/activate
pip install --prefer-binary -e .                         # the esp-figure command and everything it needs
python tests/test_water.py                               # ~1 min, should print "ok"
```

In a new terminal, run `source ~/esp-venv/bin/activate` again before using `esp-figure`.
To update: `git pull`, then the same `pip install` line. The graphics libraries are not optional for `render`: without
EGL it crashes with "Segmentation fault". No display is needed (a harmless `bad X server connection` or `libEGL`
warning may print).

**On a server or virtual machine**, `bash scripts/setup_linux.sh` does the last three steps, tests `calc` and `render` on
water and prints settings that suit the machine. It never uses `sudo`: if a system package is missing it prints the
command. Without admin rights `calc` still works; copy `runs/<name>/` to your own computer and `render` there.

**Big machines:** PySCF uses all cores and, by default, at most 4 GB of RAM (the rest goes
to scratch files, which is slow). For large jobs such as `--freq`, raise the limit
(in MB) and put scratch on a large local disk:

```bash
export OMP_NUM_THREADS=16              # cores per calculation, if you share the machine
export PYSCF_MAX_MEMORY=64000          # e.g. 64 GB
export PYSCF_TMPDIR=/path/to/big/disk  # default ~/.cache/esp-scratch
```

**Many calculations:** put one command per line in a text file and run
`python scripts/run_queue.py jobs.txt`. It runs them one after another, keeps a log of each, continues after a failure and
skips finished ones when started again. To keep it running after you log out, see the [guide](docs/guide.md).

## Use

```bash
# 1. Chemistry (minutes). Input: a SMILES string or an .xyz file.
esp-figure calc "C[C@@H](C(N)=O)C[C@H](C(N)=O)C[C@H](C)C(N)=O" --name pam3s

# 2. Figures (seconds). Re-run freely to change the look.
esp-figure render pam3s [--style rwb|rainbow|both] [--limit 0.06,0.03] [--view=x,y,z|auto]
```

`python esp_figure.py ...` in the repository folder is the same command. Results go to `runs/` in the folder you are in.

The example is a syndiotactic polyacrylamide trimer (~3 min on a laptop).
**Stereocentres must be specified** (`@`/`@@`): a SMILES like `CC(C(N)=O)CC(C(N)=O)CC(C)C(N)=O`
is refused, because RDKit would give every conformer a random configuration, and the
"lowest-energy conformer" would then compare different molecules.

Results go to `runs/<name>/`: `ball.png`, `rainbow_esp.png`, `rwb_esp.png`,
`method.txt` (level of theory, surface, colour limits, software versions, energies)
and, after `render`, `caption.txt` with a ready-to-use caption sentence.
`runs/` is not part of the repository: copy run folders yourself to move results
between machines.

For final figures, add `--opt` to `calc` to optimise the geometry with DFT
first (30–60 min for ~35 atoms). Without it, the geometry is a quick
force-field draft.

### Options

`calc` (run `esp-figure calc -h` for details):

| Option | What it does |
|---|---|
| `--opt` | DFT geometry optimisation (geomeTRIC); `--opt-conv qchem` for floppy chains. Restarts from `opt_traj.xyz` if interrupted |
| `--d3` | D3(BJ) dispersion; changes energies, not the ESP |
| `--solvent water` | implicit water (IEF-PCM) for the SCF, the optimisation and the ESP |
| `--ref-level` | surface, ESP and the analyses from one extra PBE0-D3(BJ)/6-311+G(d,p) single point (SMD with `--solvent`), the level checked against Gaussian 16; geometry, `--freq` and `--ir` stay at the run's level. Not for Br, ECP atoms or `--spin` |
| `--rerank N` | DFT single points on the N lowest force-field conformers; continue with the lowest |
| `--no-hbond` | start from the lowest conformer without an internal H-bond (extended shapes) |
| `--freq` | harmonic frequencies; 0 imaginary = true minimum (slow: hours and ~10 GB RAM for 35 atoms) |
| `--orbitals` | HOMO/LUMO surfaces and energies |
| `--charges mk\|chelpg` | ESP-fitted atomic charges → `charges.txt` |
| `--nci` (`--nci-step 0.1`) | non-covalent interaction (RDG) plot → `nci.png` |
| `--fukui` | condensed Fukui functions f+/f− → `fukui.txt` |
| `--ir` (with `--freq`) | IR spectrum: intensities from finite-difference dipole derivatives, frequencies scaled by 0.960 in the plot, Lorentzian FWHM 10 cm⁻¹ → `ir_spectrum.csv`, `ir.png` |
| `--igm` (`--igm-frags "1-3;4-6"`) | IGMH weak-interaction plot via **Multiwfn** (needs a manual install, see below) → `igm.png` |
| `--uvvis` | UV-Vis by TD-DFT: 10 singlet states, 6-31+G(d), Gaussian FWHM 0.3 eV → `uvvis.csv`, `uvvis.png`. **Unvalidated**; gas phase, closed shell only. 10 states cover only the lowest bands: check that the band you care about lies below the last state |
| `--spin N` | open-shell molecules (UKS), `.xyz` input only |
| `--charge Q` | total charge for `.xyz` input |

**Multiwfn for `--igm`:** download the Linux noGUI build from the Multiwfn website by hand (it has a CAPTCHA)
and unpack it so that `~/multiwfn/<version>/Multiwfn_noGUI` exists, or unpack it anywhere and point the
`MULTIWFN` environment variable at that file (e.g. `export MULTIWFN=/opt/multiwfn/Multiwfn_noGUI`; a glob works too). The file
must be executable (`chmod +x`). Details: `docs/multiwfn-nci-check.md`.
Every other option works without it.

Elements with Z > 36 (e.g. I) are supported from `.xyz` input with def2-SVP + ECP on
those atoms only. Ga, Ge, As, Se and Kr are supported from `.xyz` with 6-31G(d) (no ECP).

`render`: `--extrema` marks the ESP minimum and maximum; `--extrema all` also marks every local minimum (cyan) and
maximum (gold) on the surface, like Multiwfn, and lists them in `extrema.txt` (acrylic acid matches Multiwfn's 6 maxima
and 2 minima within 0.2 Å and 0.25 kcal/mol, `tests/test_extrema.py`). Minima above zero and maxima below zero are listed but not drawn. `--hbonds` draws H-bonds as
dashed lines, `--view auto` picks a camera direction.
`panel A B --labels a,b` puts several rendered runs side by side with one shared colour bar.

## Method

| Step | Choice |
|---|---|
| Geometry | Lowest of 50 RDKit conformers by MMFF94 (draft), or then B3LYP/6-31G(d) with `--opt` |
| Electronic structure | PySCF, B3LYP/6-31G(d), density fitting (optionally + D3(BJ), + PCM water) |
| Surface | Electron density isosurface, ρ = 0.001 a.u. |
| ESP | Computed exactly at each surface vertex |
| Rendering | PyVista, 1600×1000 PNG |

To compare molecules, render them all with the same `--limit`. Red is always
negative ESP, blue positive.

## Limitations — read before publishing

- **One conformer.** SMILES input is embedded as 50 conformers and the
  lowest MMFF94 energy one is used. In the gas phase that tends to be a folded
  shape with internal hydrogen bonds, which may not match the molecule in
  solution or in a solid. `--solvent water`, `--rerank` and `--no-hbond` help;
  for long flexible chains, build the shape you mean and supply it as `.xyz`.
- **Fixed level of theory** (B3LYP/6-31G(d), 5 spherical d functions): standard for
  figures like these. Energy differences of a few kcal/mol between conformers are
  within its error. Gaussian uses 6 Cartesian d functions by default, so absolute
  energies differ slightly from Gaussian's.
- **Laptop-sized.** ~35 atoms: minutes per single point, about an hour per optimisation,
  hours for frequencies. Large molecules (≳100 atoms) get slow and the surface may look faceted.
- Validated against Gaussian 16 + Multiwfn on acrylic acid (`ref/validate_acrylic.txt`): at the same level
  (PBE0-D3(BJ)/6-311+G(d,p)/SMD) the surface ESP agrees to 0.03 kcal/mol on average. The default level is
  cheaper: in water (`--d3 --solvent water`) ESP extrema come out ~10 % weaker than that reference level, in the
  gas phase ~20 %. Use `--solvent water` for anything about aqueous systems, and add `--ref-level` for final
  numbers: `calc --ref-level --solvent water` reproduces the Gaussian extrema within 0.4 % (`tests/test_reflevel.py`). UV-Vis has no sanity check at all;
  IR and IGM in solvent are untested.

## Code and tests

`esp_figure.py` is the command and re-exports the public functions of the package `espfig/`: `constants.py` (every fixed
choice of the method, with its reason), `geometry.py` (input, conformers, H-bonds), `calc.py` (the DFT run and
`method.txt`), `surface.py` (surface, ESP, extrema), `analyses.py` (`--freq`, `--ir`, `--nci`, `--igm`, `--charges`, ...),
`figures.py` (`render`, `panel`) and `cli.py` (options).

`tests/test_*.py` test the features and `tests/sanity/*.py` check against reference numbers (Multiwfn NCI,
literature frequencies, IR intensities, ...). `python tests/run_all.py` runs them all (several hours, real DFT);
`python tests/run_all.py water extrema` runs only matching ones.

## Citing

If you use this in a paper, please cite the software that does the real work:
[PySCF](https://pyscf.org/about.html#how-to-cite),
[RDKit](https://www.rdkit.org),
[PyVista](https://docs.pyvista.org/getting-started/authors.html#citing-pyvista),
[geomeTRIC](https://github.com/leeping/geomeTRIC) if you used `--opt`,
[simple-dftd3](https://github.com/dftd3/simple-dftd3) if you used `--d3`,
and Multiwfn (Lu & Chen, J. Comput. Chem. 33, 580 (2012); Lu, J. Chem. Phys. 161, 082503 (2024))
plus IGMH (Lu & Chen, J. Comput. Chem. 43, 539 (2022)) if you used `--igm`.

## License

MIT — see [LICENSE](LICENSE).
