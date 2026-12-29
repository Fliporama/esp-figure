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

Everything is free and comes from `pip`; nothing else has to be downloaded by hand,
except Multiwfn for the optional `--igm` (see below).
Needs Python 3.10 or newer on Linux (macOS should work but is not tested). **On Windows, use WSL** (PySCF does
not run natively on Windows): `wsl --install -d Ubuntu` in an admin PowerShell, reboot, then
do the rest inside Ubuntu.

```bash
sudo apt update && sudo apt install -y git python3-venv libegl1 libgl1 libxrender1    # Ubuntu/WSL; graphics libraries for the pictures
git clone https://github.com/Fliporama/esp-figure.git && cd esp-figure
python3 -m venv ~/esp-venv && source ~/esp-venv/bin/activate
pip install --prefer-binary -e .                         # everything it needs, and the esp-figure command
python tests/test_water.py                               # ~1 min, should print "ok"
```

To update: `git pull`, then the same `pip install` line. No display is needed (a harmless `bad X server connection` or
`libEGL` warning may print).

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

## How to use

Two commands: `calc` does the chemistry once (minutes to hours), `render` makes the pictures (seconds) and can be repeated
freely. Run them in the `esp-figure` folder (after the install above, `esp-figure calc ...` is
the same command and works in any folder); in a new terminal, first run `source ~/esp-venv/bin/activate`. Keep the quotes
around a SMILES. The example is acrylic acid, the molecule this tool was checked on against Gaussian 16.

### 1. First figure

```bash
python esp_figure.py calc "C=CC(=O)O" --name acrylic_draft
python esp_figure.py render acrylic_draft --extrema
```

This is a draft: a force-field geometry in the gas phase. Everything is in `runs/acrylic_draft/`:

| File | Content |
|---|---|
| `ball.png` | ball-and-stick structure |
| `rainbow_esp.png`, `rwb_esp.png` | the ESP map in two colour styles; red = negative, blue = positive in both |
| `method.txt` | what was computed, how, and with which software versions |
| `caption.txt` | text for the figure caption |
| `surface.txt` | area, volume and ESP statistics of the surface, also per atom |
| `results.json` | all numbers of the run, for scripts |
| `mol.xyz` | the geometry, in Å |

`runs/` is not part of the repository: copy run folders yourself to move results between machines.

### 2. What you can put in

| Input | Example | Good to know |
|---|---|---|
| SMILES | `calc "C=CC(=O)O" --name a` | Write all stereocentres and double bonds (`@`, `@@`, `/`, `\`); unspecified ones are refused, because every conformer would be a random isomer |
| `.xyz` | `calc mol.xyz --name a --charge -1` | Coordinates are used as given; `--charge` is needed for ions. For radicals add `--spin 1` |
| `.mol`, `.sdf` | `calc mol.sdf --name a` | 3D coordinates are used as given (all H must be there); a 2D drawing gets a generated geometry |
| `.cdxml` (ChemDraw) | `calc drawing.cdxml --name a` | Always read as a drawing. Check the SMILES that `method.txt` says it was read as |

One molecule per run. Salts and complexes need 3D coordinates: a SMILES with `.` is refused, because it doesn't say where
the parts sit. Elements: H C N O F Si P S Cl Br from any input; Ga, Ge, As, Se, Kr (6-31G(d)) and most elements heavier than Kr
(def2-SVP + ECP, on those atoms only) from 3D coordinates.

### 3. Choose a level

| Level | Options | Error of ESP minimum / maximum | Use it for |
|---|---|---|---|
| Draft | none | −22 % / −19 % | checking the input, choosing a view |
| Standard | `--opt --d3 --solvent water` | −8 % / −9 % | showing where a molecule is negative or positive |
| Final | standard first, then `--ref-level` on that geometry | within 0.4 % | numbers you quote |

The errors are for **one molecule**, acrylic acid in water at a fixed geometry, against PBE0-D3(BJ)/6-311+G(d,p)/SMD in Gaussian 16
(`ref/validate_acrylic.txt`). Starting from the SMILES instead, so with our own geometry, the final level was
within 2.6 %. Expect the same trend for yours, not the same numbers. For a gas-phase study leave out `--solvent`.

```bash
python esp_figure.py calc "C=CC(=O)O" --name acrylic --rerank 3 --opt --d3 --solvent water
python esp_figure.py calc runs/acrylic/mol.xyz --name acrylic_final --d3 --solvent water --ref-level
python esp_figure.py render acrylic_final --limit 0.11,0.055 --extrema all
```

`--rerank 3` compares the three best force-field shapes with DFT first. If `--opt` is interrupted, repeat the same command: it
continues from the last step.

### 4. Compare molecules

Use the same `calc` options and the same `--limit` for all of them. `--limit 0.11,0.055` means ±0.11 a.u. for rainbow and ±0.055 a.u. for
red-white-blue; choose it a little above the largest value in the `ESP range on surface` lines of the `method.txt` files.

```bash
python esp_figure.py calc "C=CC(N)=O" --name acrylamide --rerank 3 --opt --d3 --solvent water
python esp_figure.py calc runs/acrylamide/mol.xyz --name acrylamide_final --d3 --solvent water --ref-level
python esp_figure.py render acrylamide_final --limit 0.11,0.055 --extrema all
python esp_figure.py panel acrylic_final acrylamide_final --labels "acrylic acid,acrylamide" --out runs/compare.png
```

### 5. Check before you publish

In `method.txt`:
- `geometry` says `optimised`, not only `(draft)`;
- `SCF energy` says `converged: True`;
- `ESP range on surface` lies inside your colour limits;
- `surface check` says `closed, clear of the grid box`;
- there is no `WARNING`. For example, a gas-phase anion that can't hold its extra electron gets one: use `--solvent water`.

A flexible molecule has many shapes and the figure shows one. Say which in the caption, and compare several before claiming
anything that depends on shape: `--no-hbond` starts from a shape without an internal hydrogen bond, and `ensemble` (next section) averages over
several shapes. Then read
[Limitations](#limitations--read-before-publishing).

### 6. Several conformers

```bash
python esp_figure.py ensemble CCCC --name butane -k 2 --opt --freq
```

`ensemble` runs `calc` on the `-k` lowest force-field shapes of a SMILES and writes `runs/<name>/ensemble.txt`: Boltzmann weights, the weighted mean
and spread of the ESP extrema, H-bonded and folded/extended populations, and how far each moves if an energy is wrong by 1 kcal/mol. Read the last
block of that file, on what the numbers can't show. With `--opt --freq` the weights come from free energies, otherwise from electronic
energies only. `--pick spread` takes shapes as different as possible instead of the lowest ones. For long flexible chains add `--confs 1000`:
the default search of 50 is too small for them. The same command resumes after an interruption, and each shape is a normal run (`render butane/c01`).

### 7. Many or long calculations

Write one command per line in a text file, for example `jobs.txt`:

```
calc "C=CC(=O)O" --name acrylic --rerank 3 --opt --d3 --solvent water
render acrylic
```

Then start the queue so that it continues after you log out:

```bash
nohup python scripts/run_queue.py jobs.txt > queue.log 2>&1 &
```

`queue.log` shows how far it is and `jobs.txt.logs/` the output of each command. After a crash or a failure run the same line again: finished
commands are skipped and an interrupted `--opt` continues from its last step. Run one large job at a time.

### 8. If something goes wrong

| Message | What to do |
|---|---|
| `unspecified stereo` | write `@`/`@@` or `/`, `\` in the SMILES |
| `odd number of electrons` | wrong charge or a missing H; for a real radical use a 3D file and `--spin 1` |
| `MMFF94 has no parameters` (a warning) | small molecules such as HCl or CO start from a rough geometry: add `--opt` |
| `PySCF has no ... basis` | that option doesn't work for this element (Ga to Kr, incl. Se and Br): leave the option out |
| `holds a different molecule`, `computed at a different level of theory` | the name is taken: use another `--name`, or `--force` to replace the old run |
| `SCF did not converge` | don't use the result; check the geometry and the charge |
| `--opt: not converged` | repeat the same command: it continues from the last step |
| `syntax error near unexpected token '('` | put the SMILES in quotes |
| `Segmentation fault` in `render` | graphics libraries are missing, see [Install](#install) |
| `No space left on device` | point `PYSCF_TMPDIR` at a folder on a larger disk |
| `Killed` | out of memory: lower `PYSCF_MAX_MEMORY`, or use a larger machine |

### All options

`calc` (run `python esp_figure.py calc -h` for details):

| Option | What it does |
|---|---|
| `--opt` | DFT geometry optimisation (geomeTRIC); `--opt-conv qchem` for floppy chains. Restarts from `opt_traj.xyz` if interrupted |
| `--d3` | D3(BJ) dispersion; changes energies, not the ESP |
| `--solvent water` | implicit water (IEF-PCM) for the SCF, the optimisation and the ESP |
| `--ref-level` | surface, ESP and the analyses from one extra PBE0-D3(BJ)/6-311+G(d,p) single point (SMD with `--solvent`), the level checked against Gaussian 16; geometry, `--freq` and `--ir` stay at the run's level. Not for Ga-Kr (incl. Se, Br: no basis in PySCF), ECP atoms or `--spin` |
| `--rerank N` | DFT single points on the N lowest force-field conformers; continue with the lowest |
| `--no-hbond` | start from the lowest conformer without an internal H-bond (extended shapes) |
| `--freq` | harmonic frequencies; 0 imaginary = true minimum (slow: hours and ~10 GB RAM for 35 atoms) |
| `--orbitals` | HOMO/LUMO surfaces and energies |
| `--charges mk\|chelpg` | ESP-fitted atomic charges → `charges.txt` |
| `--nci` (`--nci-step 0.1`) | non-covalent interaction (RDG) plot → `nci.png` |
| `--fukui` | condensed Fukui functions f+/f− → `fukui.txt` |
| `--ir` (with `--freq`) | IR spectrum: intensities from finite-difference dipole derivatives, frequencies scaled by 0.960 in the plot, Lorentzian FWHM 10 cm⁻¹ → `ir_spectrum.csv`, `ir.png` |
| `--igm` (`--igm-frags "1-3;4-6"`) | IGMH weak-interaction plot via **Multiwfn** (needs a manual install, see below) → `igm.png` |
| `--uvvis` (`--uvvis-states N`) | UV-Vis by TD-DFT: N singlet states (default 10), 6-31+G(d), Gaussian FWHM 0.3 eV → `uvvis.csv`, `uvvis.png`. Checked on formaldehyde, ethylene and formamide only (valence states within 0.5 eV of high-level values, `tests/sanity/uvvis.py`), not on Rydberg or charge-transfer states; gas phase, closed shell only. 10 states cover only the lowest bands; a warning says when the strongest band is at the top of the window: raise N |
| `--spin N` | open-shell molecules (UKS), `.xyz` input only |
| `--grid N` | points per axis of the density grid (default 100); finer for big molecules whose surface looks faceted |
| `--charge Q` | total charge for `.xyz` input; the other inputs carry their own |

**Multiwfn for `--igm`:** download the Linux noGUI build from the Multiwfn website by hand (it has a CAPTCHA)
and unpack it so that `~/multiwfn/<version>/Multiwfn_noGUI` exists, or unpack it anywhere and point the
`MULTIWFN` environment variable at the executable (e.g. `export MULTIWFN=$HOME/multiwfn/Multiwfn_noGUI`; a glob works too). Details: `docs/multiwfn-nci-check.md`.
Every other option works without it.

`render`, for the picture itself: `--labels` writes atom numbers, `--labels heavy` without hydrogens; `--size 3200` gives more pixels; `--text 1.6` larger
numbers for a one-column figure; `--opacity`; `--transparent` background; `--html` an interactive 3D map (`esp.html`, one offline file, shows the ESP
value under the pointer); `--movie` a rotating GIF.

`render`, for the content: `--extrema` marks the ESP minimum and maximum; `--extrema all` also marks every local minimum (cyan) and
maximum (gold) on the surface, like Multiwfn, and lists them in `extrema.txt` (acrylic acid matches Multiwfn's 6 maxima
and 2 minima within 0.2 Å and 0.25 kcal/mol, `tests/test_extrema.py`). Minima above zero and maxima below zero are listed but not drawn. `--hbonds` draws H-bonds as
dashed lines, `--view auto` picks a camera direction.
`panel A B --labels a,b` puts several rendered runs side by side with one shared colour bar; `--same-scale` draws all
molecules at one scale with a scale bar, `--cols 2` starts a new row after two.

`compare A B` prints a table of energies, ESP extrema, dipoles and H-bonds of finished runs and writes it to `runs/compare.md`. It gives a
difference only where one is meaningful (same molecule, same level, same solvent) and says why otherwise.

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
  numbers: `calc --ref-level --solvent water` reproduces the Gaussian extrema within 0.4 % (`tests/test_reflevel.py`). UV-Vis is checked on three small molecules only;
  IR in water is checked against total energies alone (`tests/test_ir_solvent.py`).

## Code and tests

`esp_figure.py` is the command and re-exports the public functions of the package `espfig/`: `constants.py` (every fixed
choice of the method, with its reason), `geometry.py` (input, conformers, H-bonds), `calc.py` (the DFT run and
`method.txt`), `surface.py` and `surfstats.py` (surface, ESP, extrema, statistics), `analyses.py` (`--freq`, `--ir`, `--nci`, `--igm`,
`--charges`, ...), `figures.py` (`render`, `panel`), `ensemble.py` (`ensemble`), `records.py` (`results.json`, `compare`) and `cli.py` (options).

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
