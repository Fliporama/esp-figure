# Guide for new users

You know chemistry and want an electrostatic potential (ESP) figure for a paper or thesis. This page takes you from
nothing to a figure you can defend. Every option is listed in the [README](../README.md); `esp-figure calc -h` prints them.

The example molecule is acrylic acid, `C=CC(=O)O`, because the tool was checked against Gaussian 16 + Multiwfn on it.
On 3 laptop cores this page's runs took: draft 1 minute, standard 10 minutes, final 4–5 minutes more.

## 1. Install

On your own computer (Windows: inside WSL), follow [Install](../README.md#install). On a server or virtual machine:

```bash
git clone https://github.com/Fliporama/esp-figure.git && cd esp-figure
bash scripts/setup_linux.sh
source ~/esp-venv/bin/activate      # in every new terminal
```

The script tests the installation and prints three `export` lines that suit the machine; put them in `~/.bashrc`.

## 2. First figure in 5 minutes

```bash
esp-figure calc "C=CC(=O)O" --name acrylic_draft
esp-figure render acrylic_draft
```

`calc` does the chemistry once, `render` makes the pictures and can be repeated freely. Keep the quotes around the SMILES.
In `runs/acrylic_draft/`:

| File | Content |
|---|---|
| `ball.png` | ball-and-stick structure |
| `rainbow_esp.png`, `rwb_esp.png` | the same ESP map in two colour styles; **red = negative, blue = positive** in both |
| `method.txt` | what was computed and how |
| `caption.txt` | a caption for the paper, after `render` |
| `mol.xyz` | the geometry, in Å |

Useful for `render`: `--extrema` marks the most negative and most positive point with their values, `--view auto` picks a camera
direction, `--view=x,y,z` sets it.

## 3. Choose a level

The ESP extrema depend on the level of theory, and most of all on the solvent. The errors below are for the most
negative / most positive value on acrylic acid at one fixed geometry, against PBE0-D3(BJ)/6-311+G(d,p) with SMD water in Gaussian 16
(`ref/validate_acrylic.txt`). They come from **one small molecule**: expect the same trend for yours, not the same numbers.

| Level | Options for `calc` | Error (min / max) | Use for |
|---|---|---|---|
| Draft | none | −22 % / −19 % | checking the input and choosing a view; not for a paper |
| Standard | `--opt --rerank 3 --d3 --solvent water` | −8 % / −9 % | figures that show *where* a molecule is negative or positive |
| Final | standard, then `--ref-level` on that geometry | within 0.4 %; 2.6 % when our own geometry is used too | numbers you quote |

- `--opt` optimises the geometry with DFT; without it you get a force-field geometry.
- `--rerank 3` compares the 3 best force-field conformers with DFT before the optimisation.
- `--d3` adds dispersion. It changes energies and geometries; at a fixed geometry it leaves the ESP unchanged.
- `--solvent water` is implicit water. Use it for aqueous systems; leave it out for the gas phase. Only water is available.
  The errors in the table are against a calculation *in water*, so they say nothing about a gas-phase study.

Standard, then final (the second `calc` starts from the optimised geometry of the first):

```bash
esp-figure calc "C=CC(=O)O" --name acrylic --rerank 3 --opt --d3 --solvent water
esp-figure calc runs/acrylic/mol.xyz --name acrylic_final --d3 --solvent water --ref-level
esp-figure render acrylic_final --limit 0.11,0.055 --extrema all
```

For an ion given as `.xyz`, add `--charge`; in a SMILES the charge is already written.

To show that the geometry is a true minimum, add `--freq` and look for `0 imaginary` in `method.txt`. It is slow for large molecules.

```bash
esp-figure calc runs/acrylic/mol.xyz --name acrylic_freq --d3 --solvent water --freq
```

## 4. Compare molecules

Colours mean something only relative to the limits of the colour bar. For molecules you compare, use the **same `calc`
options and the same `--limit`**. `--limit 0.11,0.055` sets ±0.11 a.u. for rainbow and ±0.055 a.u. for red-white-blue. Choose the
limit from `ESP range on surface` in the `method.txt` files: rainbow a little beyond the largest value, red-white-blue about half.
Values beyond a limit are drawn in the end colour.

```bash
esp-figure calc "C=CC(N)=O" --name acrylamide --rerank 3 --opt --d3 --solvent water
esp-figure calc runs/acrylamide/mol.xyz --name acrylamide_final --d3 --solvent water --ref-level
esp-figure render acrylamide_final --limit 0.11,0.055 --extrema all
esp-figure panel acrylic_final acrylamide_final --labels "acrylic acid,acrylamide" --out runs/compare.png
```

`panel` refuses maps with different limits.

## 5. Conformers

A flexible molecule has many shapes, and one figure shows one of them. From a SMILES the tool builds 50 conformers and keeps the one
with the lowest force-field energy. In the gas phase that is often a folded shape with an internal hydrogen bond, which may
not be the shape in water or in a solid. So:

- read the `intramolecular H-bonds` line in `method.txt`;
- `--no-hbond` takes the lowest conformer without one:

```bash
esp-figure calc OCCO --name glycol
esp-figure calc OCCO --name glycol_open --no-hbond
```

- for a long chain, build the shape you mean in another program (for example Avogadro) and give the `.xyz` file instead of a SMILES;
- say in the caption which conformer is shown, and compare more than one before you claim anything that depends on the shape.

All stereocentres must be written in the SMILES (`@`, `@@`, `/`, `\`).

## 6. Read `method.txt` and `caption.txt`

Check these lines in `method.txt` before you use a figure:

| Line | Check |
|---|---|
| `geometry` | says `optimised geometry`, or names the run it came from; `(draft)` alone means force field only |
| `level of theory`, `analysis level` | the geometry's level, and with `--ref-level` the level of the ESP |
| `SCF energy` | `converged: True`; otherwise don't use the run |
| `intramolecular H-bonds` | the shape you expect (`n/a` with `.xyz` input: look at the first run, or `render --hbonds`) |
| `ESP range on surface` | lies inside your colour limits |

`caption.txt` contains the surface (0.001 a.u. electron density), the level, the versions, the colour limits and, in solvent, what exactly is
mapped. Shorten it for the paper, but keep these. Put `method.txt` in the supporting information.

## 7. What you may claim

You may:
- say which parts of the surface are negative or positive, at the stated level and for the conformer shown;
- compare molecules computed with the same options and drawn with the same limits;
- quote extrema computed with `--ref-level`, with the level. The check against Gaussian covers acrylic acid, and
  the two extrema of acrylamide; for other kinds of molecule the accuracy is not known.

You may not:
- use a draft geometry or a draft-level number in a paper;
- compare numbers or colours between different levels, or between gas phase and water;
- call `ΔE(elec.)` in a panel a free energy, or say that one conformer is preferred from a difference of a few kcal/mol.
  For the polyacrylamide trimer the folded-extended difference went from −6.3 (gas) to −3.15 (water, D3) to −0.14 kcal/mol (reference level);
- describe one conformer as "the structure in solution";
- predict reactivity or binding strength from the colours alone;
- publish the `--uvvis` spectrum: it has not been validated. IR and IGM in solvent are untested.

## 8. Cite

Cite what your run used; the versions are in `method.txt`.

| Used | Cite |
|---|---|
| always | PySCF: the papers on [its citation page](https://pyscf.org/about.html#how-to-cite), e.g. Sun et al., *J. Chem. Phys.* 153, 024109 (2020) |
| SMILES input | RDKit: "RDKit: Open-source cheminformatics. https://www.rdkit.org", with the DOI of your version |
| pictures | PyVista: Sullivan & Kaszynski, *J. Open Source Softw.* 4(37), 1450 (2019) |
| `--opt` | geomeTRIC: Wang & Song, *J. Chem. Phys.* 144, 214108 (2016) |
| `--d3`, `--ref-level` | D3(BJ): *J. Chem. Phys.* 132, 154104 (2010) and *J. Comput. Chem.* 32, 1456 (2011); [simple-dftd3](https://github.com/dftd3/simple-dftd3) |
| `--igm` | Multiwfn and IGMH, see [Citing](../README.md#citing) in the README |

Also cite the functional, basis set and solvent model named in `method.txt`, as for any DFT calculation.

## 9. Long and many calculations

Write one command per line in a text file, for example `jobs.txt`:

```
calc "C=CC(=O)O" --name acrylic --rerank 3 --opt --d3 --solvent water
render acrylic
calc "C=CC(N)=O" --name acrylamide --rerank 3 --opt --d3 --solvent water
render acrylamide
```

Run it so that it continues after you log out:

```bash
nohup python scripts/run_queue.py jobs.txt > queue.log 2>&1 &
tail queue.log          # how far is it?
```

or start `tmux`, run `python scripts/run_queue.py jobs.txt`, leave with Ctrl-B then D, and come back with `tmux attach`.
Each command's output is in `jobs.txt.logs/`. Run the same line again after a crash or a failure: finished commands are
skipped, and an interrupted `--opt` continues from its last step. Run one large job at a time; two at once compete for
cores and memory.

On a cluster with SLURM, submit the queue as a job. **This template is untested**; ask your administrator for the partition name:

```bash
#!/bin/bash
#SBATCH --cpus-per-task=16 --mem=64G --time=24:00:00
source ~/esp-venv/bin/activate
export OMP_NUM_THREADS=16 PYSCF_MAX_MEMORY=45000
python scripts/run_queue.py jobs.txt
```

## 10. Common errors

| Message | What to do |
|---|---|
| `esp-figure: command not found` | `source ~/esp-venv/bin/activate` |
| `syntax error near unexpected token '('` | put the SMILES in quotes |
| `unspecified stereo (...)` | write `@`/`@@` or `/`, `\` in the SMILES |
| `odd number of electrons` | wrong charge or a missing H; for a real radical use an `.xyz` file and `--spin` |
| `unsupported element(s)` | the message says whether an `.xyz` file helps |
| `holds a different molecule`, `computed at a different level of theory` | that name is taken: choose another `--name`, or replace the old run with `--force` |
| `Segmentation fault` in `render` | graphics libraries are missing: see [Install](../README.md#install), or copy the run folder to another computer and render there |
| `SCF did not converge` | don't use the result; check the geometry and the charge first |
| `No space left on device` | point `PYSCF_TMPDIR` at a folder on a larger disk |
| `Killed` | out of memory: lower `PYSCF_MAX_MEMORY`, or use a larger machine |
