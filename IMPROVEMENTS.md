# Improvements: open items

What is still open, by size. Finished work and the dated development log are in the git history
(this file before 2026-11-18). Related tools these ideas come from: `docs/related-work.md`.

## Known gaps

- **UV-Vis is unvalidated.** `calc --uvvis` runs (gas, closed shell) but has no sanity check. Needs one against
  literature or reference TD-DFT values (e.g. formaldehyde n→π*, ethylene π→π*) before use. For PAM3 the amide
  π→π* (~190 nm) needs ~30 states; 10 states cut the spectrum off and produce a false peak.
- **Interactive view picker** (`render NAME --pick`): a live PyVista window with the same surface, colours and
  lighting as the PNG; a key prints the `--view` vector to paste into `render`. Needs a check by eye that the
  printed view reproduces the picture.
- **No automatic view for NCI pictures**: `--view auto` scores ESP features, not NCI lobes (PAM3 needed a
  hand-picked view).
- **Boron and Li, Na, Mg, Al, K, Ca, Sc-Zn are refused** although PySCF has 6-31G(d) for them. Boron is the obvious gap; adding
  elements is a method decision.
- A closed-shell SMILES of a triplet ground state (`O=O`) runs as a singlet without a warning.
- Raman is not implemented.
- Optional science: a pentamer (the middle unit is closer to the polymer than a trimer's), 6-31+G(d,p) or
  `--ref-level` for quoted numbers.

## Figure fixes (found 2026-11-18 on the PAM3 `--ref-level` panels; F1–F3 done the same day)

| # | Problem | Likely cause / fix | Cost |
|---|---|---|---|
| F4 | Default view can hide a global extremum (ext's V_s,max) | With `--extrema all`, pick `--view auto` when a global extremum is on the back (behaviour change: ask first) | ~1 h |
| F5 | Panel shows ΔE only | ΔG in the panel when both runs have `--freq` data at one level; better after M1 | ~1 day |
| F6 | 1–2 px outline where lobes overlap; balls on the outline look detached | Left from the per-triangle visibility; per-pixel compositing would remove it. Cosmetic, not planned | — |

## Small improvements (under a day each)

| # | Change | Source | Why | Cost |
|---|---|---|---|---|
| S6 | Grid-spacing convergence, once: PAM3 at 100³ vs a finer grid, extrema difference recorded in the README | espmap error budget | Gives the extrema a stated grid uncertainty. A run, not a feature (`calc --grid N`) | overnight run |

## Major improvements (days each)

They change what the tool can claim, not just how figures look. One at a time, each with its own design and
sanity check first.

- **M1. Conformer ensembles: the PAM3 run.** The `ensemble` command exists; PAM3 has not been run with it. The default search of 50
  misses PAM3's lowest MMFF94 minimum (by 0.24 kcal/mol), so use `--confs 1000`. Needed before any published fold/ext claim.
  Cost: roughly 3–7 h per conformer on the laptop with `--opt --d3 --solvent water`.
- **M2. GPU backend.** `--gpu` via gpu4pyscf for SCF, ESP and gradients (espmap: 4–10× on a Colab L4, agreeing to
  < 0.001 kcal/mol; closed shell, gas, density fitted only). Bigger molecules and ensembles become practical.
  Validate PCM/SMD and D3 on GPU ourselves.
- **M4. Uncertainty in `compare`**: it prints site differences without an error bar; add one from the ensemble spread and S6.
- **M5. Measured error budget for PAM3**, kept as data plus a test that recomputes the numbers: basis
  (6-31G(d) → 6-311+G(d,p)), solvent model (PCM/SMD/gas), functional, grid, geometry level, conformer. Every
  number in a caption gets an error bar; the test keeps the README in line with the data. Cost: long runs + 1 day.
- **M6. Notebook**: one Colab notebook (SMILES in, figures and caption out), and the package on PyPI. `pip install .` works.
- **M8. Solvent reaction-field option**: `--include-reaction-field` also maps the potential of the continuum's
  surface charges, so both solvent conventions can be shown (espmap: they nearly cancel the solvent shift of the
  extrema). Cost: ~1 day.
- **M9 (optional). Ray-traced output** via Blender or POV-Ray export (OrbVista, scientific-figure-skills) for
  VMD-level polish. Heavy dependency and manual steps; only for covers or posters.

Not worth taking (reasons in `docs/related-work.md`): xyzrender's 2D-projected ESP (less exact), perceptual
colour maps as defaults (the goal is the GaussView look; an option at most), AI-agent/MCP wrappers.

## Publication ideas (not scheduled)

- **Validation report**: what the tool does; the Gaussian 16 + Multiwfn comparison (acrylic acid: extrema
  within 0.4 % on the reference geometry, 1–3 % starting from SMILES, 6 + 2 local extrema within 0.07 Å;
  acrylamide within 0.5 %); the error of each cheaper level (gas −22 %, PCM −8 %); known limits.
- **Software paper** (JOSS or J. Cheminformatics), after M6, M5 and UV-Vis validated or removed. Statement of
  need from `docs/related-work.md`: a free, validated, one-command GaussView/Multiwfn replacement for
  publication ESP figures. Vertex-only ESP is not new (Bulat et al. 2010, Lu & Chen 2012), so argue usefulness and
  validation, not novelty.
- **PAM science paper** with the tool in the methods. Needs M1 first: fold vs ext is "comparable within error"
  with one conformer each.
- Any publication needs a one-sentence statement on AI-assisted coding (commits carry `Co-Authored-By: Claude`).
