#!/usr/bin/env python3
"""ESP figures in two stages: `calc` does the chemistry once, `render` makes PNGs in seconds.

  python esp_figure.py calc "C[C@@H](C(N)=O)C[C@H](C(N)=O)C[C@H](C)C(N)=O" --name pam3 [--charge 0] [--opt] [--d3] [--solvent water] [--rerank 5] [--orbitals] [--charges mk|chelpg] [--nci] [--fukui] [--force]
  (SMILES must specify all stereo; that one is the syndiotactic PAM trimer, esp_figure.PAM3)
  python esp_figure.py render pam3 [--style rwb|rainbow|both] [--limit 0.06] [--view=x,y,z] [--extrema [all]] [--hbonds]
  python esp_figure.py compare pam3_fold pam3_ext [--out runs/compare.md]

Results live in runs/<name>/: mol.xyz, dens.cube, surf.vtk (with ESP), method.txt, results.json,
and after render: ball.png, <style>_esp.png, caption.txt (+ homo/lumo .cube/.png with --orbitals).
"""
from espfig.constants import *  # noqa: F401,F403
from espfig.geometry import (read_xyz, xyz_origin, xyz_text, hbond_pairs, hbonds, mol_from_xyz, bond_list, heavy_atoms, check_input,
                             geometry)  # noqa: F401
from espfig.surface import read_cube, esp_extrema, esp_local_extrema, esp_at  # noqa: F401
from espfig.surfstats import surface_check, surface_stats, atom_surface, write_stats  # noqa: F401
from espfig.analyses import (fukui_scf, fit_points, fit_charges, igm_fragments, run_nci, run_igm, run_charges, run_fukui, run_orbitals,
                             run_freq, run_ir, run_uvvis)  # noqa: F401
from espfig.calc import calc  # noqa: F401
from espfig.ensemble import ensemble  # noqa: F401
from espfig.figures import stick_offsets, auto_view, method_text, colormap, panel, render  # noqa: F401
from espfig.records import compare, read_run  # noqa: F401
from espfig.cli import main

if __name__ == "__main__":
    main()
