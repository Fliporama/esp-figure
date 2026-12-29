"""results.json of a real run (water, every analysis without Multiwfn): strict JSON, no local path, values equal to method.txt and
the text files within their rounding; the reader gives the same values without the file; compare runs on both."""
import json, re, shutil, tempfile
from pathlib import Path
import numpy as np
from _root import ROOT
from esp_figure import calc, compare, read_run, read_xyz

WATER = "3\nwater\nO 0 0 0.117300\nH 0 0.757200 -0.469200\nH 0 -0.757200 -0.469200\n"


def no_constant(c):
    raise AssertionError(f"{c} is not JSON")


with tempfile.TemporaryDirectory() as root:
    w = Path(root) / "secret_dir" / "w.xyz"
    w.parent.mkdir()
    w.write_text(WATER)
    out = calc(str(w), "a", root=root, opt=True, d3=True, orbitals=True, freq=True, ir=True, charges="mk", nci=True, nci_step=0.5,
               fukui=True, uvvis=True)
    raw, t = (out / "results.json").read_text(encoding="utf-8"), (out / "method.txt").read_text(encoding="utf-8")
    d = json.loads(raw, parse_constant=no_constant)
    for bad in (root, "secret_dir", str(ROOT), str(Path.home()) + "/", "/tmp/"):
        assert bad not in raw, f"local path in results.json: {bad}"
    assert not (out / "partial").exists()
    assert d["input"] == "w.xyz" and d["charge"] == 0 and d["spin"] == 0 and d["code_version"] and d["threads"] >= 1

    def num(pattern):
        return [float(x) for x in re.search(pattern, t, re.M).group(1).split(",")]

    def same(what, a, b, tol):
        assert np.shape(a) == np.shape(b) and np.abs(np.array(a) - np.array(b)).max() <= tol * 1.01, (what, a, b)
    E, S = d["energies_hartree"], d["surface"]
    same("SCF", [E["scf"]], num(r"^SCF energy: (\S+)"), 5e-9)
    same("dispersion", [E["dispersion"]], num(r"^dispersion energy: (\S+)"), 5e-9)
    same("ESP range", [S["esp_min_au"], S["esp_max_au"]], num(r"^ESP range on surface: (\S+)") + num(r"^ESP range.* to (\S+)"), 5e-5)
    same("extremum", min(e["esp_au"] for e in S["local_extrema"]), S["esp_min_au"], 1e-12)
    same("vertices", [S["vertices"]], num(r"(\d+) vertices"), 0)
    same("area", [S["statistics"]["area"]], num(r"^surface statistics: .*?area (\S+)"), 5e-3)
    assert S["problems"] == []
    same("steps", [d["optimisation"]["steps_this_run"]], num(r"^optimisation steps: (\d+)"), 0)
    same("HOMO", [d["orbitals"]["homo_ev"], d["orbitals"]["lumo_ev"]], num(r"^HOMO: (\S+)") + num(r"^LUMO: (\S+)"), 5e-5)
    same("frequencies", d["frequencies"]["harmonic_unscaled_cm-1"], num(r"^frequencies \(cm-1\): (.+)"), 0.05)
    same("IR", d["ir"]["intensities_km_per_mol"], num(r"^IR intensities \(km/mol\): (.+)"), 0.005)
    same("UV", d["uvvis"]["excitation_energies_ev"], num(r"^excitation energies \(eV\): (.+)"), 5e-5)
    same("f", d["uvvis"]["oscillator_strengths"], num(r"^oscillator strengths: (.+)"), 5e-5)
    same("RRMS", [d["atomic_charges"]["relative_rms_error"]], num(r"^ESP fit RRMS: (\S+)"), 5e-5)
    same("charges", d["atomic_charges"]["charges_e"], np.loadtxt(out / "charges.txt", usecols=2), 5e-7)
    same("fukui", np.c_[d["fukui"]["f_plus"], d["fukui"]["f_minus"]], np.loadtxt(out / "fukui.txt", usecols=(2, 3)), 5e-7)
    same("coordinates", d["coordinates_angstrom"], read_xyz(out / "mol.xyz")[1], 5e-7)
    assert "x".join(map(str, d["nci"]["grid"])) in t and max(d["nci"]["spacing_bohr"]) < 0.6, d["nci"]
    assert 1.5 < d["dipole_debye"] < 2.6, d["dipole_debye"]   # experiment 1.85 D; B3LYP/6-31G(d) runs ~10 % high

    old = Path(root) / "old"                                     # the same run as an old one: method.txt only
    shutil.copytree(out, old)
    (old / "results.json").unlink()
    o = read_run(old)
    assert o["settings"] == d["settings"], (o["settings"], d["settings"])
    for k in ("elements", "charge", "spin", "geometry", "geometry_level", "analysis_level", "solvent", "scf_converged"):
        assert o[k] == d[k], (k, o[k], d[k])
    same("old SCF", o["energies_hartree"]["scf"], E["scf"], 5e-9)
    md = compare(["a", "old"], out=Path(root) / "c.md", root=root).read_text(encoding="utf-8")
    assert "| min O1 |" in md and "| +0.00 |" in md and "No energy" not in md, md
print("ok")
