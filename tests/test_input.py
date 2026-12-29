"""Input handling: malformed .xyz, SMILES and options are refused with one line before any DFT; .mol/.sdf with 3D
coordinates are used as given, 2D drawings go through the SMILES path and give the same molecule; options whose basis
PySCF lacks for an element are refused; every accepted element has a colour. Real DFT only on H2 (~1 min)."""
import tempfile
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from pyscf import gto
from espfig.geometry import no_radius
from esp_figure import calc, geometry, read_xyz, COLORS, ELEMENTS, XYZ_ELEMENTS, PAM3


def refused(word, f, *a, **kw):
    try:
        f(*a, **kw)
    except SystemExit as e:
        assert word in str(e) and "\n" not in str(e), (word, e)
        return
    raise AssertionError(f"not refused ({word}): {a} {kw}")


def canon(m):
    return Chem.MolToSmiles(Chem.RemoveHs(m))


with tempfile.TemporaryDirectory() as root:
    d = Path(root)

    def write(name, text):
        (d / name).write_bytes(text if isinstance(text, bytes) else text.encode())
        return str(d / name)

    # .xyz: what must be read correctly
    water = "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.470\nH 0 -0.757 -0.470\n"
    want = read_xyz(write("w.xyz", water))
    for name, text in (("crlf", water.replace("\n", "\r\n")), ("lower", water.replace("O ", "o ").replace("H ", "h ")),
                       ("numbers", water.replace("O ", "8 ").replace("H ", "1 ")), ("bom", "\ufeff" + water),
                       ("extra columns", water.replace("0.117", "0.117 -0.8 9")), ("blank end", water + "\n  \n"),
                       ("latin-1 comment", water.replace("water", "\u00c5").encode("latin-1"))):
        sym, xyz = read_xyz(write("v.xyz", text))
        assert sym == want[0] and np.array_equal(xyz, want[1]), (name, sym, xyz)
    # .xyz: what must be refused
    gauss = "3\nGaussian table\n1 8 0 0.0 0.0 0.117\n2 1 0 0.0 0.757 -0.470\n3 1 0 0.0 -0.757 -0.470\n"
    for word, text in (("line 1", ""), ("line 1", "\n" + water), ("line 1", "O 0 0 0\nH 0 0 1\n"),
                       ("4 atoms", water.replace("3", "4", 1)), ("2 atoms", water.replace("3", "2", 1)),
                       ("0 atoms", "0\n\n"), ("3 atoms", water.replace("water\n", "")), ("3 atoms", water + water),
                       ("3 atoms", water.replace("\nH", "\n\nH", 1)), ("line 3", gauss), ("line 3", water.replace("0.117", "x")),
                       ("line 3", water.replace(" 0.117", "")), ("line 3", water.replace("0.117", "nan")),
                       ("unsupported element(s) D", water.replace("H", "D")), ("unsupported element(s) O1", water.replace("O", "O1")),
                       ("apart", water.replace("0.757", "0.0757").replace("0.470", "0.0470").replace("0.117", "0.0117"))):
        refused(word, calc, write("bad.xyz", text), "bad", root=root)
    refused("no such file", calc, str(d / "none.xyz"), "bad", root=root)

    # SMILES and options
    for word, smi in (("bad SMILES", ""), ("bad SMILES", "C1CC"), ("bad SMILES", "mol.pdb"), ("separate", "O.O"),
                      ("separate", "CC(=O)[O-].[NH4+]"), ("radical", "[CH2]"), ("radical", "[CH3]"), ("electrons", "[H+]"),
                      ("unsupported element(s) *", "*CC*")):
        refused(word, calc, smi, "bad", root=root)
    refused("contradicts", calc, "[NH4+]", "bad", 0, root=root)
    refused("contradicts", calc, "O", "bad", 1, root=root)
    assert geometry("[NH4+]")[2] == geometry("[NH4+]", 1)[2] == 1
    assert "isotope" in geometry("[2H]O[2H]")[3]
    for smi in ("Cl", "[C-]#[O+]", "[O-][O+]=O"):            # no MMFF94 parameters: still runs, but says so
        assert "raw RDKit" in geometry(smi)[3] and "lowest" not in geometry(smi)[3]
    assert "raw RDKit" not in geometry("CO")[3]
    for name in ("", " ", ".", "..", "a/b", "../b", "/b", "a\\b"):
        refused("--name", calc, "O", name, root=root)
    refused("--nci-step", calc, "O", "bad", root=root, nci=True, nci_step=-0.1)
    assert not (d / "bad").exists()   # refused input leaves no run folder behind

    # .mol / .sdf: 3D as given
    m = Chem.AddHs(Chem.MolFromSmiles(PAM3))
    AllChem.EmbedMolecule(m, randomSeed=1)
    block = Chem.MolToMolBlock(m)
    for name, text in (("p.mol", block), ("p.sdf", block + "\n$$$$\n"), ("crlf.mol", block.replace("\n", "\r\n"))):
        sym, xyz, q, how, rdm = geometry(write(name, text))
        assert np.allclose(xyz, m.GetConformer().GetPositions(), atol=1e-4) and q == 0 and "geometry read from" in how, how
        assert canon(rdm) == canon(m)
    benzene = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))      # planar, but a real 3D structure with all H
    AllChem.EmbedMolecule(benzene, randomSeed=1)
    AllChem.MMFFOptimizeMolecule(benzene)
    c = benzene.GetConformer()
    p = c.GetPositions() - c.GetPositions().mean(0)
    p = p @ np.linalg.svd(p)[2].T
    for i, r in enumerate(p):
        c.SetAtomPosition(i, (r[0], r[1], 0.0))
    text = Chem.MolToMolBlock(benzene)
    assert text.splitlines()[1][20:22] == "3D"
    assert "geometry read from" in geometry(write("bz.mol", text))[3]
    # .mol: drawings lose their coordinates and keep connectivity, wedges, cis/trans and charge
    for smi in (PAM3, "C/C=C\\C", "C[NH2+]C", "CC(=O)[O-]"):
        flat = Chem.MolFromSmiles(smi)
        AllChem.Compute2DCoords(flat)
        sym, xyz, q, how, rdm = geometry(write("flat.mol", Chem.MolToMolBlock(flat)))
        assert canon(rdm) == canon(Chem.MolFromSmiles(smi)), (smi, how)
        assert "2D drawing flat.mol read as" in how and np.ptp(xyz, axis=0).min() > 0.5, how
        assert q == Chem.GetFormalCharge(flat)
        if hasattr(Chem, "MolToCDXMLBlock"):                 # ChemDraw: the same, always a drawing
            _, _, q, how, rdm = geometry(write("flat.cdxml", Chem.MolToCDXMLBlock(flat)))
            assert canon(rdm) == canon(Chem.MolFromSmiles(smi)) and "2D drawing flat.cdxml read as" in how, (smi, how)
    flat = Chem.MolFromSmiles("CC(N)C(=O)O")                 # no wedge drawn
    AllChem.Compute2DCoords(flat)
    refused("unspecified stereo", geometry, write("flat.mol", Chem.MolToMolBlock(flat)))
    refused("contradicts", geometry, write("p.mol", block), 1)
    refused("2 molecules", geometry, write("two.sdf", (block + "\n$$$$\n") * 2))
    refused("0 molecules", geometry, write("empty.mol", ""))
    refused("0 molecules", geometry, write("junk.cdxml", "junk"))
    refused("RDKit cannot read", geometry, write("junk.mol", "junk\n\n\nnot a mol file\n"))
    for smi in ("CC=NC", "CP(CC)c1ccccc1", "CN1CC1C"):        # loose stereo as SMILES, but 3D coordinates settle it
        refused("unspecified stereo", geometry, smi)
        x = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(x, randomSeed=3)
        assert "geometry read from" in geometry(write("x.mol", Chem.MolToMolBlock(x)))[3]
    noh = Chem.RemoveHs(m)                                   # 3D heavy atoms only
    refused("H atoms are missing", geometry, write("noh.mol", Chem.MolToMolBlock(noh)))
    refused("no such file", geometry, str(d / "none.sdf"))

    # every option's basis is checked for every element, before any SCF
    for s, x in (("Se", "3\n\nSe 0 0 0\nH 1.460 0 0\nH -0.034 1.460 0\n"), ("Br", "2\n\nH 0 0 0\nBr 0 0 1.414\n")):
        f = write("b.xyz", x)
        refused(f"basis for {s}", calc, f, "b", root=root, ref_level=True)
        refused(f"basis for {s}", calc, f, "b", root=root, uvvis=True)
    refused("basis for Br", calc, "BrCCBr", "b", root=root, ref_level=True, rerank=3)
    assert not (d / "b").exists()
    ok = {s for s in gto.mole.ELEMENTS[37:87] if s not in "Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split()}
    assert not (ELEMENTS | XYZ_ELEMENTS | ok) - set(COLORS)

    assert no_radius(["C", "Mo", "I", "Bi", "Se"]) == ["Mo"]   # PCM radius assumed, so method.txt says so

    # a finished run is not reused for another charge or an edited file
    f = write("h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.74\n")
    calc(f, "h2", root=root)
    assert calc(f, "h2", 0, root=root)
    refused("different charge", calc, f, "h2", 2 - 4, root=root)
    h2 = Chem.AddHs(Chem.MolFromSmiles("[H][H]"))
    AllChem.EmbedMolecule(h2, randomSeed=1)
    out = calc(write("h2.mol", Chem.MolToMolBlock(h2)), "h2mol", root=root)
    assert root not in (out / "results.json").read_text(encoding="utf-8")   # file name only: the path may hold a user name
    write("h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.80\n")
    refused("different coordinates", calc, f, "h2", root=root)
    out = calc(f, "h2opt", root=root, opt=True)
    assert calc(f, "h2opt", root=root, opt=True)
    refused("different --opt setting", calc, f, "h2opt", root=root)
    (out / "method.txt").unlink()                             # as if interrupted, then the input edited
    write("h2.xyz", "2\n\nH 0 0 0\nH 0 0 0.74\n")
    refused("different coordinates", calc, f, "h2opt", root=root, opt=True)
print("ok")
