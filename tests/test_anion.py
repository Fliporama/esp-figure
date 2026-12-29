"""Gas-phase anions whose HOMO lies above zero (unbound electron, basis-dependent map) are flagged in method.txt, for RKS
(OH-) and UKS (O2-); the same ion in PCM water, where the HOMO is negative, and a cation are not."""
import tempfile
from pathlib import Path
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import calc

with tempfile.TemporaryDirectory() as root:
    o2 = Path(root) / "o2.xyz"
    o2.write_text("2\nsuperoxide\nO 0 0 0\nO 0 0 1.34\n")
    for name, spec, kw, warns in (("oh", "[OH-]", {}, True), ("o2", str(o2), dict(charge=-1, spin=1), True),
                                  ("oh_w", "[OH-]", dict(solvent="water"), False), ("h3o", "[OH3+]", {}, False)):
        log = (calc(spec, name, root=root, **kw) / "method.txt").read_text(encoding="utf-8")
        assert ("HOMO above zero" in log) == warns, (name, log)
print("ok")
