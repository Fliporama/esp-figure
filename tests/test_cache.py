"""When calc may answer "already computed", on water: not for another charge, other coordinates under the same file name, another
--opt-conv or --nci-step, or missing files; and a killed run never looks finished nor touches the earlier results."""
import io, signal, subprocess, sys, tempfile, time
from contextlib import redirect_stdout
from pathlib import Path
from _root import ROOT
from esp_figure import calc, render

WATER = "3\nwater\nO 0 0 0.117300\nH 0 0.757200 -0.469200\nH 0 -0.757200 -0.469200\n"


def ask(*a, **k):
    """'cached', 'computed' or the message of a refusal."""
    b = io.StringIO()
    try:
        with redirect_stdout(b):
            calc(*a, **k)
    except SystemExit as e:
        return str(e)
    return "cached" if "already computed" in b.getvalue() else "computed"


def is_(got, want):
    assert want in got, (got, want)


with tempfile.TemporaryDirectory() as root:
    w = Path(root) / "w.xyz"
    w.write_text(WATER)
    a, out = (str(w), "a"), Path(root) / "a"
    is_(ask(*a, root=root), "computed")
    is_(ask(*a, root=root), "cached")
    for old in (False, True):                      # the same refusals for a run without results.json
        if old:
            (out / "results.json").unlink()
        is_(ask(*a, root=root, charge=2), "different charge")
        w.write_text(WATER.replace("0.757200", "0.900000"))
        is_(ask(*a, root=root), "different coordinates")
        w.write_text(WATER)
        is_(ask(*a, root=root, d3=True), "different level of theory")
        is_(ask(*a, root=root), "cached")

    before = {p.name: p.read_bytes() for p in out.iterdir()}   # kill a recompute once it writes results: the old run stays whole
    code = f"import sys; sys.path.insert(0, {str(ROOT)!r}); from esp_figure import calc; calc({str(w)!r}, 'a', root={root!r}, fukui=True)"
    p = subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.DEVNULL)
    while p.poll() is None and not (out / "partial" / "surf.vtk").exists():
        time.sleep(0.02)
    p.send_signal(signal.SIGKILL)
    assert p.wait() == -signal.SIGKILL, "the run ended before it could be killed"
    assert {q.name: q.read_bytes() for q in out.iterdir() if q.is_file()} == before
    is_(ask(*a, root=root), "cached")
    p = subprocess.Popen([sys.executable, "-c", code.replace("'a'", "'k'")], stdout=subprocess.DEVNULL)   # a first run, killed
    while p.poll() is None and not (Path(root) / "k" / "partial" / "surf.vtk").exists():
        time.sleep(0.02)
    p.send_signal(signal.SIGKILL)
    p.wait()
    assert [q.name for q in (Path(root) / "k").iterdir()] == ["partial"]
    try:
        render("k", root=root)
        raise AssertionError("rendered a killed run")
    except SystemExit as e:
        is_(str(e), "not a finished run")
    # killed while the finished files are moved: whatever the point, no method.txt
    n, move = [0], Path.replace

    def dies(self, target):
        n[0] += 1
        if n[0] == 3:
            raise KeyboardInterrupt
        return move(self, target)
    Path.replace = dies
    try:
        calc(*a, root=root, orbitals=True)
        raise AssertionError("not interrupted")
    except KeyboardInterrupt:
        pass
    finally:
        Path.replace = move
    assert not (out / "method.txt").exists()

    is_(ask(*a, root=root, orbitals=True), "computed")
    is_(ask(*a, root=root, orbitals=True), "cached")
    is_(ask(*a, root=root, nci=True), "computed")               # recomputed without --orbitals: no orbital files left over
    assert not (out / "homo.cube").exists()
    is_(ask(*a, root=root, nci=True, nci_step=0.6), "computed")
    is_(ask(*a, root=root, nci=True, nci_step=0.6), "cached")
    (out / "surf.vtk").unlink()
    is_(ask(*a, root=root), "computed")

    o = (str(w), "o")
    is_(ask(*o, root=root, opt=True, opt_conv="qchem"), "computed")
    is_(ask(*o, root=root, opt=True), "different --opt-conv")
    is_(ask(*o, root=root, opt=True, opt_conv="qchem"), "cached")
    w.write_text(WATER.replace("0.117300", "0.300000"))
    is_(ask(*o, root=root, opt=True, opt_conv="qchem"), "different coordinates")
    (Path(root) / "o" / "method.txt").unlink()                    # an interrupted --opt: must not resume from the old structure
    is_(ask(*o, root=root, opt=True, opt_conv="qchem"), "different coordinates")

    import pyscf.geomopt.geometric_solver as g                    # an optimisation that runs out of steps is not a result
    kernel, g.kernel = g.kernel, lambda *a, **k: (False, kernel(*a, maxsteps=1, **k)[1])
    is_(ask(str(w), "s", root=root, opt=True), "not converged")
    g.kernel = kernel
    assert not (Path(root) / "s" / "method.txt").exists()
    is_(ask(str(w), "s", root=root, opt=True), "computed")
    assert "restarted from step" in (Path(root) / "s" / "method.txt").read_text(encoding="utf-8")
print("ok")
