"""render/panel options on synthetic runs (a sphere with a made-up ESP around a few atoms). No QM, ~2 min.
Checks --size, --transparent, --labels, --html, --movie, the hint for a hidden extremum, panel's crop and --same-scale, that
single atoms and linear molecules render, and that wrong input ends in one line, not a traceback."""
import base64, json, re, tempfile
from pathlib import Path
import numpy as np
import pyvista as pv
from PIL import Image
from _root import ROOT  # noqa: F401  (repo root on sys.path)
from esp_figure import panel, render

WATER = [("O", 0, 0, 0.117), ("H", 0, 0.757, -0.469), ("H", 0, -0.757, -0.469)]
root = tempfile.TemporaryDirectory()
R = Path(root.name)


def run(name, atoms, radius=2.0, v=lambda p: 0.05 * p[:, 0], charge=0):
    d = R / name
    d.mkdir()
    (d / "mol.xyz").write_text(f"{len(atoms)}\n\n" + "".join("%s %f %f %f\n" % a for a in atoms))
    (d / "method.txt").write_text(f"name: {name}\ncharge: {charge}\nlevel of theory: x\nSCF energy: -1.0 Eh\n"
                                  "ESP range on surface: -0.05 to 0.05 a.u.\ncaption: Synthetic.\n")
    s = pv.Sphere(radius=radius, theta_resolution=60, phi_resolution=60)
    s["esp"] = v(np.asarray(s.points) / radius)
    s.save(d / "surf.vtk")
    return d


def refused(words, f, *a, **k):
    try:
        f(*a, root=str(R), **k)
    except SystemExit as e:
        assert isinstance(e.code, str) and words in e.code and "\n" not in e.code, e.code
    else:
        raise AssertionError(f"not refused: {a} {k}")


def png(d, f="rwb_esp.png"):
    return np.asarray(Image.open(d / f)).astype(float)


w = run("water", WATER)
# V = 0.05 x: looking down +x hides the minimum; the hint must name a view that really shows both
render("water", style="rwb", root=R, view=[1, 0, 0])
cap = (w / "caption.txt").read_text(encoding="utf-8")
assert "hidden in the ESP pictures: V_s,min" in cap, cap
good = re.search(r"--view=(\S+) (shows both|faces it)", cap)
if good.group(2) == "shows both":
    render("water", style="rwb", root=R, view=[float(c) for c in good.group(1).split(",")])
    assert "hidden in" not in (w / "caption.txt").read_text(encoding="utf-8")

# the maximum sits at the right edge: its label must stay clear of the colour bar, and the panel crop free of the bar's title
from espfig.figures import crop_map
render("water", style="rwb", root=R, view=[0, 0, 1])
plain = crop_map(w / "rwb_esp.png").shape
render("water", style="rwb", root=R, view=[0, 0, 1], extrema=True, text=2)
gap = png(w)[300:, 1330:1400]             # between the sphere and the bar, below the bar's title
assert gap.min() == 255, "something is drawn between the molecule and the colour bar"
assert abs(crop_map(w / "rwb_esp.png").shape[1] - plain[1]) < 60, (crop_map(w / "rwb_esp.png").shape, plain)
render("water", style="rwb", root=R, view=[0, 0, 1])
base = png(w)
assert base.shape == (1000, 1600, 3), base.shape
render("water", style="rwb", root=R, view=[0, 0, 1], transparent=True)
rgba = png(w)
over_white = rgba[..., :3] * rgba[..., 3:] / 255 + 255 - rgba[..., 3:]
d = abs(over_white - base)
assert rgba[0, 0, 3] == 0 and d.max() <= 8 and d.mean() < 0.3, (d.max(), d.mean())    # of 255: 8-bit rounding of the see-through layers
render("water", style="rwb", root=R, view=[0, 0, 1], size=2400)
big = np.asarray(Image.open(w / "rwb_esp.png").resize((1600, 1000), Image.BOX)).astype(float)
assert abs(big - base).mean() < 1.5, abs(big - base).mean()          # same layout, only finer (text and bar included)
print("size, transparent: ok; mean difference of the scaled picture", round(abs(big - base).mean(), 2))

render("water", style="rwb", root=R, view=[0, 1, 0], labels=True)    # H2 in front of H3 (and of nothing else)
cap = (w / "caption.txt").read_text(encoding="utf-8")
assert re.search(r"^ball\.png: atoms without a label .*: H3$", cap, re.M), cap

render("water", style="both", root=R, view=[0, 0, 1], html=True, movie=True, limit=[0.05, 0.04])
page = (w / "esp.html").read_text(encoding="utf-8")
assert not re.search(r"(src|href)=|https?://|@[A-Z]+@", page)        # self-contained, every placeholder filled
D = json.loads(re.search(r"^const D=(.*);$", page, re.M).group(1))
s = pv.read(w / "surf.vtk")
assert np.array_equal(np.frombuffer(base64.b64decode(D["esp"]), "<f4"), s["esp"].astype("f4"))
assert [(x["name"], x["lim"]) for x in D["styles"]] == [("rainbow", 0.05), ("rwb", 0.04)]
for x in D["styles"]:                                                # red = negative end, blue = positive end
    lut = np.frombuffer(base64.b64decode(x["lut"]), "u1").reshape(256, 4)
    assert lut[0, 0] > 200 > lut[0, 2] and lut[-1, 2] > 200 > lut[-1, 0], x["name"]
assert np.allclose(D["camera"]["R"][2], [0, 0, 1], atol=1e-4)
gif = Image.open(w / "rwb_movie.gif")
assert gif.n_frames == 48 and gif.info["loop"] == 0 and gif.size == (800, 500), (gif.n_frames, gif.info, gif.size)
print("labels, html, movie: ok")

run("he", [("He", 0, 0, 0)])
run("hcl", [("H", 0, 0, 0), ("Cl", 0, 0, 1.27)])
run("co2", [("C", 0, 0, 0), ("O", 1.16, 0, 0), ("O", -1.16, 0, 0)], radius=2.5)
for n in ("he", "hcl", "co2"):
    for view in (None, [1, 0, 0], "auto"):                           # [1, 0, 0] looks along CO2's axis
        render(n, style="rwb", root=R, view=view, labels=True, extrema="all")
        img = png(R / n)
        assert (img.min(axis=2) < 240).mean() > 0.05, (n, view)
print("single atom, diatomic, linear: ok")

# panel: CO2 (surface radius 2.5 Å) next to water (2.0 Å): the same size on paper by default, 1.25 : 1 with same_scale
render("water", style="rwb", root=R)
render("co2", style="rwb", root=R, extrema=True, view=[1, 0, 0])     # leaves a corner note, which must not widen the crop


def widths(**k):
    panel(["water", "co2"], ["a", "b"], style="rwb", out=str(R / "p.png"), root=R, **k)
    img = png(R, "p.png")[..., :3]
    half, end = int(img.shape[1] * 0.46), int(img.shape[1] * 0.90)     # the maps end at 0.883, the colour bar starts at 0.909
    row = img[int(img.shape[0] * 0.55)].min(axis=1) < 245
    return [np.ptp(np.flatnonzero(row[a:b])) for a, b in ((0, half), (half, end))], (R / "p.txt").read_text(encoding="utf-8")


(a, b), txt = widths()
assert abs(b / a - 1) < 0.05 and "NOT the same in every panel" in txt, (a, b, txt)
(a, b), txt = widths(same_scale=True)
assert abs(b / a - 1.25) < 0.05 and "every molecule is drawn at the same scale" in txt, (a, b, txt)
print("panel scale: ok")

for view in ([0, 0, 0], [1, 2], [0, float("nan"), 1]):
    refused("--view takes three numbers", render, "water", view=view)
for limit in (0, -0.05, [0.1, 0], [1, 2, 3], float("nan")):
    refused("--limit", render, "water", limit=limit)
refused("--opacity", render, "water", opacity=0)
refused("--size", render, "water", size=100)
refused("run calc --name nothere first", render, "nothere")
(R / "co2" / "surf.vtk").unlink()
refused("no surf.vtk", render, "co2")
refused("1 labels for 2 runs", panel, ["water", "co2"], ["a"])
refused("no caption.txt", panel, ["water", "nothere"])
print("test_figures OK")
