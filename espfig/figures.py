"""`render` and `panel`: pictures and caption files from a finished run."""
import re, sys
from pathlib import Path
import numpy as np

from .constants import (KCAL, LIMITS, EXT_R, EXT_COLORS, SOLV_NOTE, IR_SCALE, IR_FWHM, ORB_ISO, ORB_COLORS, ORB_OPACITY, HB_CUT, NCI_S,
                        NCI_RHO, NCI_LIM, UV_BASIS, UV_STATES, UV_FWHM, IGM_ISO, COLORS)
from .geometry import read_xyz, hbond_pairs, mol_from_xyz, bond_list
from .export import write_html, write_movie
from .surface import read_cube, esp_extrema, esp_local_extrema
from .surfstats import write_stats


def stick_offsets(xyz, bonds, i, j, order, view):
    """Sideways shifts (Å) of the sticks for one bond: one stick for single, two for double, three for triple.
    Multiple sticks lie in the plane of a neighbouring atom (e.g. the amide plane for C=O),
    or perpendicular to the view direction when there is no usable neighbour."""
    if order == 1:
        return [np.zeros(3)]
    d = (xyz[j] - xyz[i]) / np.linalg.norm(xyz[j] - xyz[i])
    nbr = [(a, b) for a, b, _ in bonds for a, b in ((a, b), (b, a)) if a in (i, j) and b not in (i, j)]
    for a, b in nbr + [(None, None)]:
        v = xyz[b] - xyz[a] if a is not None else np.cross(d, view)
        v = v - (v @ d) * d
        if np.linalg.norm(v) > 0.1:
            break
    else:
        v = np.cross(d, [1.0, 0, 0]) if abs(d[0]) < 0.9 else np.cross(d, [0, 1.0, 0])
    v /= np.linalg.norm(v)
    return [k * 0.11 * v for k in ((-1, 1) if order == 2 else (-1.4, 0, 1.4))]


def auto_view(surf, sym, xyz, n=600):
    """Camera direction that shows V_s,min (weight 2) and V_s,max, C=O double bonds and H-bonds side-on, few overlapping
    heavy atoms, and stays near the chain-flat default (thinnest axis), which the day-session search showed matters:
    without it the top picks looked tangled. Same front/back ray test as render()."""
    c0 = xyz.mean(0)
    ev = np.linalg.svd(xyz - c0)[2]
    ex, bonds = esp_extrema(surf, sym, xyz), bond_list(sym, xyz)
    hb = hbond_pairs(mol_from_xyz(sym, xyz), xyz)
    nrm = surf.compute_normals(point_normals=True, cell_normals=False).point_data["Normals"]
    starts = []
    for x in ex:
        nv = nrm[surf.find_closest_point(x["point"])]
        starts.append(x["point"] + 0.3 * (nv if nv @ (x["point"] - c0) > 0 else -nv))
    dbl = [(i, j) for i, j, o in bonds if o == 2]
    heavy = [k for k, s_ in enumerate(sym) if s_ != "H"]
    k = np.arange(n) + 0.5                     # Fibonacci sphere
    phi, th = np.arccos(1 - 2 * k / n), np.pi * (1 + 5 ** 0.5) * k
    best = (-1e9, ev[2])
    for d in np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]:
        vis = [not len(surf.ray_trace(st, st + 100 * d)[0]) for st in starts]
        co = [(1 - abs((xyz[j] - xyz[i]) @ d) / np.linalg.norm(xyz[j] - xyz[i]))
              * (1 - abs(stick_offsets(xyz, bonds, i, j, 2, d)[1] @ d) / 0.11) for i, j in dbl] or [1.0]
        hbs = [1 - abs((xyz[a] - xyz[h]) @ d) / np.linalg.norm(xyz[a] - xyz[h]) for h, a in hb] or [1.0]
        P = xyz[heavy] - np.outer(xyz[heavy] @ d, d)
        ov = (np.linalg.norm(P[:, None] - P[None], axis=2) < 0.6).sum() - len(heavy)
        score = 2.0 * vis[0] + vis[1] + np.mean(co) + np.mean(hbs) - 0.15 * ov + 1.5 * abs(d @ ev[2])
        best = max(best, (score, d), key=lambda t: t[0])
    return best[1]


def method_text(out):
    """method.txt of a run, with the solvent-convention sentence added to its caption when the run used a solvent but
    was made before the code wrote that sentence (SOLV_NOTE, 2026-11-18). The file itself is not changed."""
    t = (Path(out) / "method.txt").read_text(encoding="utf-8")
    if re.search(r"^solvent: implicit", t, re.M) and SOLV_NOTE.strip() not in t:
        t = re.sub(r"^(caption: .*)$", lambda m: m.group(1) + SOLV_NOTE, t, count=1, flags=re.M)
    return t


def colormap(style):
    """Same convention in every style: red = negative, blue = positive."""
    from matplotlib.colors import LinearSegmentedColormap
    return {"rainbow": LinearSegmentedColormap.from_list("gv", ["#ff0000", "#ffff00", "#00ff00", "#00ffff", "#0000ff"]),
            "rwb": LinearSegmentedColormap.from_list("rwb", ["#e8413a", "#ffffff", "#3a4fe8"])}[style]


def crop_map(path):
    """The molecule of a rendered ESP map (RGB, 0-1), without its colour bar, white margins and corner notes ("... on the back
    side"): those are far from the molecule, so they used to widen the crop and shrink the molecule next to its neighbours."""
    import matplotlib.pyplot as plt
    from scipy.ndimage import label, find_objects
    img = plt.imread(path)
    if img.shape[2] == 4:                                    # --transparent: put it on white
        img = img[..., :3] * img[..., 3:] + 1 - img[..., 3:]
    img = img[:, : int(img.shape[1] * 0.86)].copy()          # drop the render's own colour bar (title starts at x ~ 0.866)
    parts, n = label(img.min(axis=2) < 0.995, np.ones((3, 3)))
    size = np.bincount(parts.ravel())
    size[0] = 0
    for i, box in enumerate(find_objects(parts), 1):         # corner notes, letters of a large (--text) colour bar title: small
                                                             # pieces of pure grey, away from the molecule
        px = img[box][parts[box] == i]
        if i != size.argmax() and np.ptp(px, axis=1).max() < 0.02 and (
                box[0].stop < 0.12 * len(img) or box[0].start > 0.88 * len(img) or box[1].start > 0.9 * img.shape[1]):
            img[box][parts[box] == i] = 1
    ink = img.min(axis=2) < 0.97
    r, c = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
    return img[max(r[0] - 15, 0): r[-1] + 15, max(c[0] - 15, 0): c[-1] + 15]


def panel(names, labels=None, style="rainbow", out="runs/panel.png", root="runs", same_scale=False, cols=None):
    """Rendered ESP maps side by side with one shared colour bar, plus a caption file (<out>.txt).
    Refuses maps rendered with different colour limits; gives energy differences only at one level of theory.
    same_scale: every molecule at the same pixels per Å, with a scale bar; otherwise each map fills its panel."""
    import textwrap
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from PIL import Image
    if labels and len(labels) != len(names):
        sys.exit(f"panel: {len(labels)} labels for {len(names)} runs; give one per run, separated by commas")
    runs = []
    for n in names:
        d = Path(root) / n
        for f in ("caption.txt", "method.txt", "mol.xyz"):
            if not (d / f).exists():
                sys.exit(f"panel: no {f} in {d}; run calc and render on it first")
        cap, log = (d / "caption.txt").read_text(encoding="utf-8"), method_text(d)
        m = re.search(rf"^{style}_esp\.png: colour scale -(\S+) to", cap, re.M)
        if not m or not (d / f"{style}_esp.png").exists():
            sys.exit(f"panel: {d} has no {style}_esp.png in caption.txt; render it first")
        sym, xyz = read_xyz(d / "mol.xyz")
        px = re.search(rf"^{style}_esp\.png: (\S+) px per Å", cap, re.M)
        img = crop_map(d / f"{style}_esp.png")
        runs.append(dict(label=n, lim=float(m.group(1)), img=img, px=float(px.group(1)) if px else None,
                         hidden=re.findall(r"^hidden in the ESP pictures: (.+?); --view", cap, re.M), cap=re.search(r"^caption: (.+)", log, re.M).group(1),
                         e=float(re.search(r"SCF energy: (\S+)", log).group(1)),
                         level=re.search(r"level of theory: (.+)", log).group(1), atoms=sym,
                         esp=re.search(r"ESP range on surface: (\S+) to (\S+)", log).groups(),
                         hb=len(hbond_pairs(mol_from_xyz(sym, xyz), xyz))))
    for k, lab in enumerate(labels or []):
        runs[k]["label"] = lab
    if len({x["lim"] for x in runs}) > 1:
        sys.exit("panel: colour limits differ (" + ", ".join(f"{x['label']} {x['lim']}" for x in runs) +
                 "); maps meant to be compared must share them: re-render with the same --limit")
    same = len({x["level"] for x in runs}) == 1 and len({tuple(sorted(x["atoms"])) for x in runs}) == 1
    e0, lim = min(x["e"] for x in runs), runs[0]["lim"]
    if same_scale:
        if not all(x["px"] for x in runs):
            sys.exit("panel: --same-scale needs the scale in caption.txt, which older renders lack; render again: "
                     + ", ".join(n for n, x in zip(names, runs) if not x["px"]))
        top = max(x["px"] for x in runs)
        for x in runs:
            h, w = x["img"].shape[:2]
            size = (round(w * top / x["px"]), round(h * top / x["px"]))
            x["img"] = np.asarray(Image.fromarray((x["img"] * 255).round().astype(np.uint8)).resize(size, Image.LANCZOS)) / 255
        H, W = (max(x["img"].shape[a] for x in runs) for a in (0, 1))
        for x in runs:                                       # one canvas for all, with a strip below for the scale bar
            h, w = x["img"].shape[:2]
            pad = np.ones((H + int(0.09 * W), W, 3))
            pad[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = x["img"]
            x["img"] = pad
        bar = next(b for b in (10, 5, 2, 1) if b * top < 0.45 * W or b == 1)
    asp = max(x["img"].shape[0] / x["img"].shape[1] for x in runs)    # pad to one shape so titles line up
    for x in runs:
        h, w = x["img"].shape[:2]
        H, W = max(h, int(round(w * asp))), max(w, int(round(h / asp)))
        pad = np.ones((H, W, 3))
        pad[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = x["img"]
        x["img"], x["shown"] = pad, x["px"] and x["px"] / W   # shown: panel widths per Å
    nc = min(cols or len(runs), len(runs))
    nr = -(-len(runs) // nc)
    heads = [textwrap.wrap(f"({chr(97 + k)}) {x['label']}", 44) for k, x in enumerate(runs)]    # 44 characters fit one panel
    more = 0.22 * (max(map(len, heads)) - 1)                 # inches for the extra title lines
    tall, wide = 5.2 * asp + 1.1 + more, 5.2 * nc + 1.0
    fig, axs = plt.subplots(nr, nc, figsize=(wide, nr * tall), dpi=200, squeeze=False)
    head = 0.16 * (5.2 * asp + 1.1) + more                   # inches above each map for title and numbers
    fig.subplots_adjust(left=0.01, right=0.9, top=1 - head / (nr * tall), bottom=0.02 * (5.2 * asp + 1.1) / (nr * tall),
                        wspace=0.04, hspace=(head + 0.02 * (5.2 * asp + 1.1)) / (tall - head - 0.02 * (5.2 * asp + 1.1)))
    for ax in axs.flat[len(runs):]:
        ax.axis("off")
    for k, (ax, x) in enumerate(zip(axs.flat, runs)):
        x["de"] = f"ΔE(elec.) = {(x['e'] - e0) * KCAL:+.2f} kcal/mol" if same else "ΔE n/a (different molecule or level)"
        ax.imshow(x["img"])
        ax.axis("off")
        ax.set_title("\n".join(heads[k]), loc="left", fontsize=13, pad=30)
        ax.text(0, 1.01, f"{x['de']}  ·  {x['hb']} H-bond{'s' if x['hb'] != 1 else ''}\n"
                f"ESP {float(x['esp'][0]):+.3f} to {float(x['esp'][1]):+.3f} a.u.", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=10, color="#333333")
        if same_scale and k == 0:
            y = x["img"].shape[0] - 0.02 * x["img"].shape[1]
            ax.plot([10, 10 + bar * top], [y, y], color="black", lw=2.5, solid_capstyle="butt")
            ax.text(10 + bar * top / 2, y - 0.012 * x["img"].shape[1], f"{bar} Å", ha="center", va="bottom", fontsize=10)
    cb = fig.colorbar(ScalarMappable(Normalize(-lim, lim), colormap(style)), cax=fig.add_axes([0.92, 0.12, 0.015, 0.62]))
    cb.set_label("ESP (a.u.)")
    out = Path(out)
    fig.savefig(out, bbox_inches="tight", pad_inches=0.15, facecolor="white")
    plt.close(fig)
    txt = [f"{out.name}: ESP maps, {style} colour scale -{lim} to +{lim} a.u. (red = negative, blue = positive), "
           f"same limits in every panel; ΔE = electronic energy (SCF, incl. solvation and D3 if used) relative to the lowest-energy panel, not a free energy: no zero-point, thermal or entropy terms, one conformer each" + ("" if same else " (not given: runs differ)")]
    txt += [f"({chr(97 + k)}) {x['label']} [{n}]: {x['de']}; {x['hb']} H-bond(s); {x['cap']}" for k, (x, n) in enumerate(zip(runs, names))]
    txt += [f"({chr(97 + k)}) not visible from this side: {h}" for k, x in enumerate(runs) for h in x["hidden"]]
    if same_scale:
        txt.append(f"scale: every molecule is drawn at the same scale; the {bar} Å bar holds at the depth of each molecule's centre "
                   "(the camera has perspective: nearer parts look larger)")
    elif all(x["shown"] for x in runs):
        s = [x["shown"] / min(y["shown"] for y in runs) for x in runs]
        txt.append("scale: " + ("the same in every panel within 3 %" if max(s) < 1.03 else
                   "NOT the same in every panel, sizes can't be compared by eye; relative magnification "
                   + ", ".join(f"({chr(97 + k)}) {v:.2f}" for k, v in enumerate(s)) + "; panel --same-scale draws one scale"))
    else:
        txt.append("scale: each map fills its panel, so the scale can differ between panels (render again to have it stated)")
    out.with_suffix(".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print(f"wrote {out} and {out.with_suffix('.txt')}")


def ball(s):
    """Radius (Å) of an atom's ball."""
    return 0.17 if s == "H" else 0.30


def sticks(sym, xyz, bonds, view, hb=()):
    """Every cylinder of the ball-and-stick picture as (centre, direction, radius, height, colour, sides)."""
    out = []
    for i, j, order in bonds:
        mid = (xyz[i] + xyz[j]) / 2           # two-tone bond, like GaussView
        for o in stick_offsets(xyz, bonds, i, j, order, view):
            for a, b, s in ((xyz[i], mid, sym[i]), (mid, xyz[j], sym[j])):
                out.append(((a + b) / 2 + o, b - a, 0.08 if order == 1 else 0.05, np.linalg.norm(b - a), COLORS.get(s, "#ff69b4"), 30))
    for h, a in hb:                           # dashed H-bond: 0.12 Å dashes with 0.08 Å gaps
        d = xyz[a] - xyz[h]
        n = int(np.linalg.norm(d) / 0.2)
        out += [(xyz[h] + d * (t + 0.3) / n, d, 0.035, 0.12, "#555555", 16) for t in range(n)]
    return out


def label_atoms(img, sym, xyz, px, eye, scale, k, heavy=False):
    """Write element + number (as in mol.xyz) on a picture: next to its atom, or on it where it fits. Atoms whose centre is
    behind another ball are left out, and so is a label with no free spot: a wrong-looking label is worse than none.
    px: atom centres in pixels (y down), eye: camera position, scale: pixels per Å, k: text size factor.
    Returns the picture and the labels left out."""
    from PIL import Image, ImageDraw, ImageFont
    from matplotlib import font_manager
    font = ImageFont.truetype(font_manager.findfont("DejaVu Sans:bold"), round(26 * k))
    im = Image.fromarray(img)
    dr, W, H = ImageDraw.Draw(im), im.width * 0.86, im.height          # keep off the colour bar
    ids = [i for i, s in enumerate(sym) if not (heavy and s == "H")]
    rad = np.array([ball(s) for s in sym]) * scale
    boxes, missing = [], []
    for i in sorted(ids, key=lambda i: sym[i] == "H"):                  # heavy atoms first: they get the best spots
        d = (eye - xyz[i]) / np.linalg.norm(eye - xyz[i])
        v = xyz - xyz[i]
        t = v @ d
        if ((t > 1e-6) & (np.linalg.norm(v - np.outer(t, d), axis=1) < [ball(s) for s in sym])).any():
            missing.append(f"{sym[i]}{i + 1}")
            continue
        text = f"{sym[i]}{i + 1}"
        l, tp, r, b = font.getbbox(text)
        w, h = r - l + 6 * k, b - tp + 6 * k
        best = None
        spots = [(0.0, 0.0)] if w < 2 * rad[i] else []
        spots += [(np.cos(a) * (rad[i] + w / 2), np.sin(a) * (rad[i] + h / 2)) for a in np.arange(16) * np.pi / 8]
        for dx, dy in spots:
            x, y = px[i] + (dx, dy)
            box = (x - w / 2, y - h / 2, x + w / 2, y + h / 2)
            if box[0] < 0 or box[1] < 0 or box[2] > W or box[3] > H or any(
                    box[0] < q[2] and q[0] < box[2] and box[1] < q[3] and q[1] < box[3] for q in boxes):
                continue
            gap = np.hypot(*np.maximum(0, np.abs(px - (x, y)) - (w / 2, h / 2)).T)     # box to each atom centre
            cost = sum(np.maximum(0, rad - gap)[np.arange(len(sym)) != i]) / rad[i]     # covering another ball misleads
            if best is None or cost < best[0] - 1e-9:
                best = (cost, box)
        if best is None or best[0] > 0.8:
            missing.append(text)
            continue
        boxes.append(best[1])
        dr.text((best[1][0] + 3 * k - l, best[1][1] + 3 * k - tp), text, font=font, fill="black", stroke_width=round(3 * k),
                stroke_fill="white")
    return np.asarray(im), missing


def render(name, style="both", limit=None, view=None, root="runs", extrema=False, hbond_lines=False, labels=False,
           opacity=0.7, size=1600, text=1.0, transparent=False,
           html=False, movie=False):
    out = Path(root) / name
    for f in ("mol.xyz", "surf.vtk", "method.txt"):
        if not (out / f).exists():
            sys.exit(f"render: no {f} in {out}; " + ("the calc run is not finished" if out.is_dir() else f"run calc --name {name} first"))
    lv = [] if limit is None else list(limit) if isinstance(limit, (list, tuple)) else [limit]   # both styles, or [rainbow, rwb]
    if len(lv) > 2 or not all(0 < x < np.inf for x in lv):
        sys.exit("render: --limit takes one positive number (a.u.) or two, rainbow,rwb, e.g. 0.10,0.05")
    auto = isinstance(view, str) and view == "auto"
    if view is not None and not auto and (np.shape(view) != (3,) or not np.isfinite(view).all() or not np.any(view)):
        sys.exit("render: --view takes three numbers x,y,z, not all zero, e.g. --view=0,0,1 (or auto)")
    if not 0 < opacity <= 1:
        sys.exit("render: --opacity must be above 0 and at most 1")
    if not 400 <= size <= 6400:
        sys.exit("render: --size (picture width in pixels) must be between 400 and 6400")
    if not 0.5 <= text <= 2:
        sys.exit("render: --text must be between 0.5 and 2")
    import pyvista as pv
    from PIL import Image
    from matplotlib.colors import LinearSegmentedColormap
    sym, xyz = read_xyz(out / "mol.xyz")
    surf = pv.read(out / "surf.vtk")
    win = (int(size), int(size) * 5 // 8)     # everything is laid out for 1600 x 1000 and scaled by u
    u = win[0] / 1600
    fs = u * text

    q = re.search(r"^charge: (-?\d+)", method_text(out), re.M)     # without it a charged run has only single bonds
    bonds = bond_list(sym, xyz, int(q.group(1)) if q else 0)
    ev = np.linalg.svd(xyz - xyz.mean(0))[2]   # principal axes: long, middle, thin

    def molecule(p):
        for s, r in zip(sym, xyz):
            p.add_mesh(pv.Sphere(radius=ball(s), center=r, theta_resolution=40, phi_resolution=40),
                       color=COLORS.get(s, "#ff69b4"), smooth_shading=True, specular=0.8, specular_power=40)
        for c, d, r, h, color, n in rods:
            shine = {} if n == 16 else dict(smooth_shading=True, specular=0.6)       # H-bond dashes: flat
            p.add_mesh(pv.Cylinder(center=c, direction=d, radius=r, height=h, resolution=n), color=color, **shine)

    hb = hbond_pairs(mol_from_xyz(sym, xyz), xyz) if hbond_lines else []
    rods = sticks(sym, xyz, bonds, ev[2], hb)
    if auto:
        view = auto_view(surf, sym, xyz)
        print("--view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    ends = esp_extrema(surf, sym, xyz)        # the two global extrema: always tested for visibility, marked on request
    ex = ends if extrema else []
    loc = esp_local_extrema(surf, sym, xyz) if extrema == "all" else []
    def markers(p):   # a label drawn over the molecule for a back-side point would sit on the wrong atoms
        front = [e for e in ex if e["front"]]
        for e in front if not loc else []:    # with all extrema the global ones get a coloured ball below
            p.add_mesh(pv.Sphere(radius=0.15, center=e["point"]), color="#222222")
        for e in loc:                         # Multiwfn colours: cyan minima, gold maxima (contrast on red and blue)
            if e["drawn"]:
                p.add_mesh(pv.Sphere(radius=0.12, center=e["point"] + 0.12 * e["normal"]), color=EXT_COLORS[e["kind"]], smooth_shading=True,
                           specular=0.6)
        nb, nw = sum(not e["front"] for e in loc), sum(e["front"] and not e["drawn"] for e in loc)
        if nb or nw:
            p.add_text(f"{len(loc)} local extrema" + (f", {nb} on the back side" if nb else "") +
                       (f", {nw} of unexpected sign not drawn" if nw else "") + ": see extrema.txt", position=(30 * u, win[1] - 50 * fs),
                       font_size=14 * fs, color="black")
        if front:
            p.add_point_labels(np.array([e["label"] for e in front]), [f"{e['value']:+.3f}" for e in front], font_size=round(22 * fs),
                               point_size=1, shape_opacity=0.7, always_visible=True, show_points=False)
        back = [f"V_s,{e['kind']} {e['value']:+.3f} a.u. at {e['atom']}: back side, not visible" for e in ex if not e["front"]]
        if back:
            p.add_text("\n".join(back), position=(30 * u, 25 * u), font_size=14 * fs, color="black")   # pixels: keep off the edge

    def aim(p, tilt=0.0, axis=1, shift=0.0, flat=False, view=view):
        if view is None:                      # look down the thinnest axis, long axis horizontal
            p.view_vector(ev[2] + tilt * ev[axis], viewup=ev[1])
        else:
            v = np.asarray(view, float)
            up = np.cross(v, ev[0]) if flat else None   # flat: long axis horizontal (if v is not along it)
            if up is None or np.linalg.norm(up) < 0.3 * np.linalg.norm(v):
                up = ev[1] if abs(v @ ev[1]) < 0.9 * np.linalg.norm(v) else ev[0]
            p.view_vector(v, viewup=up)
        p.camera.zoom(1.5)
        p.camera.SetWindowCenter(shift, 0)   # > 0 moves the molecule left, clear of the colour bar

    def front_layer(mesh):
        """Only the triangles nearest the camera. Through a 70 % surface, a lobe hidden behind another shows its
        edge-on rim as dark ribbons (worst on folded shapes, off-axis views). Visible triangles are found by
        drawing triangle ids as flat colours, without anti-aliasing, at twice the picture size.
        A triangle with one visible pixel is kept whole, so where a near lobe's outline crosses a far one, the far
        triangles poke out under it as two stacked layers: dark sawtooth seams one triangle wide. Hence the mesh is
        first split 16-fold (seams ~1 px), then closed (grown by one ring of triangles and shrunk back), which fills
        the pinholes left by tiny edge-on triangles that cover no pixel centre without widening the overlap."""
        mesh = mesh.triangulate().subdivide(2, "linear")   # ESP interpolated linearly, as Gouraud shading does anyway
        ids = np.arange(mesh.n_cells)
        m = mesh.copy()
        m.cell_data["id"] = np.c_[ids & 255, ids >> 8 & 255, ids >> 16 & 255].astype(np.uint8)
        p = pv.Plotter(off_screen=True, window_size=(2 * win[0], 2 * win[1]))
        p.disable_anti_aliasing()
        p.set_background("white")             # 0xffffff is never a triangle id
        p.add_mesh(m, scalars="id", rgb=True, lighting=False, preference="cell")
        aim(p)
        img = p.screenshot(return_img=True).astype(np.int64)
        p.close()
        code = img[..., 0] + (img[..., 1] << 8) + (img[..., 2] << 16)
        tri = mesh.faces.reshape(-1, 4)[:, 1:]
        vis = np.zeros(len(tri), bool)
        vis[np.unique(code[code < mesh.n_cells])] = True
        grown = np.isin(tri, tri[vis]).any(axis=1)           # + every triangle touching a visible one
        keep = grown & ~np.isin(tri, tri[~grown]).any(axis=1)   # - the outer ring again: holes stay filled, edges don't move
        return mesh.extract_cells(np.flatnonzero(keep | vis)).extract_surface(algorithm="dataset_surface")

    def shoot(path, add_surface=None, tilt=0.0, axis=1, shift=0.0, flat=False):
        p = pv.Plotter(off_screen=True, window_size=win)
        p.set_background("white")
        p.enable_depth_peeling(20)            # without it the transparent surface bands
        p.enable_anti_aliasing("ssaa")
        molecule(p)
        if add_surface:
            add_surface(p)
        aim(p, tilt, axis, shift, flat)
        img = p.screenshot(return_img=True)
        if transparent:   # alpha from the same picture on white and on black: right for see-through and smoothed pixels alike
            p.set_background("black")
            p.render()                        # screenshot() alone would return the first picture again
            black = p.screenshot(return_img=True).astype(float)
            alpha = 1 - (img - black).mean(axis=2, keepdims=True).clip(0) / 255
            rgb = np.divide(black, alpha, out=np.zeros_like(black), where=alpha > 0)
            img = np.dstack([rgb, 255 * alpha]).round().clip(0, 255).astype(np.uint8)
        if labels and path.name in ("ball.png", "rainbow_esp.png", "rwb_esp.png"):
            px = []
            for r in xyz:
                p.renderer.SetWorldPoint(*r, 1)
                p.renderer.WorldToDisplay()
                px.append(p.renderer.GetDisplayPoint()[:2])
            img, missing = label_atoms(img, sym, xyz, np.array(px) * (1, -1) + (0, win[1] - 1), np.array(p.camera.position),
                                       px_per_A(p), fs, labels == "heavy")
            unlabelled[path.name] = missing
        Image.fromarray(img).save(path)
        scales[path.name] = px_per_A(p)
        p.close()

    def px_per_A(p):   # at the centre of the picture; the camera has perspective, so nearer parts are drawn larger
        return win[1] / (2 * p.camera.distance * np.tan(np.radians(p.camera.view_angle / 2)))

    def eye_of(v):     # the ESP pictures' camera (tilt 0) for a view direction: position, and world -> picture matrix
        p = pv.Plotter(off_screen=True, window_size=win)
        p.add_mesh(surf)
        aim(p, view=v)
        eye, m = np.array(p.camera.position), p.camera.GetCompositeProjectionTransformMatrix(win[0] / win[1], 0, 1)
        p.close()
        return eye, np.array([[m.GetElement(i, j) for j in range(4)] for i in range(4)])

    unlabelled, scales = {}, {}
    eye, proj = eye_of(view)
    nrm = surf.compute_normals(point_normals=True, cell_normals=False).point_data["Normals"]
    for e in ends + loc:   # on the back if the surface lies between the point and the camera
        n = nrm[surf.find_closest_point(e["point"])]
        n = n if n @ (e["point"] - xyz.mean(0)) > 0 else -n   # outward
        e["normal"] = n
        h = proj @ [*e["point"], 1]
        # the value is written to the right of the point (~75 px); to the left of it where it would run into the colour bar
        left = (1 + h[0] / h[3]) / 2 * win[0] + 85 * fs > 0.86 * win[0]
        px = np.linalg.norm(proj[0, :3]) * win[0] / 2 / h[3]          # pixels per Å at the point
        e["label"] = e["point"] - left * 75 * fs / px * proj[0, :3] / np.linalg.norm(proj[0, :3])
        # From just off the surface (a ray from a rim point would graze it) to the camera itself: the camera has
        # perspective, so a ray parallel to the view direction misses lobes in front of off-centre points (2026-11-18).
        start = e["point"] + 0.24 * n         # top of the 0.12 Å ball drawn 0.12 Å off the surface
        e["start"] = start
        e["front"] = not len(surf.ray_trace(start, eye)[0])
        e["view"] = ",".join(f"{c:.2f}" for c in (e["point"] - xyz.mean(0)) / np.linalg.norm(e["point"] - xyz.mean(0)))
    # Drawn only with the expected sign: a minimum at V > 0 (a dip between C-H groups) or a maximum at V < 0 (an H inside
    # a negative region) says little. Prominence over the surroundings can't tell them apart: on PAM3 the carbonyl O
    # minima stand out by only 1.2-1.8 kcal/mol, like the trivial ones (1.0-2.0). extrema.txt still lists all.
    for e in loc:
        e["drawn"] = e["front"] and (e["value"] < 0) == (e["kind"] == "min")

    def bar(title, x, f):
        return dict(title=title, fmt="%.3f", n_labels=5, color="black", vertical=True, position_x=x, position_y=0.2, width=0.05,
                    height=0.6, title_font_size=round(28 * f), label_font_size=round(24 * f))

    cmaps = {st: colormap(st) for st in ("rainbow", "rwb")}
    shoot(out / "ball.png")
    styles = ["rainbow", "rwb"] if style == "both" else [style]
    lims = dict(LIMITS)
    if lv:
        lims.update(rainbow=lv[0], rwb=lv[-1])
    cap = out / "caption.txt"                 # keep the line of a style rendered earlier and not redone now
    notes = [l for l in (cap.read_text(encoding="utf-8").splitlines() if cap.exists() else [])
             if ((re.match(r"(rainbow|rwb)_(esp\.png|movie\.gif):", l) and (l.split("_")[0] not in styles or "_movie" in l and not movie))
                 or l.startswith("esp.html:") and not html) and (out / l.split(":")[0]).exists()]
    front = front_layer(surf)                 # same camera for every ESP style
    if auto:
        notes.append("view: --view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    for st in styles:
        lim = lims[st]
        shoot(out / f"{st}_esp.png", lambda p: markers(p) or p.add_mesh(
            # no specular: a white glint reads as V ~ 0 in rwb (on the red C=O lobe of PAM3) or as an extremum
            front, scalars="esp", cmap=cmaps[st], clim=(-lim, lim), opacity=opacity, smooth_shading=True, specular=0.0,
            scalar_bar_args=bar("ESP (a.u.)\n", 0.88, fs)))
        notes.append(f"{st}_esp.png: colour scale -{lim} to +{lim} a.u. ({st}; red = negative, blue = positive; "
                     f"values beyond the limits are shown at the end colours; only the surface layer facing the "
                     f"viewer is drawn)")
    if html or movie:
        p = pv.Plotter(off_screen=True, window_size=win)     # the ESP pictures' camera and lights
        p.add_mesh(surf)
        aim(p)
    if html:
        write_html(out / "esp.html", name, re.sub(r"^.*^caption: ([^\n]*).*$", r"\1", method_text(out), flags=re.M | re.S), surf,
                   [(s, r, ball(s), COLORS.get(s, "#ff69b4"), f"{s}{i + 1}") for i, (s, r) in enumerate(zip(sym, xyz))],
                   rods, [(st, lims[st], cmaps[st]) for st in styles], opacity, p.camera, p.renderer.lights)
        notes.append("esp.html: interactive version (rotate, zoom, ESP value under the pointer), works offline; colour scale "
                     + ", ".join(f"{st} -{lims[st]} to +{lims[st]} a.u." for st in styles))
    for st in styles if movie else []:
        write_movie(out / f"{st}_movie.gif", molecule, surf, cmaps[st], lims[st], opacity, bar("ESP (a.u.)\n", 0.88, 1.5 * text), p.camera)
        notes.append(f"{st}_movie.gif: one turn about the vertical axis of the ESP picture; colour scale -{lims[st]} to +{lims[st]} a.u.")
    for k in ("homo", "lumo"):
        if not (out / f"{k}.cube").exists():
            continue
        g = read_cube(out / f"{k}.cube")
        e = float(re.search(rf"{k.upper()}: (\S+) eV", (out / "method.txt").read_text(encoding="utf-8")).group(1))

        def lobes(p, g=g, label=f"{k.upper()} ({e:.2f} eV)".replace("-", "\u2212")):
            for v, c in zip((ORB_ISO, -ORB_ISO), ORB_COLORS):
                lobe = g.contour([v], scalars="rho")
                if lobe.n_points:
                    p.add_mesh(lobe.smooth_taubin(n_iter=30).compute_normals(), color=c, opacity=ORB_OPACITY,
                               smooth_shading=True, specular=0.3, culling="back")
            p.add_text(label, position="upper_left", font_size=20 * fs, color="black")
        shoot(out / f"{k}.png", lobes, tilt=0.6)   # ~30 deg tilt: pi lobes above/below a planar molecule both show
        notes.append(f"{k}.png: {k.upper()} isosurfaces at +/-{ORB_ISO} a.u. (orbital value); colours show the phase "
                     f"(green +, purple -), not ESP sign; "
                     f"default view tilted ~30 deg from the ESP view")
    nmap = LinearSegmentedColormap.from_list("nci", ["#0000ff", "#00c000", "#ff0000"])   # nci.png and igm.png
    nbar = bar("sign(lambda2)*rho\n(a.u.)\n", 0.86, fs)
    if (out / "rdg.cube").exists() and (out / "sl2rho.cube").exists():
        g = read_cube(out / "rdg.cube")
        g.point_data["sl2rho"] = read_cube(out / "sl2rho.cube")["rho"]
        g.point_data["absl"] = abs(g["sl2rho"])
        # s = 0.5 everywhere, then keep only the weak-density part (rho < 0.05): drops the shells around nuclei/bonds
        # and drop rho < 1e-4: at the box corners rho ~ 0, so s = |grad rho| / rho^(4/3) is noise (a spurious lobe
        # 8 A from PAM3 also stretched the camera framing)
        lobe = (g.contour([NCI_S], scalars="rho").clip_scalar(scalars="absl", value=NCI_RHO)
                .clip_scalar(scalars="absl", value=1e-4, invert=False))

        def nci_surface(p):
            if lobe.n_points:
                p.add_mesh(lobe.extract_surface(algorithm="dataset_surface").smooth_taubin(n_iter=20).compute_normals(),
                           scalars="sl2rho", cmap=nmap, clim=(-NCI_LIM, NCI_LIM), smooth_shading=True, specular=0.3,
                           scalar_bar_args=nbar)
            else:
                p.add_text("no NCI surface (s = 0.5, rho < 0.05 a.u.)", position="upper_left", font_size=16 * fs, color="black")
        # tilted ~35 deg about the middle axis: an H-bond disc lies across the long axis, so the default view sees it
        # edge-on; the tilt shows it face-on and shortens the molecule, the shift keeps it off the colour bar
        shoot(out / "nci.png", nci_surface, tilt=0.7, axis=0, shift=0.15, flat=True)
        notes.append(f"nci.png: NCI isosurface, reduced density gradient s = {NCI_S} where rho < {NCI_RHO} a.u., coloured by "
                     f"sign(lambda2) rho from -{NCI_LIM} (blue, attractive, e.g. H-bonds) via 0 (green, weak van der Waals) "
                     f"to +{NCI_LIM} a.u. (red, steric repulsion), interpolated across the surface; these colours are not "
                     f"ESP (blue = negative here, unlike the ESP maps)" + ("" if lobe.n_points else "; no NCI surface found")
                     + ("; default view tilted ~35 deg about the middle axis from the ESP view" if view is None else ""))
    if (out / "dg_inter.cube").exists() and (out / "igm_sl2rho.cube").exists():
        g = read_cube(out / "dg_inter.cube")
        g.point_data["sl2rho"] = read_cube(out / "igm_sl2rho.cube")["rho"]
        iso = g.contour([IGM_ISO], scalars="rho")

        def igm_surface(p):
            if iso.n_points:
                p.add_mesh(iso.smooth_taubin(n_iter=20).compute_normals(), scalars="sl2rho", cmap=nmap,
                           clim=(-NCI_LIM, NCI_LIM), smooth_shading=True, specular=0.3, scalar_bar_args=nbar)
            else:
                p.add_text(f"no IGM surface (delta-g_inter = {IGM_ISO} a.u.)", position="upper_left", font_size=16 * fs, color="black")
        shoot(out / "igm.png", igm_surface, tilt=0.7, axis=0, shift=0.15, flat=True)   # same view as nci.png
        notes.append(f"igm.png: IGMH isosurface delta-g_inter = {IGM_ISO} a.u. (interfragment only, fragments in the IGM line "
                     f"above), coloured by sign(lambda2) rho from -{NCI_LIM} (blue, attractive) via 0 (green, van der Waals) to "
                     f"+{NCI_LIM} a.u. (red, repulsive); these colours are not ESP" + ("" if iso.n_points else "; no IGM surface found")
                     + ("; default view tilted ~35 deg about the middle axis from the ESP view" if view is None else ""))
    if (out / "ir_spectrum.csv").exists():   # wavenumber decreasing to the right, the usual IR convention
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x, y = np.loadtxt(out / "ir_spectrum.csv", delimiter=",", skiprows=1, unpack=True)
        fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
        ax.plot(x, y, color="#1f2a44", lw=1.2)
        ax.set_xlim(4000, 400)
        ax.set_ylim(0, y.max() * 1.08 if y.max() > 0 else 1)
        ax.set_xlabel(f"wavenumber (cm$^{{-1}}$, scaled × {IR_SCALE:.3f})")
        ax.set_ylabel("IR intensity (km/mol, peak height)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        fig.savefig(out / "ir.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        notes.append(f"ir.png: harmonic IR spectrum, frequencies scaled by {IR_SCALE:.3f}, Lorentzian FWHM {IR_FWHM:g} cm-1, "
                     f"peak height = band intensity (km/mol) where bands don't overlap; 400-4000 cm-1 only (see the IR line "
                     f"above for bands outside it)")
    if (out / "uvvis.csv").exists():
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        _, nm, eps = np.loadtxt(out / "uvvis.csv", delimiter=",", skiprows=1, unpack=True)
        top, n = re.search(r"highest computed state (\S+) eV(?: \((\d+) states\))?", (out / "uvvis.csv").read_text().splitlines()[0]).groups()
        top, n = float(top), n or UV_STATES   # runs before 2026-12-28 always had UV_STATES and don't say so
        fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
        ax.plot(nm, eps, color="#1f2a44", lw=1.2)
        ax.set_xlim(nm.min(), nm[eps > 1e-3 * eps.max()].max() + 50 if eps.max() > 0 else nm.max())
        ax.axvspan(nm.min(), 1239.84193 / top, color="#d9d9d9", lw=0)
        ax.set_title(f"TD-DFT B3LYP/{UV_BASIS}, {n} states, FWHM {UV_FWHM} eV (unvalidated); grey: higher states "
                     f"not computed", fontsize=9,
                     color="#555555", loc="left")
        ax.set_ylim(0, eps.max() * 1.08 if eps.max() > 0 else 1)
        ax.set_xlabel("wavelength (nm)")
        ax.set_ylabel("ε (L mol$^{-1}$ cm$^{-1}$)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        fig.savefig(out / "uvvis.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        notes.append(f"uvvis.png: TD-DFT UV-Vis spectrum ({n} states, {UV_BASIS}, Gaussian FWHM {UV_FWHM} eV; see the "
                     f"UV-Vis line above); grey: wavelengths below the highest computed state, where states are missing; unvalidated")
    if "surface statistics: " not in method_text(out):   # a run made before calc wrote them: from surf.vtk, no DFT
        notes.append(write_stats(out, surf, sym, xyz).strip())
    for e in ex:
        notes.append(f"ESP {'minimum' if e['kind'] == 'min' else 'maximum'} on the surface (V_s,{e['kind']}): "
                     f"{e['value']:+.4f} a.u., nearest atom {e['atom']}; "
                     + ("marked on the map" if e["front"] else f"on the back side, listed in the corner (--view={e['view']} faces it)"))
    hidden = [e for e in ends if not e["front"]]
    if hidden:   # hint only, the view stays: a direction checked to show both extrema if there is one, else one facing the hidden one
        tries = [e["view"] for e in hidden] + [",".join(f"{c:.2f}" for c in auto_view(surf, sym, xyz))]
        good = None
        for v in tries:
            at = eye_of([float(c) for c in v.split(",")])[0]
            if not any(len(surf.ray_trace(e["start"], at)[0]) for e in ends):
                good = v
                break
        for e in hidden:
            hint = f"--view={good} shows both extrema" if good else f"--view={e['view']} faces it"
            print(f"V_s,{e['kind']} ({e['value']:+.3f} a.u. at {e['atom']}) is on the back side; {hint}")
            notes.append(f"hidden in the ESP pictures: V_s,{e['kind']} ({e['value']:+.4f} a.u., nearest atom {e['atom']}) is on the "
                         f"back side; {hint}")
    if loc:
        (out / "extrema.txt").write_text(
            f"# local ESP extrema on the surface (vertex beats every vertex within {EXT_R} Å), {len(loc)} found; "
            f"x y z in Å (mol.xyz frame); front = visible in the ESP pictures; drawn = front and of the expected sign "
            f"(minimum V < 0, maximum V > 0)\n"
            "# kind  V (a.u.)  V (kcal/mol)  nearest atom  x y z  front  drawn\n" + "".join(
                f"{e['kind']} {e['value']:+.5f} {e['value'] * KCAL:+8.2f} {e['atom']} "
                f"{e['point'][0]:.3f} {e['point'][1]:.3f} {e['point'][2]:.3f} {'yes' if e['front'] else 'no'} "
                f"{'yes' if e['drawn'] else 'no'}\n" for e in loc),
            encoding="utf-8")
        nmin = sum(e["kind"] == "min" for e in loc)
        notes.append(f"local ESP extrema: {nmin} minima (cyan balls), {len(loc) - nmin} maxima (gold balls), "
                     f"{sum(not e['front'] for e in loc)} on the back side and "
                     f"{sum(e['front'] and not e['drawn'] for e in loc)} of unexpected sign (minimum V > 0 or maximum "
                     f"V < 0) not drawn; a vertex counts if it is lower (higher) than every surface vertex within {EXT_R} Å; "
                     f"all values in extrema.txt")
    for f, m in unlabelled.items():
        if m:
            notes.append(f"{f}: atoms without a label (behind another atom, or no free space): {', '.join(m)}")
    notes += [f"{f}: {scales[f]:.1f} px per Å at the centre of the picture (perspective: nearer parts look larger)"
              for f in scales if f in ("rainbow_esp.png", "rwb_esp.png")]
    if hbond_lines:
        notes.append("H-bonds drawn: " + (", ".join(f"{sym[h]}{h + 1}···{sym[a]}{a + 1} {np.linalg.norm(xyz[h] - xyz[a]):.2f} Å"
                                                for h, a in hb) or "none") + f" (H on N/O, acceptor > 3 bonds away, < {HB_CUT} Å)")
    cap.write_text(method_text(out) + "\n".join(notes) +
                   f"\nrendering: PyVista {pv.__version__}, VTK {'.'.join(map(str, pv.vtk_version_info))}\n", encoding="utf-8")
    print(f"wrote PNGs to {out}")
