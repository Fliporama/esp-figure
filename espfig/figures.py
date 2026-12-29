"""`render` and `panel`: pictures and caption files from a finished run."""
import re, sys
from pathlib import Path
import numpy as np

from .constants import (LIMITS, EXT_R, EXT_COLORS, SOLV_NOTE, IR_SCALE, IR_FWHM, ORB_ISO, ORB_COLORS, ORB_OPACITY, HB_CUT, NCI_S,
                        NCI_RHO, NCI_LIM, UV_BASIS, UV_STATES, UV_FWHM, IGM_ISO, PAM3, COLORS)
from .geometry import read_xyz, hbond_pairs, mol_from_xyz, bond_list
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


def panel(names, labels=None, style="rainbow", out="runs/panel.png", root="runs"):
    """Rendered ESP maps side by side with one shared colour bar, plus a caption file (<out>.txt).
    Refuses maps rendered with different colour limits; gives energy differences only at one level of theory."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    runs = []
    for n in names:
        d = Path(root) / n
        if not (d / "caption.txt").exists():
            sys.exit(f"panel: {d} is not rendered; render it first")
        cap, log = (d / "caption.txt").read_text(encoding="utf-8"), method_text(d)
        m = re.search(rf"^{style}_esp\.png: colour scale -(\S+) to", cap, re.M)
        if not m:
            sys.exit(f"panel: {d} has no {style}_esp.png in caption.txt; render it first")
        sym, xyz = read_xyz(d / "mol.xyz")
        img = plt.imread(d / f"{style}_esp.png")[..., :3]
        img = img[:, : int(img.shape[1] * 0.86)]           # drop the render's own colour bar (title starts at x ~ 0.866)
        ink = img.min(axis=2) < 0.97                         # crop the white margins
        r, c = np.flatnonzero(ink.any(1)), np.flatnonzero(ink.any(0))
        img = img[max(r[0] - 15, 0): r[-1] + 15, max(c[0] - 15, 0): c[-1] + 15]
        runs.append(dict(label=n, lim=float(m.group(1)), img=img, cap=re.search(r"^caption: (.+)", log, re.M).group(1),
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
    asp = max(x["img"].shape[0] / x["img"].shape[1] for x in runs)    # pad to one shape so titles line up
    for x in runs:
        h, w = x["img"].shape[:2]
        H, W = max(h, int(round(w * asp))), max(w, int(round(h / asp)))
        pad = np.ones((H, W, 3))
        pad[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = x["img"]
        x["img"] = pad
    fig, axs = plt.subplots(1, len(runs), figsize=(5.2 * len(runs) + 1.0, 5.2 * asp + 1.1), dpi=200, squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.9, top=0.84, bottom=0.02, wspace=0.04)
    for k, (ax, x) in enumerate(zip(axs[0], runs)):
        x["de"] = f"ΔE(elec.) = {(x['e'] - e0) * 627.5095:+.2f} kcal/mol" if same else "ΔE n/a (different molecule or level)"
        ax.imshow(x["img"])
        ax.axis("off")
        ax.set_title(f"({chr(97 + k)}) {x['label']}", loc="left", fontsize=13, pad=30)
        ax.text(0, 1.01, f"{x['de']}  ·  {x['hb']} H-bond{'s' if x['hb'] != 1 else ''}\n"
                f"ESP {float(x['esp'][0]):+.3f} to {float(x['esp'][1]):+.3f} a.u.", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=10, color="#333333")
    cb = fig.colorbar(ScalarMappable(Normalize(-lim, lim), colormap(style)), cax=fig.add_axes([0.92, 0.12, 0.015, 0.62]))
    cb.set_label("ESP (a.u.)")
    out = Path(out)
    fig.savefig(out, bbox_inches="tight", pad_inches=0.15, facecolor="white")
    plt.close(fig)
    txt = [f"{out.name}: ESP maps, {style} colour scale -{lim} to +{lim} a.u. (red = negative, blue = positive), "
           f"same limits in every panel; ΔE = electronic energy (SCF, incl. solvation and D3 if used) relative to the lowest-energy panel, not a free energy: no zero-point, thermal or entropy terms, one conformer each" + ("" if same else " (not given: runs differ)")]
    txt += [f"({chr(97 + k)}) {x['label']} [{n}]: {x['de']}; {x['hb']} H-bond(s); {x['cap']}" for k, (x, n) in enumerate(zip(runs, names))]
    out.with_suffix(".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print(f"wrote {out} and {out.with_suffix('.txt')}")


def render(name, style="both", limit=None, view=None, root="runs", extrema=False, hbond_lines=False):
    import pyvista as pv
    from matplotlib.colors import LinearSegmentedColormap
    out = Path(root) / name
    if not (out / "method.txt").exists():
        sys.exit(f"{out} is not a finished run (no method.txt): run calc first")
    sym, xyz = read_xyz(out / "mol.xyz")
    surf = pv.read(out / "surf.vtk")

    col = COLORS
    bonds = bond_list(sym, xyz)
    ev = np.linalg.svd(xyz - xyz.mean(0))[2]   # principal axes: long, middle, thin

    def molecule(p):
        for s, r in zip(sym, xyz):
            p.add_mesh(pv.Sphere(radius=0.17 if s == "H" else 0.30, center=r,theta_resolution=40, phi_resolution=40),
                       color=col.get(s, "#ff69b4"), smooth_shading=True, specular=0.8, specular_power=40)
        for i, j, order in bonds:
            off = stick_offsets(xyz, bonds, i, j, order, ev[2])
            mid = (xyz[i] + xyz[j]) / 2   # two-tone bond, like GaussView
            for o in off:
                for a, b, s in ((xyz[i], mid, sym[i]), (mid, xyz[j], sym[j])):
                    p.add_mesh(pv.Cylinder(center=(a + b) / 2 + o, direction=b - a, radius=0.08 if order == 1 else 0.05,
                                           height=np.linalg.norm(b - a), resolution=30),
                               color=col.get(s, "#ff69b4"), smooth_shading=True, specular=0.6)
        for h, a in hb:                       # dashed H-bond: 0.12 Å dashes with 0.08 Å gaps
            d = xyz[a] - xyz[h]
            n = int(np.linalg.norm(d) / 0.2)
            for t in range(n):
                c = xyz[h] + d * (t + 0.3) / n
                p.add_mesh(pv.Cylinder(center=c, direction=d, radius=0.035, height=0.12, resolution=16), color="#555555")

    hb = hbond_pairs(mol_from_xyz(sym, xyz), xyz) if hbond_lines else []
    auto = isinstance(view, str) and view == "auto"
    if auto:
        view = auto_view(surf, sym, xyz)
        print("--view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    ex = esp_extrema(surf, sym, xyz) if extrema else []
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
                       (f", {nw} of unexpected sign not drawn" if nw else "") + ": see extrema.txt", position=(30, 950),
                       font_size=14, color="black")
        if front:
            p.add_point_labels(np.array([e["point"] for e in front]), [f"{e['value']:+.3f}" for e in front], font_size=22,
                               point_size=1, shape_opacity=0.7, always_visible=True, show_points=False)
        back = [f"V_s,{e['kind']} {e['value']:+.3f} a.u. at {e['atom']}: back side, not visible" for e in ex if not e["front"]]
        if back:
            p.add_text("\n".join(back), position=(30, 25), font_size=14, color="black")   # pixels: keep off the edge

    def aim(p, tilt=0.0, axis=1, shift=0.0, flat=False):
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
        p = pv.Plotter(off_screen=True, window_size=(3200, 2000))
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
        p = pv.Plotter(off_screen=True, window_size=(1600, 1000))
        p.set_background("white")
        p.enable_depth_peeling(20)            # without it the transparent surface bands
        p.enable_anti_aliasing("ssaa")
        molecule(p)
        if add_surface:
            add_surface(p)
        aim(p, tilt, axis, shift, flat)
        p.screenshot(path)
        p.close()

    if ex:   # on the back if the surface lies between the point and the camera
        p = pv.Plotter(off_screen=True, window_size=(1600, 1000))   # the ESP pictures' camera (tilt 0), for its position
        p.add_mesh(surf)
        aim(p)
        eye = np.array(p.camera.position)
        p.close()
        nrm = surf.compute_normals(point_normals=True, cell_normals=False).point_data["Normals"]
    for e in ex + loc:
        n = nrm[surf.find_closest_point(e["point"])]
        n = n if n @ (e["point"] - xyz.mean(0)) > 0 else -n   # outward
        e["normal"] = n
        # From just off the surface (a ray from a rim point would graze it) to the camera itself: the camera has
        # perspective, so a ray parallel to the view direction misses lobes in front of off-centre points (2026-11-18).
        start = e["point"] + 0.24 * n         # top of the 0.12 Å ball drawn 0.12 Å off the surface
        e["front"] = not len(surf.ray_trace(start, eye)[0])
        e["view"] = ",".join(f"{c:.2f}" for c in (e["point"] - xyz.mean(0)) / np.linalg.norm(e["point"] - xyz.mean(0)))
    # Drawn only with the expected sign: a minimum at V > 0 (a dip between C-H groups) or a maximum at V < 0 (an H inside
    # a negative region) says little. Prominence over the surroundings can't tell them apart: on PAM3 the carbonyl O
    # minima stand out by only 1.2-1.8 kcal/mol, like the trivial ones (1.0-2.0). extrema.txt still lists all.
    for e in loc:
        e["drawn"] = e["front"] and (e["value"] < 0) == (e["kind"] == "min")

    cmaps = {st: colormap(st) for st in ("rainbow", "rwb")}
    shoot(out / "ball.png")
    styles = ["rainbow", "rwb"] if style == "both" else [style]
    lims = dict(LIMITS)
    if limit is not None:                     # one value for both styles, or [rainbow, rwb]
        lv = list(limit) if isinstance(limit, (list, tuple)) else [limit]
        lims.update(rainbow=lv[0], rwb=lv[-1])
    cap = out / "caption.txt"                 # keep the line of a style rendered earlier and not redone now
    notes = [l for l in (cap.read_text(encoding="utf-8").splitlines() if cap.exists() else [])
             if re.match(r"(rainbow|rwb)_esp\.png:", l) and l.split("_")[0] not in styles and (out / l.split(":")[0]).exists()]
    front = front_layer(surf)                 # same camera for every ESP style
    if auto:
        notes.append("view: --view auto picked --view=" + ",".join(f"{c:.2f}" for c in view))
    for st in styles:
        lim = lims[st]
        shoot(out / f"{st}_esp.png", lambda p: markers(p) or p.add_mesh(
            # no specular: a white glint reads as V ~ 0 in rwb (on the red C=O lobe of PAM3) or as an extremum
            front, scalars="esp", cmap=cmaps[st], clim=(-lim, lim), opacity=0.7, smooth_shading=True, specular=0.0,
            scalar_bar_args=dict(title="ESP (a.u.)\n", fmt="%.3f", n_labels=5, color="black", vertical=True,
                                 position_x=0.88, position_y=0.2, width=0.05, height=0.6,
                                 title_font_size=28, label_font_size=24)))
        notes.append(f"{st}_esp.png: colour scale -{lim} to +{lim} a.u. ({st}; red = negative, blue = positive; "
                     f"values beyond the limits are shown at the end colours; only the surface layer facing the "
                     f"viewer is drawn)")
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
            p.add_text(label, position="upper_left", font_size=20, color="black")
        shoot(out / f"{k}.png", lobes, tilt=0.6)   # ~30 deg tilt: pi lobes above/below a planar molecule both show
        notes.append(f"{k}.png: {k.upper()} isosurfaces at +/-{ORB_ISO} a.u. (orbital value); colours show the phase "
                     f"(green +, purple -), not ESP sign; "
                     f"default view tilted ~30 deg from the ESP view")
    nmap = LinearSegmentedColormap.from_list("nci", ["#0000ff", "#00c000", "#ff0000"])   # nci.png and igm.png
    nbar = dict(title="sign(lambda2)*rho\n(a.u.)\n", fmt="%.3f", n_labels=5, color="black", vertical=True, position_x=0.86,
                position_y=0.2, width=0.05, height=0.6, title_font_size=28, label_font_size=24)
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
                p.add_text("no NCI surface (s = 0.5, rho < 0.05 a.u.)", position="upper_left", font_size=16, color="black")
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
                p.add_text(f"no IGM surface (delta-g_inter = {IGM_ISO} a.u.)", position="upper_left", font_size=16, color="black")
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
        top = float(re.search(r"highest computed state (\S+) eV", (out / "uvvis.csv").read_text().splitlines()[0]).group(1))
        fig, ax = plt.subplots(figsize=(8, 5), dpi=200)
        ax.plot(nm, eps, color="#1f2a44", lw=1.2)
        ax.set_xlim(nm.min(), nm[eps > 1e-3 * eps.max()].max() + 50 if eps.max() > 0 else nm.max())
        ax.axvspan(nm.min(), 1239.84193 / top, color="#d9d9d9", lw=0)
        ax.set_title(f"TD-DFT B3LYP/{UV_BASIS}, {UV_STATES} states, FWHM {UV_FWHM} eV (unvalidated); grey: higher states "
                     f"not computed", fontsize=9,
                     color="#555555", loc="left")
        ax.set_ylim(0, eps.max() * 1.08 if eps.max() > 0 else 1)
        ax.set_xlabel("wavelength (nm)")
        ax.set_ylabel("ε (L mol$^{-1}$ cm$^{-1}$)")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#e5e5e5", lw=0.6)
        fig.savefig(out / "uvvis.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        notes.append(f"uvvis.png: TD-DFT UV-Vis spectrum ({UV_STATES} states, {UV_BASIS}, Gaussian FWHM {UV_FWHM} eV; see the "
                     f"UV-Vis line above); grey: wavelengths below the highest computed state, where states are missing; unvalidated")
    if "surface statistics: " not in method_text(out):   # a run made before calc wrote them: from surf.vtk, no DFT
        notes.append(write_stats(out, surf, sym, xyz).strip())
    for e in ex:
        notes.append(f"ESP {'minimum' if e['kind'] == 'min' else 'maximum'} on the surface (V_s,{e['kind']}): "
                     f"{e['value']:+.4f} a.u., nearest atom {e['atom']}; "
                     + ("marked on the map" if e["front"] else f"on the back side, listed in the corner (--view={e['view']} faces it)"))
        if not e["front"]:
            print(f"V_s,{e['kind']} is on the back side; --view={e['view']} faces it")
    if loc:
        (out / "extrema.txt").write_text(
            f"# local ESP extrema on the surface (vertex beats every vertex within {EXT_R} Å), {len(loc)} found; "
            f"x y z in Å (mol.xyz frame); front = visible in the ESP pictures; drawn = front and of the expected sign "
            f"(minimum V < 0, maximum V > 0)\n"
            "# kind  V (a.u.)  V (kcal/mol)  nearest atom  x y z  front  drawn\n" + "".join(
                f"{e['kind']} {e['value']:+.5f} {e['value'] * 627.5095:+8.2f} {e['atom']} "
                f"{e['point'][0]:.3f} {e['point'][1]:.3f} {e['point'][2]:.3f} {'yes' if e['front'] else 'no'} "
                f"{'yes' if e['drawn'] else 'no'}\n" for e in loc),
            encoding="utf-8")
        nmin = sum(e["kind"] == "min" for e in loc)
        notes.append(f"local ESP extrema: {nmin} minima (cyan balls), {len(loc) - nmin} maxima (gold balls), "
                     f"{sum(not e['front'] for e in loc)} on the back side and "
                     f"{sum(e['front'] and not e['drawn'] for e in loc)} of unexpected sign (minimum V > 0 or maximum "
                     f"V < 0) not drawn; a vertex counts if it is lower (higher) than every surface vertex within {EXT_R} Å; "
                     f"all values in extrema.txt")
    if hbond_lines:
        notes.append("H-bonds drawn: " + (", ".join(f"{sym[h]}{h + 1}···{sym[a]}{a + 1} {np.linalg.norm(xyz[h] - xyz[a]):.2f} Å"
                                                for h, a in hb) or "none") + f" (H on N/O, acceptor > 3 bonds away, < {HB_CUT} Å)")
    cap.write_text(method_text(out) + "\n".join(notes) +
                   f"\nrendering: PyVista {pv.__version__}, VTK {'.'.join(map(str, pv.vtk_version_info))}\n", encoding="utf-8")
    print(f"wrote PNGs to {out}")
