"""builds the pest++ logo files in this folder.

the look carries over from the old logo (documentation/pestpplogo.png): heavy PEST++ letters
cut out of a gray plate, with blue showing through, a blue frame, and the tagline with the P
and Est picked out. new: the letters are drawn here from simple shapes (no font needed), the
style is flat, and in place of the old math, what shows through the letters is an ensemble of
realizations - wide on the left, narrowing to the right as the data comes in, with the best
estimate in amber.

the tagline uses DejaVu Sans Bold (ships with matplotlib, free license), turned into outlines
so the svg looks the same everywhere.

run: python make_logo.py   (writes the svg and png files next to this script)
"""
import os
import numpy as np
from shapely.geometry import box, LineString, Polygon, MultiPolygon
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from shapely import affinity


def arc_points(cx, cy, r, a0, a1, n=64):
    # points on a circle, angles in degrees, y down (svg style)
    a = np.radians(np.linspace(a0, a1, n))
    return list(zip(cx + r * np.cos(a), cy + r * np.sin(a)))


def letter_shapes():
    # cap height 100, y down. each letter built at x=0, returned with its width
    stem = 24
    bar = 22
    shapes = {}

    # P: stem plus a bowl made by fattening a centerline
    bowl_line = LineString([(stem / 2, bar / 2), (46, bar / 2)] + arc_points(46, 34, 23, -90, 90)[1:] + [(stem / 2, 57)])
    p = unary_union([box(0, 0, stem, 100), bowl_line.buffer(bar / 2, cap_style="flat", join_style="mitre")])
    shapes["P"] = p

    # E
    shapes["E"] = unary_union([box(0, 0, stem, 100), box(0, 0, 68, bar), box(0, 39, 60, 61), box(0, 78, 68, 100)])

    # S: two stacked oval bowls on one centerline, fattened. the line runs from the upper
    # right terminal, over the top, down through the middle, round the bottom to the lower left
    sw = 22
    ry = (100 - sw) / 4.0
    rx = 27
    def oval(cx, cy, a0, a1, n=120):
        a = np.radians(np.linspace(a0, a1, n))
        return list(zip(cx + rx * np.cos(a), cy + ry * np.sin(a)))
    upper = oval(rx + sw / 2, sw / 2 + ry, -32, -270)
    lower = oval(rx + sw / 2, 100 - sw / 2 - ry, -90, 148)
    s_line = LineString(upper + lower[1:])
    s = s_line.buffer(sw / 2, cap_style="flat", join_style="round", quad_segs=16)
    shapes["S"] = affinity.translate(s, -s.bounds[0], -s.bounds[1])

    # T
    shapes["T"] = unary_union([box(0, 0, 76, bar), box(26, 0, 26 + stem, 100)])

    # +: smaller than the caps and centered on them, like the old logo
    arm = 20
    span = 62
    plus = unary_union([box((span - arm) / 2, 0, (span + arm) / 2, span), box(0, (span - arm) / 2, span, (span + arm) / 2)])
    shapes["+"] = affinity.translate(plus, 0, 50 - span / 2)
    return shapes


def set_word(text, gap=12):
    # lays out the letters left to right, returns the union and the total width
    shapes = letter_shapes()
    x = 0.0
    placed = []
    for ch in text:
        g = shapes[ch]
        g = affinity.translate(g, x - g.bounds[0], 0)
        placed.append(g)
        x = g.bounds[2] + gap
    return unary_union(placed), x - gap


def ensemble_lines(x0, x1, y_mid, n_real=34, seed=11):
    # realization traces: wide spread on the left, narrowing to the right. returns the
    # traces and the best estimate line
    rng = np.random.default_rng(seed)
    x = np.linspace(x0, x1, 400)
    t = (x - x0) / (x1 - x0)
    center = y_mid + 9 * np.sin(2 * np.pi * (0.9 * t + 0.1)) * (0.4 + 0.6 * t)
    spread = 62 * (1 - t) ** 1.6 + 3.5
    lines = []
    for _ in range(n_real):
        # each realization is a smooth curve: an offset plus one slow bend, both scaled by
        # the spread so they all close in on the best estimate to the right
        z = rng.normal()
        amp = rng.normal(0, 0.45)
        f = rng.uniform(0.35, 0.9)
        ph = rng.uniform(0, 2 * np.pi)
        y = center + spread * (0.8 * z + amp * np.sin(2 * np.pi * f * t + ph))
        lines.append(np.column_stack([x, y]))
    best = np.column_stack([x, center])
    return lines, best


def tagline_outline(parts, width, height, y_top, x_left):
    # turns the tagline into outlines with DejaVu Sans Bold. parts is a list of (text, picked)
    # where picked marks the P and Est. returns a list of (shapely geometry, picked)
    from matplotlib.textpath import TextPath, text_to_path
    from matplotlib.font_manager import FontProperties
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    full = "".join(p[0] for p in parts)
    ext = TextPath((0, 0), full, size=10, prop=fp).get_extents()
    # squeeze across to fit the width; height is the cap size
    sx = width / ext.width
    sy = height / 10.0
    # per-character x positions from matplotlib's own layout, so each letter can be colored
    font = text_to_path._get_font(fp)
    font.set_size(text_to_path.FONT_SCALE, text_to_path.DPI)
    glyph_info, glyph_map, rects = text_to_path.get_glyphs_with_font(font, full, return_new_glyphs_only=False)
    xpos = [g[1] for g in glyph_info]
    scale = 10.0 / text_to_path.FONT_SCALE
    picked_idx = set()
    i = 0
    for text, picked in parts:
        if picked:
            picked_idx.update(range(i, i + len(text)))
        i += len(text)
    geoms = []
    for k, ch in enumerate(full):
        if ch == " ":
            continue
        tp = TextPath((xpos[k] * scale, 0), ch, size=10, prop=fp)
        polys = path_to_shapely(tp)
        if polys is None:
            continue
        geoms.append((polys, k in picked_idx))
    # fit to the box: x squeezed to width, y flipped (text paths are y up) and sized
    res = []
    x_off = ext.x0
    for g, picked in geoms:
        g = affinity.translate(g, -x_off, 0)
        g = affinity.scale(g, xfact=sx, yfact=-sy, origin=(0, 0))
        g = affinity.translate(g, x_left, y_top + height * 0.76)
        res.append((g, picked))
    return res, sx


def path_to_shapely(mpl_path):
    # matplotlib path (with holes as extra rings) -> shapely, using even-odd nesting
    rings = [np.asarray(p) for p in mpl_path.to_polygons(closed_only=True) if len(p) > 3]
    if not rings:
        return None
    polys = [Polygon(r).buffer(0) for r in rings]
    polys.sort(key=lambda p: -p.area)
    result = None
    for p in polys:
        if result is None:
            result = p
        elif result.contains(p.representative_point()) and any(q.contains(p) for q in polys if q is not p and q.area > p.area):
            result = result.difference(p)
        else:
            result = result.union(p)
    return result


def svg_path(geom, precision=2):
    # shapely polygon(s) -> svg path data, holes as their own rings (use fill-rule evenodd)
    if geom.is_empty:
        return ""
    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    f = "{:." + str(precision) + "f}"
    d = []
    for p in polys:
        p = orient(p)
        for ring in [p.exterior] + list(p.interiors):
            c = list(ring.coords)
            d.append("M" + " L".join(f.format(x) + " " + f.format(y) for x, y in c[:-1]) + " Z")
    return " ".join(d)


def build(kind):
    # kind: "banner" (letters + tagline), "wordmark" (letters only), "icon" (P++ square)
    colors = {
        "field_top": "#6c70e4",
        "field_bot": "#3f42b3",
        "frame": "#3a3da6",
        "plate_top": "#eceef4",
        "plate_bot": "#d8dbe6",
        "trace": "#ffffff",
        "best": "#f5b83d",
        "shadow": "#14164a",
        "tag": "#2b2d42",
        "tag_pick": "#3f42b3",
    }
    frame = 7
    if kind == "icon":
        shapes = letter_shapes()
        p = shapes["P"]
        small = affinity.scale(shapes["+"], 0.7, 0.7, origin=(0, 50))
        small = affinity.translate(small, -small.bounds[0], 0)
        sw = small.bounds[2]
        x_pl = p.bounds[2] + 8
        plus1 = affinity.translate(small, x_pl, 0)
        plus2 = affinity.translate(small, x_pl + sw + 6, 0)
        letters = unary_union([p, plus1, plus2])
        w = x_pl + 2 * sw + 6
        side = w + 34
        ox = (side - w) / 2
        oy = (side - 100) / 2
        letters = affinity.translate(letters, ox, oy)
        W, H = side + 2 * frame, side + 2 * frame
        letters = affinity.translate(letters, frame, frame)
        plate = box(frame, frame, W - frame, H - frame)
        radius_outer, radius_plate = 22, 16
        tag = []
        lines_x = (frame, W - frame)
        y_mid = frame + oy + 50
    else:
        letters, w = set_word("PEST++")
        pad_x, pad_top = 34, 28
        pad_bot = 58 if kind == "banner" else 28
        W = w + 2 * pad_x + 2 * frame
        H = 100 + pad_top + pad_bot + 2 * frame
        letters = affinity.translate(letters, frame + pad_x, frame + pad_top)
        plate = box(frame, frame, W - frame, H - frame)
        radius_outer, radius_plate = 14, 9
        tag = []
        if kind == "banner":
            parts = [("Software Suite for ", False), ("P", True), ("arameter ", False), ("Est", True),
                     ("imation, Uncertainty Quantification, Management Optimization, and Sensitivity Analysis", False)]
            tag, _ = tagline_outline(parts, w, 13, frame + pad_top + 100 + 17, frame + pad_x)
        lines_x = (frame + pad_x - 10, W - frame - pad_x + 10)
        y_mid = frame + pad_top + 50

    holes = letters
    plate_cut = plate.difference(holes)
    # inset shadow along the top and left edges inside each cut, like the old logo's depth
    shadow = holes.difference(affinity.translate(holes, 2.2, 3.0))
    traces, best = ensemble_lines(lines_x[0], lines_x[1], y_mid)
    return dict(W=W, H=H, frame=frame, colors=colors, holes=holes, plate=plate_cut, shadow=shadow,
                traces=traces, best=best, tag=tag, r_out=radius_outer, r_plate=radius_plate)


def write_svg(d, fname, title):
    c = d["colors"]
    W, H, fr = d["W"], d["H"], d["frame"]
    out = []
    out.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {0:.1f} {1:.1f}" width="{0:.0f}" height="{1:.0f}" role="img" aria-label="{2}">'.format(W, H, title))
    out.append("<title>{0}</title>".format(title))
    out.append("<defs>")
    out.append('<linearGradient id="field" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{0}"/><stop offset="1" stop-color="{1}"/></linearGradient>'.format(c["field_top"], c["field_bot"]))
    out.append('<linearGradient id="plate" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{0}"/><stop offset="1" stop-color="{1}"/></linearGradient>'.format(c["plate_top"], c["plate_bot"]))
    out.append('<clipPath id="cuts"><path fill-rule="evenodd" d="{0}"/></clipPath>'.format(svg_path(d["holes"])))
    out.append('<clipPath id="platebox"><rect x="{0}" y="{0}" width="{1:.1f}" height="{2:.1f}" rx="{3}"/></clipPath>'.format(fr, W - 2 * fr, H - 2 * fr, d["r_plate"]))
    out.append("</defs>")
    # blue frame and field
    out.append('<rect width="{0:.1f}" height="{1:.1f}" rx="{2}" fill="{3}"/>'.format(W, H, d["r_out"], c["frame"]))
    out.append('<rect x="{0}" y="{0}" width="{1:.1f}" height="{2:.1f}" rx="{3}" fill="url(#field)"/>'.format(fr, W - 2 * fr, H - 2 * fr, d["r_plate"]))
    # realizations, only seen through the cut letters
    out.append('<g clip-path="url(#cuts)" fill="none" stroke-linecap="round" stroke-linejoin="round">')
    for ln in d["traces"]:
        pts = " ".join("{0:.1f},{1:.1f}".format(x, y) for x, y in ln[::4])
        out.append('<polyline points="{0}" stroke="{1}" stroke-opacity="0.42" stroke-width="1.3"/>'.format(pts, c["trace"]))
    pts = " ".join("{0:.1f},{1:.1f}".format(x, y) for x, y in d["best"][::4])
    out.append('<polyline points="{0}" stroke="{1}" stroke-width="3.2"/>'.format(pts, c["best"]))
    out.append('<path fill-rule="evenodd" d="{0}" fill="{1}" fill-opacity="0.38"/>'.format(svg_path(d["shadow"]), c["shadow"]))
    out.append("</g>")
    # the plate with the letters cut out
    out.append('<g clip-path="url(#platebox)"><path fill-rule="evenodd" d="{0}" fill="url(#plate)"/></g>'.format(svg_path(d["plate"])))
    for g, picked in d["tag"]:
        out.append('<path fill-rule="evenodd" d="{0}" fill="{1}"/>'.format(svg_path(g), c["tag_pick"] if picked else c["tag"]))
    out.append("</svg>")
    with open(fname, "w") as f:
        f.write("\n".join(out) + "\n")


def write_png(d, fname, px_width):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import PathPatch, FancyBboxPatch
    from matplotlib.path import Path
    c = d["colors"]
    W, H, fr = d["W"], d["H"], d["frame"]

    def to_patch(geom, **kw):
        polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
        verts, codes = [], []
        for p in polys:
            p = orient(p)
            for ring in [p.exterior] + list(p.interiors):
                cc = np.asarray(ring.coords)
                verts.extend(cc.tolist())
                codes.extend([Path.MOVETO] + [Path.LINETO] * (len(cc) - 2) + [Path.CLOSEPOLY])
        return PathPatch(Path(verts, codes), **kw)

    dpi = 100
    fig = plt.figure(figsize=(px_width / dpi, px_width / dpi * H / W), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    fig.patch.set_alpha(0)
    outer = FancyBboxPatch((0, 0), W, H, boxstyle="round,pad=0,rounding_size={0}".format(d["r_out"]), fc=c["frame"], ec="none")
    ax.add_patch(outer)
    inner = FancyBboxPatch((fr, fr), W - 2 * fr, H - 2 * fr, boxstyle="round,pad=0,rounding_size={0}".format(d["r_plate"]), fc="none", ec="none")
    ax.add_patch(inner)
    grad = np.linspace(0, 1, 256)[:, None]
    top = np.array(matplotlib.colors.to_rgb(c["field_top"]))
    bot = np.array(matplotlib.colors.to_rgb(c["field_bot"]))
    img = top[None, None, :] * (1 - grad[..., None]) + bot[None, None, :] * grad[..., None]
    im = ax.imshow(img, extent=(fr, W - fr, H - fr, fr), aspect="auto", zorder=1)
    im.set_clip_path(inner)
    cuts = to_patch(d["holes"], fc="none", ec="none")
    ax.add_patch(cuts)
    for ln in d["traces"]:
        l, = ax.plot(ln[:, 0], ln[:, 1], color=c["trace"], alpha=0.42, lw=1.3 * px_width / W * 0.75, zorder=2, solid_capstyle="round")
        l.set_clip_path(cuts)
    l, = ax.plot(d["best"][:, 0], d["best"][:, 1], color=c["best"], lw=3.2 * px_width / W * 0.75, zorder=3)
    l.set_clip_path(cuts)
    sh = to_patch(d["shadow"], fc=c["shadow"], alpha=0.38, ec="none", zorder=4)
    ax.add_patch(sh)
    sh.set_clip_path(cuts)
    plate = to_patch(d["plate"], ec="none", zorder=5, fc=c["plate_top"])
    ax.add_patch(plate)
    # plate gradient: draw the gradient image clipped to the plate shape
    ptop = np.array(matplotlib.colors.to_rgb(c["plate_top"]))
    pbot = np.array(matplotlib.colors.to_rgb(c["plate_bot"]))
    pimg = ptop[None, None, :] * (1 - grad[..., None]) + pbot[None, None, :] * grad[..., None]
    pim = ax.imshow(pimg, extent=(fr, W - fr, H - fr, fr), aspect="auto", zorder=6)
    pim.set_clip_path(plate)
    plate.set_visible(True)
    for g, picked in d["tag"]:
        ax.add_patch(to_patch(g, fc=c["tag_pick"] if picked else c["tag"], ec="none", zorder=7))
    fig.savefig(fname, dpi=dpi, transparent=True)
    plt.close(fig)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    for kind, px in (("banner", 2000), ("wordmark", 1600), ("icon", 512)):
        d = build(kind)
        write_svg(d, os.path.join(here, "pestpp_logo_{0}.svg".format(kind)), "PEST++")
        write_png(d, os.path.join(here, "pestpp_logo_{0}.png".format(kind)), px)
        print("wrote pestpp_logo_{0}.svg/.png".format(kind))


if __name__ == "__main__":
    main()
