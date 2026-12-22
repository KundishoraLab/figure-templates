"""Area/diameter-coded categorical matrices and three-set overlap counts."""

from collections import Counter
import math
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse, Polygon
from .model import Field, register


def levels(rows, key, configured):
    names = (
        list(configured) if configured else list(dict.fromkeys(r[key] for r in rows))
    )
    if len(set(names)) != len(names) or any(r[key] not in names for r in rows):
        raise ValueError(f"Unexpected or duplicate {key} category")
    return names


@register(
    "dot_matrix",
    "Categorical dot matrix",
    "Matrix",
    "row,column,value",
    "One dot per row, column and optional series. Size scales linearly in diameter or area.",
    params={
        "rows": Field("json", []),
        "columns": Field("json", []),
        "series": Field("json", []),
        "palette": Field("json", ["#477d8b"]),
        "limits": Field("json", [0, 1]),
        "max_diameter": Field("number", 12, low=0.1, high=200),
        "min_diameter": Field("number", 0, low=0, high=20),
        "size_scale": Field("choice", "diameter", choices=("diameter", "area")),
        "color_by": Field("choice", "series", choices=("series", "row", "value")),
        "color_limits": Field("json", [0, 1]),
        "reference_geometry": Field("bool", False),
        "design": Field("json", None),
    },
    example=[{"row": "A", "column": "X", "value": 0.5}],
    aliases=("marker dot plot", "correlation dot matrix"),
)
def dot_matrix(g):
    o = g.opts
    frame = g.frame
    if frame is None:
        from .design import Frame

        frame = Frame(g, (g.width, g.height))
    left, top, w, h = frame.spec.get(
        "grid_box", [0.1 * frame.w, 0.14 * frame.h, 0.8 * frame.w, 0.76 * frame.h]
    )
    rows = levels(g.rows, "row", o["rows"])
    cols = levels(g.rows, "column", o["columns"])
    data = [{**r, "series": r.get("series", "")} for r in g.rows]
    series = levels(data, "series", o["series"])
    lo, hi = o["limits"]
    if not hi > lo or o["min_diameter"] > o["max_diameter"]:
        raise ValueError("Invalid symbol scale")
    ref = o["reference_geometry"]
    if ref and g.panel["source"] != "reference":
        raise ValueError("Exact printed dot sizes are reference-only")
    cmap = None
    if o["color_by"] == "value":
        if len(o["palette"]) < 2 or not o["color_limits"][0] < o["color_limits"][1]:
            raise ValueError(
                "Continuous dot colors need two or more colors and increasing limits"
            )
        cmap = LinearSegmentedColormap.from_list("dot_values", o["palette"])
    seen = set()
    xs = []
    ys = []
    sizes = []
    colors = []
    for r in data:
        key = (r["row"], r["column"], r["series"])
        if key in seen:
            raise ValueError("Duplicate dot matrix cell")
        seen.add(key)
        v = float(r["value"])
        if not np.isfinite(v) or not lo <= v <= hi:
            raise ValueError("Value outside dot size scale")
        f = (v - lo) / (hi - lo)
        diam = o["min_diameter"] + (o["max_diameter"] - o["min_diameter"]) * (
            math.sqrt(f) if o["size_scale"] == "area" else f
        )
        cidx = rows.index(key[0]) if o["color_by"] == "row" else series.index(key[2])
        color = o["palette"][cidx % len(o["palette"])]
        if cmap is not None:
            vcolor = float(r["color_value"])
            clo, chi = o["color_limits"]
            if not np.isfinite(vcolor):
                raise ValueError("Invalid dot color value")
            color = cmap(np.clip((vcolor - clo) / (chi - clo), 0, 1))
        ix = cols.index(key[1])
        iy = rows.index(key[0]) * len(series) + series.index(key[2])
        x = left + w * ix / max(1, len(cols) - 1)
        y = top + h * iy / max(1, len(rows) * len(series) - 1)
        if ref:
            diam = float(r["printed_diameter"])
            color = r["printed_color"]
            x += float(r.get("dx", 0))
            y += float(r.get("dy", 0))
        xs.append(x)
        ys.append(y)
        sizes.append((diam * frame.u) ** 2)
        colors.append(color)
    ax = g.axes(0, 0, 1, 1)
    ax.set_axis_off()
    ax.set(xlim=(0, frame.w), ylim=(frame.h, 0))
    ax.scatter(xs, ys, s=sizes, c=colors, edgecolors="none", clip_on=True)
    ax.patch.set_visible(False)


REGIONS = ("100", "110", "010", "111", "101", "011", "001")


def exclusive_counts(records, names):
    if len(names) != 3 or len(set(names)) != 3:
        raise ValueError("Supply three distinct set names")
    memberships = {}
    for r in records:
        gene = r["gene"]
        set_name = r["set"]
        if not gene or set_name not in names:
            raise ValueError("Incomplete or unknown set membership")
        memberships.setdefault(gene, set()).add(set_name)
    return Counter(
        "".join("1" if s in sets else "0" for s in names)
        for sets in memberships.values()
    )


@register(
    "venn3",
    "Three overlapping sets",
    "Sets",
    description="One gene/set membership per row. Seven exclusive counts are calculated from unique genes.",
    params={
        "sets": Field("json", ["Set 1", "Set 2", "Set 3"]),
        "geometry": Field("json", {}),
        "palette": Field("json", ["#e7ab7e", "#be739a", "#df936e"]),
        "published_counts": Field("json", None),
        "comparisons": Field("json", []),
        "region_colors": Field("json", {}),
        "show_counts": Field("bool", True),
        "design": Field("json", None),
    },
    example=[{"gene": "g1", "set": "Set 1"}, {"gene": "g1", "set": "Set 2"}],
    aliases=("three-set Venn", "gene overlap"),
)
def venn3(g):
    from .design import Frame

    o = g.opts
    fr = g.frame or Frame(g, (g.width, g.height))
    geo = o["geometry"]
    centers = geo.get(
        "centers",
        [
            [0.38 * fr.w, 0.45 * fr.h],
            [0.63 * fr.w, 0.45 * fr.h],
            [0.50 * fr.w, 0.65 * fr.h],
        ],
    )
    diameter = geo.get("diameter", min(fr.w, fr.h) * 0.47)
    bounds = [
        g.rect(*fr.rect(x - diameter / 2, y - diameter / 2, diameter, diameter))
        for x, y in centers
    ]

    def circle(box, **style):
        left, bottom, width, height = box
        g.fig.add_artist(
            Ellipse(
                (left + width / 2, bottom + height / 2),
                width,
                height,
                transform=g.fig.transFigure,
                **style,
            )
        )

    explicit = o["region_colors"]
    for box, color in zip(bounds, o["palette"], strict=True):
        circle(
            box,
            facecolor=color,
            alpha=1 if explicit else 0.66,
            edgecolor="none",
            zorder=1,
        )
    if explicit:
        # The boundary of a convex disk intersection consists of arcs of its circles.
        theta = np.linspace(0, 2 * np.pi, 721)
        unit = np.column_stack([np.cos(theta), np.sin(theta)])
        for region in ("110", "101", "011", "111"):
            if region not in explicit:
                raise ValueError("Supply colors for all four overlaps")
            chosen = np.array([v for j, v in enumerate(centers) if region[j] == "1"])
            points = (chosen[:, None, :] + diameter / 2 * unit).reshape(-1, 2)
            keep = np.all(
                np.linalg.norm(points[:, None] - chosen, axis=2) <= diameter / 2 + 1e-7,
                axis=1,
            )
            edge = points[keep]
            if len(edge) > 2:
                center = edge.mean(axis=0)
                order = np.argsort(
                    np.arctan2(edge[:, 1] - center[1], edge[:, 0] - center[0])
                )
                vertices = [fr.pt(*pt) for pt in edge[order]]
                g.fig.add_artist(
                    Polygon(
                        vertices,
                        closed=True,
                        transform=g.fig.transFigure,
                        facecolor=explicit[region],
                        edgecolor="none",
                        zorder=2,
                    )
                )
    for box in bounds:
        circle(box, facecolor="none", edgecolor=geo.get("outline", "#645950"), lw=geo.get("outline_width", 0.85) * fr.u, zorder=3)
    counts = o["published_counts"]
    if counts is not None:
        if g.panel["source"] != "reference" or g.rows:
            raise ValueError("Published counts require a reference with no memberships")
        if set(counts) != set(REGIONS):
            raise ValueError("Supply all seven exclusive regions")
    else:
        counts = exclusive_counts(g.rows, o["sets"])
    if o["show_counts"]:
        at = geo.get(
            "counts",
            [
                [0.30, 0.44],
                [0.5, 0.38],
                [0.70, 0.44],
                [0.5, 0.53],
                [0.4, 0.62],
                [0.6, 0.62],
                [0.5, 0.76],
            ],
        )
        for k, (x, y) in zip(REGIONS, at, strict=True):
            if "counts" not in geo:
                x, y = x * fr.w, y * fr.h
            fr.text(
                x,
                y,
                str(counts.get(k, 0)),
                geo.get("size", 13),
                color="#171310",
                zorder=5,
            )
    for pair, it in zip(o["comparisons"], geo.get("p_slots", [])):
        if pair:
            kw = (
                {"ha": "left", "va": "baseline", "rotation_mode": "anchor"}
                if geo.get("p_baseline")
                else {}
            )
            fr.text(*it[:2], pair, geo.get("size", 13), rotation=it[2], zorder=5, **kw)
