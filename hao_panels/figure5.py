"""Portable A–K components for the surface-based transcriptomics figure."""

from collections import defaultdict
from pathlib import Path
import math
import numpy as np
from figurekit.matrix_sets import exclusive_counts
from .figure3 import Panel, read, fmt
from .fig5_geometry import (
    ROOT,
    BOX,
    CLOUDS,
    RADAR_CENTERS,
    RADAR_COLORS,
    V_CENTERS,
    VENN_COUNTS,
    REGIONS,
    name_fields,
)

GROUP_COLORS = [
    "#c92327",
    "#232d66",
    "#238541",
    "#802987",
    "#e97a30",
    "#f3dd27",
    "#879ac8",
    "#b568a2",
    "#e1c0d9",
    "#8ecfdc",
    "#85bf5f",
    "#e77779",
    "#947fb5",
    "#c84b29",
    "#38a18c",
    "#745a97",
    "#459499",
]
SECTIONS = [
    "#61b030",
    "#2bac38",
    "#59bb91",
    "#1c96bd",
    "#232d66",
    "#7357a5",
    "#ba5597",
    "#c12035",
    "#dd1c24",
]


def index(row, key, count):
    value = int(row[key])
    if value not in range(count):
        raise ValueError(f"{key} must be in 0–{count - 1}")
    return value


def genes(p):
    records = {}
    for row in p.rows("genes"):
        r = index(row, "region", 2)
        s = index(row, "species", 3)
        gene = row["gene"].strip()
        if not gene:
            raise ValueError("A gene identifier is required")
        k = (r, s, gene)
        if k in records and records[k] != row:
            raise ValueError(
                "Conflicting annotations for one gene in one region and species"
            )
        records[k] = row
    return records


def furniture(p):
    p.items.append(
        dict(type="rect", box=[0, 0, p.w, p.h], color="black", edge="none", z=-20)
    )
    mat = {}
    for row in p.rows("matrix"):
        i = index(row, "gene", 5) * 9 + index(row, "roi", 9)
        v = float(row["value"])
        if i in mat or not math.isfinite(v) or not 0 <= v <= 1:
            raise ValueError("Each matrix cell needs one intensity in [0,1]")
        mat[i] = v
    for g in p.layout["art"]:
        role = g["role"]
        if role == "printed_violin" and (not p.ref or p.values.get("effects")):
            continue
        if role == "species_icon" and not p.c.get("source_icons", p.ref):
            continue
        if role == "tissue_outline" and not p.c.get("source_outlines", p.ref):
            continue
        if role == "cloud_annotation" and not p.c.get("cloud_annotations", True):
            continue
        if role == "matrix_cell" and (mat or not p.ref):
            gray = round(255 * (1 - mat.get(g["cell_index"], 0.88)))
            g = dict(g, color=f"#{gray:02x}{gray:02x}{gray:02x}")
        p.raw_path(g)
    for k, s in p.layout["slots"].items():
        if s["role"] != "embedding":
            p.image(k, s["box"], p.paths.get(k))
    fit = p.c.get("image_fit", "fill")
    if fit not in ("contain", "fill"):
        raise ValueError("Image fitting must be contain or fill")
    for it in p.items:
        if it.get("type") == "image":
            it["fit"] = fit
    for it in p.c.get("overlays", []):
        if it["type"] == "image":
            p.image(it["slot"], it["box"], p.paths.get(it["slot"]), 2.9)
        elif it["type"] == "line":
            p.items.append(
                dict(it, points=[[x - p.x, y - p.y] for x, y in it["points"]], z=5)
            )
        else:
            raise ValueError("Overlay type must be image or line")
    for s in p.c.get("scales", []):
        if s["length_um"] is None:
            p.labels[s["label"]] = ""
            continue
        n = float(s["length_um"])
        cal = float(s["um_per_design_px"])
        if not np.isfinite([n, cal]).all() or min(n, cal) <= 0:
            raise ValueError("Scale calibration and length must be positive and finite")
        x, y = s["at"]
        p.items.append(
            dict(
                type="line",
                points=[[x - p.x, y - p.y], [x - p.x + n / cal, y - p.y]],
                color=s["color"],
                width=s["stroke"],
                capstyle="butt",
                z=4,
            )
        )
        p.labels[s["label"]] = f"{n / 1000:g} mm"


def embeddings(p):
    rows = p.rows("coordinates")
    for key, (l, bb) in CLOUDS.items():
        if p.letter != l:
            continue
        if l == "B":
            field = "lobule" if key == "lobules" else "section"
            palette = GROUP_COLORS if key == "lobules" else ["#bbbbbb"] + SECTIONS
        else:
            field = key
            palette = (
                ["#bd272c", "#505d9c", "#e4dddd"]
                if key == "ap"
                else ["#c83442", "#379998", "#dddcdc"]
            )
        mapped = []
        for r in rows:
            if key.startswith("section_"):
                lobule = int(p.c["focus_lobules"][int(key[-1])])
                group = (
                    1 + index(r, "section", len(SECTIONS))
                    if index(r, "lobule", len(GROUP_COLORS)) == lobule
                    else 0
                )
            else:
                group = index(r, field, len(palette))
            mapped.append(dict(x=float(r["x"]), y=float(r["y"]), group=str(group)))
        if key.startswith("section_"):
            mapped.sort(key=lambda r: r["group"] != "0")
        source = p.paths.get(key) if p.ref and not rows else None
        if not rows and not p.ref:
            p.image(key, bb, p.paths.get(key))
            continue
        p.scatter(
            key,
            bb,
            mapped,
            dict(
                category_order=list(map(str, range(len(palette)))),
                palette=palette,
                marker_size=1.5 if key.startswith("section_") else 2.6,
            ),
            source=source,
            interpolation="antialiased",
        )


def violins(p):
    data = p.rows("effects")
    if not data:
        return
    for r in data:
        index(r, "species", 3)
        index(r, "scheme", 3)
    for j, (left, centers) in enumerate(
        [(564, [597, 652, 707]), (755, [788, 843, 898]), (946, [979, 1034, 1089])]
    ):
        rows = [
            dict(group=r["scheme"], value=float(r["value"]))
            for r in data
            if int(r["species"]) == j
        ]
        if not rows:
            continue
        v = [r["value"] for r in rows]
        lo = min(0, min(v))
        hi = max(max(v) * 1.03, lo + 0.01)
        # The three printed tick positions persist when the scale changes.
        top = 405
        bottom = 605
        axis_lo, axis_hi = p.c.get("violin_limits", {}).get(str(j), [lo, hi])
        if not axis_lo < axis_hi or min(v) < axis_lo or max(v) > axis_hi:
            raise ValueError("Violin limits must cover all observations")
        for t in p.layout["text"]:
            tx, ty = t["at"]
            if t["text"] in ("1", "2", "3") and left - 22 < tx < left:
                p.labels[t["key"]] = fmt(
                    axis_lo
                    + (bottom - (ty - 5.7)) / (bottom - top) * (axis_hi - axis_lo)
                )
        groups = [
            dict(key=str(k), x=x - left, half_width=25, color=c)
            for k, (x, c) in enumerate(zip(centers, ["#e066ff", "#ffff00", "#ff0000"]))
        ]
        p.sub(
            "distribution",
            (left, top, 178, bottom - top),
            dict(
                design=dict(size=[178, bottom - top]),
                style="violin",
                violin_frame=dict(
                    groups=groups, xlim=[0, 178], ylim=[axis_lo, axis_hi]
                ),
            ),
            rows,
        )


def radars(p):
    data = p.rows("radar")
    for r in data:
        index(r, "chart", 4)
        index(r, "species", 3)
        index(r, "spoke", 15)
    for c, (cx, cy) in enumerate(RADAR_CENTERS):
        rows = [
            dict(series=r["species"], spoke=r["spoke"], value=float(r["value"]))
            for r in data
            if int(r["chart"]) == c
        ]
        if not rows:
            continue
        size = 232
        left = round(cx - size / 2)
        top = round(cy - size / 2)
        p.sub(
            "radar",
            (left, top, size, size),
            dict(
                design=dict(
                    size=[size, size], center=[cx - left, cy - top], radius=112.2
                ),
                series=sorted({r["series"] for r in rows}),
                spokes=list(map(str, range(15))),
                palette=[
                    RADAR_COLORS[c][int(j)] for j in sorted({r["series"] for r in rows})
                ],
                marker=8.1 if c < 2 else 6.84,
                stroke=4.05 if c < 2 else 3.5,
                limit=p.c.get("radial_limit", 1),
                grid=False,
            ),
            rows,
        )


def venns(p):
    records = genes(p)
    names = [
        "2",
        "0",
        "1",
    ]  # left, right, bottom correspond to mouse, macaque, marmoset
    for j, centers in enumerate(V_CENTERS):
        rows = [dict(gene=g, set=str(s)) for r, s, g in records if r == j]
        pub = (
            dict(zip(REGIONS, VENN_COUNTS[j]))
            if p.ref and not p.values.get("genes")
            else None
        )
        cnt = pub or exclusive_counts(rows, names)
        p.sub(
            "venn3",
            BOX["I"],
            dict(
                design=dict(size=[p.w, p.h]),
                sets=names,
                published_counts=pub,
                palette=["#814335", "#254c40", "#71725f"],
                region_colors=dict(
                    zip(
                        ["110", "101", "011", "111"],
                        ["#90614f", "#ae705b", "#809078", "#b47c65"],
                    )
                ),
                geometry=dict(
                    centers=[[x - p.x, y - p.y] for x, y in centers],
                    diameter=108.65,
                    outline="#f7f7f7",
                    outline_width=1.55,
                ),
                show_counts=False,
            ),
            rows,
        )
        for t in p.layout["text"]:
            if (t["at"][0] > 260) != bool(j):
                continue
            if t["text"].isdigit():
                ix = VENN_COUNTS[j].index(int(t["text"]))
                p.labels[t["key"]] = (
                    str(cnt.get(REGIONS[ix], 0))
                    if (pub or p.values.get("genes"))
                    else ""
                )


def stack_columns(columns, centers, width, colors, *, normalize):
    """Translate the column counts in Hao 5J/K into FigureKit bar records."""
    specs, rows = [], []
    for s, (values, center) in enumerate(zip(columns, centers, strict=True)):
        if any(not np.isfinite(v) or v < 0 for v in values):
            raise ValueError("Stacks require finite, nonnegative values")
        total = sum(values)
        base = 0
        for k, (amount, color) in enumerate(zip(values, colors, strict=True)):
            value = amount / total if normalize and total else amount
            group = f"{s}-{k}"
            specs.append(dict(key=group, x=center, width=width, fill=color, bottom=base))
            rows.append(dict(group=group, value=value))
            base += value
    return specs, rows


def stacks(p):
    reference = p.rows("stacks")
    rec = genes(p)
    totals = defaultdict(float)
    if reference:
        for r in reference:
            totals[int(r["region"]), int(r["species"]), int(r["category"])] = float(
                r["value"]
            )
    else:
        for (r, s, _), row in rec.items():
            if p.letter == "J":
                k = index(row, "layer", 3)
                totals[r, s, k] += 1
            else:
                for k, field in enumerate(("plcb4", "aldoc")):
                    flag = int(row[field])
                    if flag not in (0, 1):
                        raise ValueError(field + " must be 0 or 1")
                    totals[r, s, k] += flag
    jpanel = p.letter == "J"
    colors = ["#6db9a2", "#d37022", "#88c135"] if jpanel else ["#d0df66", "#81cacb"]
    for r in range(2):
        start = ([574.11, 778.91] if jpanel else [1058.70, 1258.72])[r]
        step, width = (51.55, 41.24) if jpanel else (52.84, 42.27)
        bottom = 1958.68 if jpanel else 1953.8
        height = 140.52 if jpanel else 142.0
        total = [sum(totals[r, s, k] for k in range(len(colors))) for s in range(3)]
        maxval = 1 if jpanel else height / [3.773, 2.9707][r]
        if not jpanel and max(total) > maxval:
            old = maxval
            factor = math.ceil(max(total) / old)
            maxval *= factor
            for t in p.layout["text"]:
                if t["text"].isdigit() and (t["at"][0] > 1200) == bool(r):
                    p.labels[t["key"]] = str(int(t["text"]) * factor)
        left = int(start)
        top = math.floor(bottom - height)
        h = math.ceil(bottom) - top
        w = 165
        columns = [[totals[r, s, k] for k in range(len(colors))] for s in range(3)]
        centers = [start - left + s * step + width / 2 for s in range(3)]
        specs, rows = stack_columns(columns, centers, width, colors, normalize=jpanel)
        if totals:
            p.bars(
                (left, top, w, h),
                rows,
                specs,
                [0, w],
                [
                    (bottom - (top + h)) * maxval / height,
                    (bottom - top) * maxval / height,
                ],
            )


def build(letter, settings):
    cfg = read(settings) if isinstance(settings, (str, Path)) else settings
    p = Panel(letter, cfg, root=ROOT, boxes=BOX, number=5)
    for field, original in name_fields(letter).items():
        values = cfg.get("names", {}).get(field)
        if values is None:
            continue
        if len(values) != len(original):
            raise ValueError(f"{field} must have {len(original)} labels")
        mapping = dict(zip(original, values))
        for label in p.layout["text"]:
            if label["text"] in mapping:
                p.labels[label["key"]] = mapping[label["text"]]
    furniture(p)
    method = {
        "B": embeddings,
        "C": embeddings,
        "D": violins,
        "E": radars,
        "I": venns,
        "J": stacks,
        "K": stacks,
    }.get(letter)
    if method:
        method(p)
    return p.finish()
