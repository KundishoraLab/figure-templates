"""Data-bound panels for the layer-enriched expression figure."""

from collections import Counter
import math
import numpy as np
from figurekit.matrix_sets import exclusive_counts
from .figure3 import Panel, read
from .fig4_geometry import ROOT, BOX, REGIONS, DOT_GRADIENT, PALETTE


def near_key(p, x, y, predicate):
    choices = [t for t in p.layout["text"] if predicate(t["text"])]
    return min(choices, key=lambda t: math.hypot(t["at"][0] - x, t["at"][1] - y))["key"]


def aggregate(rows, reference):
    results = [Counter() for _ in range(3)]
    for row in rows:
        if int(row["layer"]) not in range(3):
            raise ValueError("Layer index must be 0, 1 or 2")
    if reference:
        for row in rows:
            i = int(row["layer"])
            key = row["membership"]
            if key not in REGIONS[i] or key in results[i] or int(row["count"]) < 0:
                raise ValueError("Invalid intersection aggregate")
            results[i][key] = int(row["count"])
    else:
        for i in range(3):
            group = [
                dict(gene=r["gene"], set=r["species"])
                for r in rows
                if int(r["layer"]) == i
            ]
            results[i] = exclusive_counts(group, ["0", "1", "2"])
    return results


def total(sets, species):
    return sum(n for k, n in sets.items() if k[species] == "1")


def ticks(p, keys, step):
    for index, key in enumerate(keys):
        p.labels[key] = f"{index * step:,}"


def nice_step(peak, divisions):
    raw = max(1, peak / divisions)
    power = 10 ** math.floor(math.log10(raw))
    return int(next(n for n in (1, 2, 2.5, 5, 10) if n >= raw / power) * power) or 1


def draw_cd(p, geom):
    rows = p.rows("counts" if p.ref else "genes")
    counts = aggregate(rows, p.ref)
    if p.letter == "C":
        if not rows:
            return
        values = [total(c, j) for c in counts for j in range(3)]
        step = 2500 if p.ref else nice_step(max(values), 4)
        if not p.ref:
            ticks(p, p.c["y_tick_keys"][0], step)
        box = [63.0, 415.0, 137.0, 262.47]
        sc = 61.95 / step
        spec = [
            dict(key=str(k), x=g[0], width=g[2], fill=p.c["species_colors"][k % 3])
            for k, g in enumerate(geom["c"])
        ]
        p.bars(
            box,
            [dict(group=str(k), value=v) for k, v in enumerate(values)],
            spec,
            [63, 200],
            [0, box[3] / sc],
        )
        return
    colors = p.c["membership_colors"]
    for layer, spec in enumerate(geom["d"]):
        # Use the printed order as a stable tiebreaker when replacement counts coincide.
        order = (
            REGIONS[layer]
            if p.ref or not rows
            else sorted(REGIONS[layer], key=lambda k: -counts[layer][k])
        )
        source_steps = [1000, 1000, 40]
        source_ticks = [41.53, 74.56, 67.14]
        step = (
            source_steps[layer]
            if p.ref or not rows
            else nice_step(max(counts[layer].values(), default=0), [5, 3, 3][layer])
        )
        if layer == 2 and rows and not p.ref:
            # The fixed legend occupies the space above the last three columns.
            step = max(
                step, nice_step(max(counts[layer].get(k, 0) for k in order[4:]), 1.24)
            )
        scale = source_ticks[layer] / step
        specs = []
        data = []
        if rows and not p.ref:
            ticks(p, p.c["y_tick_keys"][layer], step)
        for i, key in enumerate(order):
            cx, base, bw, _ = spec[i]
            val = counts[layer].get(key, 0)
            specs.append(dict(key=key, x=cx, width=bw, fill=colors[key]))
            data.append(dict(group=key, value=val))
            if not p.ref and rows:
                p.items.append(
                    dict(
                        type="text",
                        text=f"{val:,}",
                        at=[cx - p.x, base - val * scale - 5 - p.y],
                        size=13.98,
                        ha="center",
                        va="baseline",
                        z=8,
                    )
                )
            for j, ch in enumerate(key):
                y = [720.12, 695.35, 670.58][j]
                dia = 4.59
                p.items.append(
                    dict(
                        type="ellipse",
                        box=p.local([cx - dia / 2, y - dia / 2, dia, dia]),
                        color=(colors[key] if colors[key] != "#000000" else "#3a3b3b")
                        if ch == "1"
                        else "#e5e6e6",
                        edge="none",
                        z=3.6,
                    )
                )
            selected = [
                y for bit, y in zip(key, [720.12, 695.35, 670.58]) if bit == "1"
            ]
            if len(selected) > 1:
                p.items.append(
                    dict(
                        type="line",
                        points=[
                            [cx - p.x, min(selected) - p.y],
                            [cx - p.x, max(selected) - p.y],
                        ],
                        width=1.31,
                        color=colors[key],
                        z=3.5,
                    )
                )
        if rows:
            left = spec[0][0] - 30
            right = spec[-1][0] + 30
            top = 425
            bottom = spec[0][1]
            p.bars(
                [left, top, right - left, bottom - top],
                data,
                specs,
                [left, right],
                [0, (bottom - top) / scale],
            )


def schematic(p):
    rows = p.rows("matrix")
    if not rows:
        return
    sections = list(dict.fromkeys(r["section"] for r in rows))
    genes = list(dict.fromkeys(r["gene"] for r in rows))
    ids = sorted({int(r["partition"]) for r in rows})
    if (
        len(sections) < 2
        or len(genes) < 4
        or len(ids) < 4
        or ids[0] != 1
        or ids != list(range(1, ids[-1] + 1))
    ):
        raise ValueError(
            "The schematic uses two sections, four genes and four or more consecutive partitions starting at 1"
        )
    matrix = {}
    for r in rows:
        key = (r["section"], r["gene"], int(r["partition"]))
        v = int(r["count"])
        if not key[0] or not key[1] or key in matrix or v < 0:
            raise ValueError("Each section/gene/partition needs one nonnegative count")
        matrix[key] = v
    for tag in p.c["partition_keys"]:
        p.labels[tag] = str(ids[-1])
    p.labels[p.c["last_layer_key"]] = f"Layer {ids[-1]}"
    for k, sec in zip(p.c["section_keys"], [sections[0], sections[-1]]):
        p.labels[k] = sec
    chosen = genes[:3] + genes[-1:]
    for k, g in zip(p.c["gene_keys"], chosen):
        p.labels[k] = g
    for tags, g in zip(p.c["matrix_keys"], chosen):
        for tag, (sec, idx) in zip(
            tags,
            [(s, k) for s in (sections[0], sections[-1]) for k in (ids[:2] + ids[-2:])],
        ):
            if (sec, g, idx) not in matrix:
                raise ValueError("Missing displayed section/gene/partition entry")
            p.labels[tag] = str(matrix[sec, g, idx])


def embeddings(p):
    rows = p.rows("embedding")
    if any(
        str(r["layer"]) not in ("0", "1", "2")
        or str(r["species"]) not in ("0", "1", "2")
        for r in rows
    ):
        raise ValueError("Layer and species must use indices 0–2")
    for j, (slot, meta) in enumerate(p.layout["slots"].items()):
        if rows and p.paths.get(slot):
            raise ValueError("Choose an embedding table or prepared clouds")
        opts = dict(
            marker_size=2.4,
            category_order=["other", "0", "1", "2"],
            palette=["#bebdbd", *p.c["species_colors"]],
        )
        if p.ref:
            p.scatter(slot, meta["box"], [], opts, p.paths[slot])
        elif rows:
            ordered = sorted(rows, key=lambda r: int(r["layer"]) == j)
            data = [
                dict(
                    x=r["x"],
                    y=r["y"],
                    group=r["species"] if int(r["layer"]) == j else "other",
                )
                for r in ordered
            ]
            p.scatter(slot, meta["box"], data, opts)
        else:
            p.image(slot, meta["box"], p.paths.get(slot))


def expression_rows(p, geom):
    depth = p.rows("profiles")
    dots = p.rows("dots")
    if any(
        int(r["row"]) not in range(3) or int(r["species"]) not in range(3)
        for r in depth + dots
    ):
        raise ValueError("Row and species must use indices 0–2")
    offset = 0 if p.letter == "E" else 3
    for j in range(3):
        f = j + offset
        geo = geom["profiles"][f]
        xx, yy, w, h = geo["box"]
        scale = p.c["profile_scale"][j]
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("Profile scale must be positive")
        if not p.ref and scale != 1:
            for tag, value in p.c["profile_ticks"][j].items():
                p.labels[tag] = f"{value * scale:g}"
        rows = [r for r in depth if int(r["row"]) == j]
        if rows:
            rows = sorted(rows, key=lambda r: (int(r["species"]), float(r["depth"])))
            series = list(dict.fromkeys(r["species"] for r in rows))
            data = [
                dict(
                    group=r["species"],
                    x=r["depth"],
                    y=r["expression"],
                    low=r.get("low", ""),
                    high=r.get("high", ""),
                )
                for r in rows
            ]
            palette = geo["colors"] if p.ref else p.c["species_colors"]
            p.sub(
                "line",
                geo["box"],
                dict(
                    design=dict(size=[w, h]),
                    trace_only=True,
                    stroke=1.55,
                    markers=False,
                    legend=False,
                    palette=[palette[int(k)] for k in series],
                    xlim=[
                        (xx - geo["center"]) / geo["half"],
                        (xx + w - geo["center"]) / geo["half"],
                    ],
                    ylim=[
                        scale * (geo["zero"] - (yy + h)) / geo["unit"],
                        scale * (geo["zero"] - yy) / geo["unit"],
                    ],
                ),
                data,
            )
        m = geom["dots"][f]
        dx = m["x"]
        dy = m["y"]
        leg = m["legend"]
        mult = float(p.c["fraction_scale"][j])
        crange = p.c["mean_range"][j]
        if not mult > 0 or not crange[1] > crange[0]:
            raise ValueError("Invalid dot legend scale")
        if not p.ref:
            for v, diam, key in leg:
                p.labels[key] = f"{v * mult:g}"
            for k, key in enumerate(p.c["mean_tick_keys"][j]):
                p.labels[key] = f"{crange[0] + (crange[1] - crange[0]) * k / 4:.2f}"
        rows = [r for r in dots if int(r["row"]) == j]
        if not rows:
            continue
        a, b = np.polyfit(
            np.sqrt([v * mult for v, d, key in leg]), [d for v, d, key in leg], 1
        )
        data = []
        for r in rows:
            row = int(r["cell_type"])
            sp = int(r["species"])
            if row not in range(8):
                raise ValueError("Cell type index must be 0–7")
            rowdata = dict(
                row=str(row),
                column=str(sp),
                value=r["fraction"],
                color_value=r["avg_expression"],
            )
            if p.ref:
                rowdata.update(
                    printed_color=r["printed_color"],
                    printed_diameter=r["printed_diameter"],
                    dx=float(r["printed_x"]) - dx[sp],
                    dy=float(r["printed_y"]) - dy[row],
                )
            data.append(rowdata)
        pad = 15
        box = [
            dx[0] - pad,
            dy[0] - pad,
            dx[-1] - dx[0] + 2 * pad,
            dy[-1] - dy[0] + 2 * pad,
        ]
        p.sub(
            "dot_matrix",
            box,
            dict(
                rows=list(map(str, range(8))),
                columns=["0", "1", "2"],
                series=[""],
                color_by="value",
                color_limits=crange,
                palette=DOT_GRADIENT,
                limits=[0, 1],
                size_scale="area",
                min_diameter=float(max(0.1, b)),
                max_diameter=float(max(0.1, b) + a),
                reference_geometry=p.ref,
                design=dict(
                    size=box[2:], grid_box=[pad, pad, dx[-1] - dx[0], dy[-1] - dy[0]]
                ),
            ),
            data,
        )


def bind_expression_labels(p):
    """Apply a name once to all repeated occurrences in this panel."""
    names = p.c.get("names", {})
    for category, groups in p.c.get("name_keys", {}).items():
        values = names.get(category, [])
        if len(values) != len(groups):
            raise ValueError(f"Expected {len(groups)} names for {category}")
        for name, tags in zip(values, groups):
            if name is not None:
                for key in tags:
                    p.labels[key] = str(name)


def build(letter, settings):
    cfg = read(settings) if not isinstance(settings, dict) else settings
    p = Panel(letter, cfg, root=ROOT, boxes=BOX, number=4)
    geo = read(ROOT / "layout/geometry.json")
    for obj in p.layout["art"]:
        role = obj["role"]
        if role == "intersection_matrix" or (
            not p.ref and role in ("species_icon", "contour", "ribbon")
        ):
            continue
        p.raw_path(obj)
        if not p.ref:
            swatch = obj["color"]
            if letter in "BC" and swatch in PALETTE:
                p.items[-1]["color"] = cfg["species_colors"][PALETTE.index(swatch)]
            if (
                letter == "D"
                and obj["vertices"]
                and 1115 < min(v[0] for v in obj["vertices"]) < 1125
            ):
                legend = {
                    "#ff0000": "111",
                    "#0000ff": "110",
                    "#00d1d4": "011",
                    "#ffa500": "101",
                    "#000000": "100",
                }
                if swatch in legend:
                    p.items[-1]["color"] = cfg["membership_colors"][legend[swatch]]
            if (
                letter == "E"
                and obj["vertices"]
                and 906 < min(v[0] for v in obj["vertices"]) < 914
                and max(v[0] for v in obj["vertices"]) < 930
            ):
                line_colors = ["#e64b35", "#4dbbd5", "#00a087"]
                if swatch in line_colors:
                    p.items[-1]["color"] = cfg["species_colors"][
                        line_colors.index(swatch)
                    ]
        if role == "background":
            p.items[-1]["z"] = -1
        if role == "ribbon":
            p.items[-1]["z"] = 0.6
    if letter == "A" and not p.ref:
        schematic(p)
        for i, box in enumerate(cfg["icon_boxes"]):
            p.image(f"icon_{i}", box, p.paths.get(f"icon_{i}"))
    if letter == "B":
        embeddings(p)
    if letter in "CD":
        draw_cd(p, geo)
    if letter in "EF":
        bind_expression_labels(p)
        for key, slot in p.layout["slots"].items():
            p.image(key, slot["box"], p.paths.get(key))
            if slot["role"] == "tissue" and not p.ref:
                p.image(key + "_contour", slot["box"], p.paths.get(key + "_contour"), 2)
        expression_rows(p, geo)
    if letter == "F":
        for bar in cfg["scales"]:
            if bar["length_um"] is None:
                continue
            length = float(bar["length_um"])
            cal = float(bar["um_per_design_px"])
            if not (length > 0 and cal > 0):
                raise ValueError("Calibrated scale bars need positive lengths")
            x, y = bar["at"]
            p.items.append(
                dict(
                    type="line",
                    points=[[x - p.x, y - p.y], [x - p.x + length / cal, y - p.y]],
                    color="#231815",
                    width=bar["stroke"],
                    z=5,
                )
            )
            p.labels[bar["key"]] = f"{length / 1000:g} mm"
    return p.finish()
