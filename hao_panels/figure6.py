"""Figure 6 components. Tables and image slots are resolved relative to figures/fig06."""

from collections import defaultdict
from pathlib import Path
import math
import numpy as np
from .figure3 import Panel, read
from .mesh_input import bind_mesh
from .fig6_geometry import (
    ROOT,
    BOX,
    ICONS,
    CENTERS,
    RADIUS,
    COLORS,
    SPOKES,
    SPECIES,
    E_EDGES,
    E_VARIANCE,
    E_R,
    F_MARKERS,
    F_R,
    POSITIONS,
)


def checked_index(row, field, n):
    k = int(row[field])
    if not 0 <= k < n:
        raise ValueError(f"{field} must be in 0–{n - 1}")
    return k


def num(row, field):
    x = float(row[field])
    if not math.isfinite(x):
        raise ValueError(f"{field} must be finite")
    return x


def unique(rows, fields):
    result = {}
    for r in rows:
        k = tuple(r[c] for c in fields)
        if k in result:
            raise ValueError(f"Duplicate key {k}")
        result[k] = r
    return result


def corr(x, y):
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None
    return float(np.clip(np.corrcoef(x, y)[0, 1], -1, 1))


def vertices(p):
    rows = p.rows("vertices")
    unique(rows, ["species", "vertex"])
    groups = defaultdict(list)
    for r in rows:
        s = checked_index(r, "species", 3)
        if not r["vertex"].strip():
            raise ValueError("vertex cannot be empty")
        groups[s].append(r)
    return groups


def radial_means(groups):
    out = []
    for s, rows in groups.items():
        for m, field in enumerate(("fg1", "tg1")):
            a = defaultdict(list)
            for r in rows:
                a[checked_index(r, "lobule", 15)].append(num(r, field))
            if len(a) != 15:
                raise ValueError(
                    "Vertex-derived radar profiles need all 15 lobules in each species"
                )
            means = np.array([np.mean(a[k]) for k in range(15)])
            if np.ptp(means) == 0:
                raise ValueError("Constant lobule means cannot be rescaled")
            scaled = 0.2 + 0.8 * (means - means.min()) / np.ptp(means)
            out.extend(
                dict(modality=m, species=s, spoke=k, value=v)
                for k, v in enumerate(scaled)
            )
    return out


def series_names(p):
    original = {
        "species": SPECIES,
        "lobules": SPOKES,
        "regions": ["Anterior", "Posterior", "Vestibular"],
    }
    for key, labels in original.items():
        values = p.c.get("names", {}).get(key)
        if values is None:
            continue
        if len(labels) != len(values):
            raise ValueError(f"{key} needs {len(labels)} names")
        for t in p.layout["text"]:
            if t["text"] in labels:
                p.labels[t["key"]] = values[labels.index(t["text"])]


def matrix_fills(p):
    rows = p.rows("features")
    sims = p.rows("similarity")
    if not rows and not sims:
        return {}
    result = {}

    def bind(items, kind, n):
        unique(items, ["row", "column"])
        grid = np.full((4, n), np.nan)
        for r in items:
            i = checked_index(r, "row", 4)
            j = checked_index(r, "column", n)
            v = num(r, "value")
            if not 0 <= v <= 1:
                raise ValueError("Matrix display intensities must lie in [0,1]")
            grid[i, j] = v
        if not np.isfinite(grid).all():
            raise ValueError(f"{kind} needs a complete 4 by {n} grid")
        for (i, j), v in np.ndenumerate(grid):
            g = round(225 - 220 * v)
            result[kind, i, j] = f"#{g:02x}{g:02x}{g:02x}"
        return grid

    feat = bind(rows, "feature", 9) if rows else None
    if sims:
        bind(sims, "similarity", 4)
    elif feat is not None:
        norm = np.linalg.norm(feat, axis=1)
        if (norm == 0).any():
            raise ValueError("Supply similarity explicitly for zero feature vectors")
        cosine = np.clip((feat @ feat.T) / np.outer(norm, norm), 0, 1)
        bind(
            [dict(row=i, column=j, value=x) for (i, j), x in np.ndenumerate(cosine)],
            "similarity",
            4,
        )
    return result


def workflow(p):
    probs = p.rows("transitions")
    if probs:
        probs = unique(probs, ["branch", "edge"])
        expected = {
            (str(branch), str(edge))
            for branch, n in enumerate([3, 2, 2, 2])
            for edge in range(n)
        }
        if set(probs) != expected:
            raise ValueError("Supply all nine Markov branch probabilities")
        for branch, n in enumerate([3, 2, 2, 2]):
            vals = [num(probs[str(branch), str(k)], "probability") for k in range(n)]
            if min(vals) < 0 or not np.isclose(sum(vals), 1):
                raise ValueError("Each branch must sum to one")
            for k, v in enumerate(vals):
                p.labels[p.c["bindings"]["transitions"][branch][k]] = f"{100 * v:.0f}%"
    var = p.rows("workflow_variance")
    if var:
        for row in unique(var, ["view"]).values():
            view = row["view"]
            v = num(row, "percent")
            if view not in p.c["bindings"]["workflow_variance"] or not 0 <= v <= 100:
                raise ValueError("Invalid workflow variance")
            for key in p.c["bindings"]["workflow_variance"][view]:
                p.labels[key] = f"{v:.1f}%"


def furniture(p):
    # The two offset background rectangles in the PDF leave a paper-white hairline at the edge.
    for box, fill in [
        ((4, 5, 1413, 2039), "#000000"),
        ((8, 12, 1406, 2035), "#040000"),
    ]:
        x, y, w, h = box
        left = max(x, p.x)
        top = max(y, p.y)
        right = min(x + w, p.x + p.w)
        bottom = min(y + h, p.y + p.h)
        if right > left and bottom > top:
            p.items.append(
                dict(
                    type="rect",
                    box=p.local((left, top, right - left, bottom - top)),
                    color=fill,
                    edge="none",
                    z=-20,
                )
            )
    cells = matrix_fills(p) if p.letter == "A" else {}
    for g in p.layout["art"]:
        role = g["role"]
        if role == "species_icon" and not p.c.get("use_source_icons", p.ref):
            continue
        if role in ("coefficient_halo", "region_key"):
            continue
        if role == "matrix_cell" and (not p.ref or cells):
            g = dict(
                g, color=cells.get((g["matrix"], g["row"], g["column"]), "#525252")
            )
        p.raw_path(g)
        if role == "correlation_ring":
            p.items[-1]["z"] = 0.4
    if p.letter == "D":
        for bb, fill in [
            ([708.18, 629.31, 31.36, 16.03], "#898989"),
            ([844.05, 629.60, 30.67, 15.34], "#565656"),
            ([984.76, 631.26, 31.36, 16.03], "#040000"),
        ]:
            p.items.append(
                dict(
                    type="rect",
                    box=p.local(bb),
                    color=fill,
                    edge="#e5e5e5",
                    width=1,
                    z=3.18,
                )
            )
    generated, calibrations = bind_mesh(p)
    for slot, meta in p.layout["slots"].items():
        if meta["role"] == "icon" and not p.c.get("use_source_icons", p.ref):
            continue
        p.image(
            slot,
            meta["box"],
            None if slot in generated else p.paths.get(slot),
            layer=2.7 if meta["role"] == "icon" else 1,
        )
        if slot in generated:
            key = p.letter + "_" + slot
            p.bound[slot] = key
            p.doc["assets"][key] = generated[slot]
        if meta["role"] == "surface" and not p.ref:
            p.items[-1]["fit"] = p.c.get("image_fit", "contain")
    if not p.c.get("use_source_icons", p.ref):
        for j, box in enumerate(ICONS.get(p.letter, [])):
            slot = f"species_icon_{j}"
            p.image(slot, box, p.paths.get(slot), layer=2.7)
            labels = p.c.get("icon_labels", [])
            if j < len(labels) and labels[j] and not p.paths.get(slot):
                x, y, w, h = box
                p.items.append(
                    dict(
                        type="text",
                        text=labels[j],
                        at=[x + w / 2 - p.x, y + h / 2 - p.y],
                        size=min(15, w / 3.8),
                        color="white",
                        ha="center",
                        va="center",
                        weight="bold",
                        z=8,
                    )
                )
    for s in p.c.get("scales", []):
        if s["length_um"] is None:
            p.labels[s["label"]] = ""
            continue
        length = num(s, "length_um")
        if s.get("mesh_slot") is not None:
            if s["mesh_slot"] not in calibrations:
                raise ValueError("A mesh scale bar needs a rendered slot and unit_um")
            cal = calibrations[s["mesh_slot"]]
        else:
            cal = num(s, "um_per_design_px")
        if min(length, cal) <= 0:
            raise ValueError("Physical scale lengths and calibration must be positive")
        x, y = s["at"]
        p.items.append(
            dict(
                type="line",
                points=[[x - p.x, y - p.y], [x - p.x + length / cal, y - p.y]],
                color="white",
                width=s["stroke"],
                z=5,
                capstyle="butt",
            )
        )
        p.labels[s["label"]] = f"{length / 1000:g} mm"


def radars(p):
    groups = vertices(p)
    if groups and p.values.get("radar"):
        raise ValueError("Set one radar input: vertices or profiles")
    data = radial_means(groups) if groups else p.rows("radar")
    for r in data:
        checked_index(r, "modality", 2)
        checked_index(r, "species", 3)
        checked_index(r, "spoke", 15)
    for m, (cx, cy) in enumerate(CENTERS):
        rows = [
            dict(series=str(r["species"]), spoke=str(r["spoke"]), value=num(r, "value"))
            for r in data
            if int(r["modality"]) == m
        ]
        if not rows:
            continue
        keys = sorted({r["series"] for r in rows})
        size = 438
        left = round(cx - size / 2)
        top = round(cy - size / 2)
        p.sub(
            "radar",
            (left, top, size, size),
            dict(
                design=dict(
                    size=[size, size], center=[cx - left, cy - top], radius=RADIUS
                ),
                spokes=list(map(str, range(15))),
                series=keys,
                palette=[COLORS[int(k)] for k in keys],
                clockwise=False,
                start_angle=90,
                marker=12.8,
                stroke=5.5,
                series_styles={"2": {"stroke": 2.8}},
                grid=False,
            ),
            rows,
        )


def format_r(v, n):
    if v is None:
        return ""
    if not np.isfinite(v) or not -1 <= v <= 1:
        raise ValueError("Correlation must lie in [-1,1]")
    return f"{v:.{n}f}"


def gradient_networks(p):
    groups = vertices(p)
    if groups and p.values.get("correlations"):
        raise ValueError("Set one correlation input: vertices or summaries")
    values = {}
    for s, rows in groups.items():
        for a, b in E_EDGES:
            values[s, a, b] = corr([num(r, a) for r in rows], [num(r, b) for r in rows])
    for row in unique(p.rows("correlations"), ["species", "first", "second"]).values():
        s = checked_index(row, "species", 3)
        ab = (row["first"], row["second"])
        if ab not in E_EDGES:
            raise ValueError("Unknown gradient pair")
        values[s, *ab] = num(row, "r")
    for s, keys in enumerate(p.c["bindings"]["edges"]):
        for k, ((a, b), key) in enumerate(zip(E_EDGES, keys)):
            p.labels[key] = format_r(values.get((s, a, b)), 2 if k < 3 else 4)
            if k == 0:
                t = next(t for t in p.layout["text"] if t["key"] == key)
                t["outline"] = dict(color="#c8134e", width=1.6)
    eigs = p.rows("eigenvalues")
    var = {}
    if eigs and p.values.get("variance"):
        raise ValueError("Supply eigenvalues or variance percentages")
    if eigs:
        unique(eigs, ["species", "component"])
        for s in range(3):
            spec = {
                int(r["component"]): num(r, "eigenvalue")
                for r in eigs
                if checked_index(r, "species", 3) == s
            }
            if not spec:
                continue
            if (
                set(spec) != set(range(1, max(spec) + 1))
                or min(spec.values()) < 0
                or max(spec) < 3
                or sum(spec.values()) <= 0
            ):
                raise ValueError(
                    "Supply a complete positive-total eigenspectrum, numbered from one"
                )
            for j in (1, 2, 3):
                var[s, j] = 100 * spec[j] / sum(spec.values())
    else:
        for row in unique(p.rows("variance"), ["species", "component"]).values():
            s = checked_index(row, "species", 3)
            j = int(row["component"])
            v = num(row, "percent")
            if j not in (1, 2, 3) or not 0 <= v <= 100:
                raise ValueError("Invalid gradient variance")
            var[s, j] = v
    for s, keys in enumerate(p.c["bindings"]["variance"]):
        for j, key in enumerate(keys, 1):
            p.labels[key] = f"{var[s, j]:.2f} %" if (s, j) in var else ""


def gene_networks(p):
    groups = vertices(p)
    express = p.rows("expression")
    summ = p.rows("genes")
    if (groups or express) and summ:
        raise ValueError(
            "Supply either aligned expression/vertices or reported gene correlations"
        )
    if bool(groups) != bool(express):
        raise ValueError("Aligned expression requires both expression and vertices")
    vals = {}
    if summ:
        for row in unique(summ, ["species", "position"]).values():
            s = checked_index(row, "species", 3)
            key = row["position"]
            if key not in POSITIONS or not row["gene"].strip():
                raise ValueError("Each gene needs a valid position and name")
            vals[s, key] = (row["gene"], num(row, "r"))
    if groups:
        signals = {
            (s, r["vertex"]): num(r, "fg1") for s, rows in groups.items() for r in rows
        }
        records = defaultdict(list)
        for row in unique(express, ["species", "position", "vertex"]).values():
            s = checked_index(row, "species", 3)
            k = row["position"]
            vertex = row["vertex"]
            if (s, vertex) not in signals or k not in POSITIONS:
                raise ValueError("Unknown vertex or gene position")
            records[s, k].append(
                (row["gene"], num(row, "expression"), signals[s, vertex])
            )
        for key, rr in records.items():
            names = {r[0] for r in rr}
            if len(names) != 1 or "" in names:
                raise ValueError("A gene position must contain one gene name")
            vals[key] = (names.pop(), corr([r[1] for r in rr], [r[2] for r in rr]))
    for s, items in enumerate(p.c["bindings"]["genes"]):
        for key, keys in zip(POSITIONS, items):
            gene, value = vals.get((s, key), ("", None))
            if value is not None and (
                (key.startswith("positive") and value < 0)
                or (key.startswith("negative") and value > 0)
            ):
                raise ValueError(f"{gene} has the opposite sign to {key}")
            p.labels[keys["gene"]] = gene
            p.labels[keys["r"]] = format_r(value, 2)
            if not p.ref and gene:
                t = next(t for t in p.layout["text"] if t["key"] == keys["gene"])
                if key.startswith("negative"):
                    t["at"][0] = [461, 932, 1404][s]
                    t["anchor_align"] = "right"
                from matplotlib.font_manager import FontProperties
                from matplotlib.textpath import TextToPath

                prop = FontProperties(
                    family=t["family"], style=t["style"], size=t["size"]
                )
                width = TextToPath().get_text_width_height_descent(gene, prop, False)[0]
                if width > 130:
                    t["size"] *= 130 / width


def build(letter, settings):
    cfg = read(settings) if isinstance(settings, (Path, str)) else settings
    p = Panel(letter, cfg, root=ROOT, boxes=BOX, number=6)
    furniture(p)
    series_names(p)
    method = {
        "A": workflow,
        "D": radars,
        "E": gradient_networks,
        "F": gene_networks,
    }.get(letter)
    if method:
        method(p)
    return p.finish()
