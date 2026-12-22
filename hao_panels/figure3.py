"""Source-aligned components for the Purkinje subtype figure."""

import csv, json
import math
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
import numpy as np
import figurekit as fk
from figurekit.model import digest
from .fig3_geometry import ROOT, BOX, MAPS, DCHARTS, ECHARTS, FCHARTS, JCHART


def read(path):
    return json.loads(Path(path).read_text())


def table(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def sign(v):
    if str(v).lower() in ("true", "1"):
        return 1
    if str(v).lower() in ("false", "0"):
        return 0
    raise ValueError("Cell positivity fields must be 0 or 1")


def cell_counts(rows):
    counts = defaultdict(lambda: [0, 0, 0])
    seen = set()
    for r in rows:
        key = (int(r["section"]), r["cell_id"])
        if not key[1] or key in seen or key[0] not in (0, 1):
            raise ValueError("Each cell ID must occur once per section 0 or 1")
        seen.add(key)
        a = sign(r["marker_positive"])
        b = sign(r["target_positive"])
        for j, v in enumerate((a, b, a * b)):
            counts[key[0]][j] += v
    return counts


def fmt(v):
    return f"{v:.2f}".rstrip("0").rstrip(".") if abs(v) > 0.00001 else "0"


class Panel:
    def __init__(self, letter, cfg, *, root=ROOT, boxes=BOX, number=3):
        self.root, self.boxes = root, boxes
        self.letter = letter
        self.c = cfg
        self.mode = cfg["mode"]
        self.ref = self.mode == "reference"
        self.x, self.y, self.w, self.h = boxes[letter]
        self.doc = fk.project(f"Figure {number}{letter} · {self.mode}", self.w, self.h)
        self.doc["notes"] = cfg.get("notes", "")
        self.layout = read(root / "layout" / f"{letter}.json")
        self.items = []
        self.bound = {}
        self.labels = dict(cfg["labels"])
        self.fixed = {k: list(v["box"]) for k, v in self.layout["slots"].items()}
        self.paths = cfg.get("images", {})
        self.values = cfg.get("tables", {})

    def rows(self, k):
        return table(self.root / self.values[k]) if self.values.get(k) else []

    def local(self, box):
        return [box[0] - self.x, box[1] - self.y, *box[2:]]

    def sub(self, kind, box, params, rows, assets=None):
        z = fk.panel(
            kind, self.local(box), rows, params=params, source=self.mode, assets=assets
        )
        z["panel_group"] = self.letter
        if self.ref:
            z["digest"] = digest(z["data"])
        self.doc["panels"].append(z)
        return z

    def asset(self, slot, path):
        key = self.letter + "_" + slot
        self.doc["assets"][key] = fk.embed(self.root / path)
        return key

    def image(self, slot, box, path, layer=1):
        if path:
            self.bound[slot] = self.asset(slot, path)
        self.items.append(
            dict(
                type="image",
                slot=slot,
                box=self.local(box),
                optional=True,
                z=layer,
                fit="fill",
            )
        )

    def scatter(self, slot, box, rows, opts, source=None, interpolation='none'):
        attrs = dict(
            view="embedding",
            legend=False,
            equal_aspect=False,
            raster_points=False,
            opacity=1,
            design=dict(size=list(box[2:]), plot=[0, 0, *box[2:]]),
            **opts,
        )
        assets = {}
        if source:
            assets[slot] = self.asset(slot, source)
            attrs["source_cloud"] = dict(slot=slot)
            if interpolation != "none":
                attrs["source_cloud"]["interpolation"] = interpolation
        if rows or source:
            self.sub("scatter", box, attrs, rows, assets)

    def raw_path(self, g):
        o = {k: v for k, v in g.items() if k != "role"}
        o["vertices"] = [[x - self.x, y - self.y] for x, y in g["vertices"]]
        o["z"] = -1 if g["role"] == "anatomy" else 3.15
        self.items.append(o)

    def bars(self, box, rows, specs, xrange, yrange, **opts):
        if rows:
            self.sub(
                "bars",
                box,
                dict(
                    design=dict(size=list(box[2:])),
                    data_frame=dict(bars=specs, xlim=xrange, ylim=yrange, **opts),
                ),
                rows,
            )

    def finish(self):
        for t in self.layout["text"]:
            it = deepcopy(t)
            key = it.pop("key")
            it["text"] = self.labels.get(key, "")
            it["type"] = "text"
            it.update(
                at=[it["at"][0] - self.x, it["at"][1] - self.y],
                ha=it.pop("anchor_align","left"),
                va="baseline",
                z=8,
            )
            self.items.append(it)
        overlay = self.sub(
            "image_grid",
            self.boxes[self.letter],
            dict(
                design=dict(
                    size=[self.w, self.h],
                    diagram=True,
                    letter_in_items=True,
                    items=self.items,
                )
            ),
            [],
            self.bound,
        )
        overlay["letter"] = self.letter
        return fk.validate(self.doc)


def base(p):
    c = p.c
    for g in p.layout["art"]:
        role = g["role"]
        if role in ("ring", "scale"):
            continue
        if not p.ref and (
            role.startswith("icon_") or role in ("bars_source", "anatomy")
        ):
            continue
        p.raw_path(g)
    if not p.ref:
        for name, box in c["icon_boxes"].items():
            p.image(name, box, p.paths.get(name), 2)
    for s in c["rings"]:
        x, y, w, h = s["box"]
        p.items.append(
            dict(
                type="ellipse",
                box=p.local([x, y, w, h]),
                edge=s["color"],
                color="none",
                width=s["width"],
                z=5,
            )
        )
    for s in c["scales"]:
        if s.get("length_um") is None:
            continue
        length = float(s["length_um"])
        cal = float(s["um_per_design_px"])
        if min(length, cal) <= 0:
            raise ValueError("Scale bar calibration and length must be positive")
        x, y = s["at"]
        p.items.append(
            dict(
                type="line",
                points=[[x - p.x, y - p.y], [x - p.x + length / cal, y - p.y]],
                width=s["stroke"],
                color=s["color"],
                z=5,
                capstyle="butt",
            )
        )
        unit = s["unit"]
        p.labels[s["label"]] = f"{length / (1000 if unit == 'mm' else 1):g} {unit}"
    for slot, meta in p.layout["slots"].items():
        if meta["role"] in ("feature", "embedding", "paired_cloud"):
            continue
        p.image(slot, meta["box"], p.paths.get(slot))


def umaps(p):
    data = p.rows("cells")
    if any(
        int(r["facet"]) not in range(3) or str(r["subtype"]) not in ("0", "1")
        for r in data
    ):
        raise ValueError("Each UMAP row needs facet 0–2 and subtype 0 or 1")
    if not p.ref:
        for f, groups in enumerate(p.c["feature_tick_keys"]):
            for j, tags in enumerate(groups):
                lo, hi = p.c["feature_limits"][f][j]
                if not lo < hi:
                    raise ValueError("Feature limits must increase")
                for tag, v in zip(tags, np.linspace(lo, hi, len(tags))):
                    p.labels[tag] = f"{v:.4g}"
    for slot, meta in p.layout["slots"].items():
        if meta["role"] not in ("feature", "embedding"):
            continue
        f = int(slot.split("_")[1])
        feature = meta["role"] == "feature"
        j = int(slot.split("_")[2]) if feature else 0
        group = [r for r in data if int(r["facet"]) == f]
        opts = dict(marker_size=1.7, palette=p.c["palette"], category_order=["0", "1"])
        if p.ref:
            p.scatter(slot, meta["box"], [], opts, p.paths[slot])
            continue
        if not group:
            p.image(slot, meta["box"], p.paths.get(slot))
            continue
        if p.paths.get(slot):
            raise ValueError("Choose a prepared cloud or a coordinate table")
        rs = [
            dict(x=r["x"], y=r["y"], group=str(r["subtype"]), value=r[f"feature_{j}"])
            for r in group
        ]
        if feature:
            opts.update(
                encoding="continuous",
                gradient=["#f8f3fb", "#c879ee", "#970cef"],
                limits=p.c["feature_limits"][f][j],
            )
        p.scatter(slot, meta["box"], rs, opts)


def tissue(p):
    pts = p.rows("spatial")
    cols = p.c["palette"]
    for j, box in enumerate(MAPS):
        box = list(box)
        slot = f"anatomy_{j}"
        if not p.ref:
            p.image(slot, box, p.paths.get(slot), -2)
        rs = [
            dict(x=r["x"], y=r["y"], group=r["series"])
            for r in pts
            if int(r["facet"]) == j
        ]
        if rs:
            p.scatter(
                slot,
                box,
                rs,
                dict(
                    marker_size=[4.5, 5.7][j],
                    palette=cols,
                    category_order=["0", "1"],
                    xlim=[0, 1],
                    ylim=[0, 1],
                ),
            )
    if p.ref:
        return
    obs = p.rows("sections")
    seen = set()
    for k, box in enumerate(DCHARTS):
        data = []
        spec = []
        for i in range(17):
            for j in range(2):
                key = f"{i}_{j}"
                xx = i + 0.5 + (0.20 if j == 0 else -0.20)
                spec.append(
                    dict(
                        key=key,
                        x=xx,
                        width=0.40,
                        fill="none",
                        edge=cols[j],
                        stroke=1.25,
                    )
                )
        for r in obs:
            if int(r["facet"]) != k:
                continue
            idx = int(r["lobule_index"])
            a = int(r["high_n"])
            b = int(r["low_n"])
            key = (k, idx, r["section_id"])
            if (
                not 0 <= idx < 17
                or min(a, b) < 0
                or a + b <= 0
                or not key[-1]
                or key in seen
            ):
                raise ValueError(
                    "Section rows need a unique section/lobule and positive total"
                )
            seen.add(key)
            for j, v in enumerate((b, a)):
                data.append(
                    dict(
                        group=f"{idx}_{j}", value=v / (a + b), replicate=r["section_id"]
                    )
                )
        # Full zero-to-one scale, plus room for whiskers above the largest marks.
        xx, yy, w, h = box
        p.bars(
            [xx, yy - 0.05 * h, w, 1.05 * h],
            data,
            spec,
            [0, 17],
            [0, 1.05],
            error=p.c.get("error", "sd"),
            points=True,
            dot=2.5,
        )


def matrix_position(m):
    """Translate an original cell rectangle to its family, side and gene-pair indices."""
    side = "left" if m["x"] < 240 else "right"
    family = "ampa" if m["y"] < 1400 else "kainate"
    col = round(
        abs(m["x"] - (196 if side == "left" else 306))
        / (41 if family == "ampa" else 44)
    )
    row = round(
        (m["y"] - (1207.5 if family == "ampa" else 1486))
        / (45.85 if family == "ampa" else 43.1)
    )
    return family, side, row, col


def matrices(p):
    meta = read(ROOT / "source/matrix_cells.json")
    data = p.rows("coexpression")
    positions = {matrix_position(m): m["key"] for m in meta}
    cell_lookup = {}
    for r in data:
        if "family" in r:
            indices = (
                r["family"].lower(),
                r["side"],
                int(r["row_index"]),
                int(r["partner_index"]),
            )
            if indices not in positions:
                raise ValueError(f"Unrecognized matrix coordinates {indices}")
            key = positions[indices]
            if r.get("cell") and r["cell"] != key:
                raise ValueError("Matrix cell ID conflicts with gene-pair indices")
        else:
            key = r["cell"]
        if key in cell_lookup:
            raise ValueError("Duplicate matrix cell")
        cell_lookup[key] = r
    if data and set(cell_lookup) != set(positions.values()):
        raise ValueError("Supply all 50 unique cells for the two mirrored matrices")
    specs = {}
    rows = []
    values = {}
    for m in meta:
        key = m["key"]
        r = cell_lookup.get(key)
        family, side, row, col = matrix_position(m)
        spec = dict(
            box=p.local([m["x"], m["y"], m["w"], m["h"]]),
            stroke=m["width"],
            limits=p.c["count_limits"][family + "_" + side],
        )
        if not data:
            p.items.append(
                dict(
                    type="rect",
                    box=spec["box"],
                    edge="#e0e8ec",
                    color="none",
                    width=0.7,
                    z=2,
                )
            )
            continue
        if p.ref:
            value = float(r["fraction"])
            count = ""
            extra = {"printed_color": r["printed_color"]}
        else:
            count = int(r["positive_n"])
            den = int(r["eligible_n"])
            if not 0 <= count <= den or den < 1:
                raise ValueError("Each count must be within a positive denominator")
            value = count / den
            extra = {}
            p.labels[key] = fmt(value)
        specs[key] = spec
        rows.append(
            dict(
                cell=key,
                feature=str(row),
                sample=str(col),
                group=side,
                value=count,
                **extra,
            )
        )
        if col == 0:
            values[family, row, side] = value
    if rows:
        p.sub(
            "heatmap",
            BOX["E"],
            dict(
                design=dict(size=[p.w, p.h]),
                cell_layout=specs,
                low="#f7fbff",
                middle="#b6d7ea",
                high="#3182bd",
            ),
            rows,
        )
    if not p.ref:
        for g in p.c["differences"]:
            key = (g["family"], g["row"])
            if key + ("left",) in values and key + ("right",) in values:
                p.labels[g["key"]] = fmt(
                    values[key + ("left",)] - values[key + ("right",)]
                )
        for k, tags in p.c["count_tick_keys"].items():
            if not data:
                continue
            lo, hi = p.c["count_limits"][k]
            for u, key in enumerate(tags):
                p.labels[key] = f"{round(lo + (hi - lo) * u / max(1, len(tags) - 1)):,}"
    paired = p.rows("replicates")
    if any(str(r["facet"]) not in ("0", "1", "2") for r in paired):
        raise ValueError("Expression facet must be 0, 1 or 2")
    for i, (left, zero, w, dy) in enumerate(ECHARTS):
        slot = f"paired_{i}"
        meta = p.layout["slots"][slot]
        if p.ref:
            p.image(slot, meta["box"], p.paths[slot])
            continue
        rs = [r for r in paired if int(r["facet"]) == i]
        if not rs:
            p.image(slot, meta["box"], p.paths.get(slot))
            continue
        if p.paths.get(slot):
            raise ValueError(
                "Choose replicate data or one prepared field per comparison"
            )
        paired_ids = {(r["replicate"], r["series"]) for r in rs}
        if (
            len(paired_ids) != len(rs)
            or any(a not in ("0", "1") for _, a in paired_ids)
            or any(
                (n, "0") not in paired_ids or (n, "1") not in paired_ids
                for n, _ in paired_ids
            )
        ):
            raise ValueError(
                "Both conditions must be present exactly once for each biological replicate"
            )
        factor = float(p.c.get("expression_scale", [1, 1, 1])[i])
        if not math.isfinite(factor) or factor <= 0:
            raise ValueError("Expression axis scale must be positive")
        bottom = [1307, 1497, 1685][i]
        top = [1184, 1374, 1562][i]
        if factor != 1:
            for t in p.layout["text"]:
                x, y = t["at"]
                if (
                    539 < x < 559
                    and top < y < bottom
                    and t["text"].replace(".", "", 1).isdigit()
                ):
                    p.labels[t["key"]] = f"{float(t['text']) * factor:.4g}"
        dy /= factor
        data = [
            dict(group=r["series"], value=r["value"], replicate=r["replicate"])
            for r in rs
        ]
        specs = [
            dict(
                key=str(j),
                x=x,
                width=0.69,
                fill=p.c["palette"][j],
                dot_fill="black",
                dot_edge="black",
            )
            for j, x in enumerate([0, 1])
        ]
        p.bars(
            [left, top, w, bottom - top],
            data,
            specs,
            [-0.60, 1.60],
            [(zero - bottom) / dy, (zero - top) / dy],
            error="ci95",
            points=True,
            connect=True,
            dot=2.7,
        )


def profiles(p):
    rows = p.rows("profiles")
    isf = p.letter == "F"
    ranges = FCHARTS if isf else [JCHART]
    xfactor = float(p.c.get("x_scale", 1))
    yfactor = float(p.c.get("y_scale", 1))
    if not (
        math.isfinite(xfactor)
        and math.isfinite(yfactor)
        and xfactor > 0
        and yfactor > 0
    ):
        raise ValueError("Profile axis scales must be positive")
    if not p.ref and (xfactor != 1 or yfactor != 1):
        for item in p.layout["text"]:
            t = item["text"]
            x, y = item["at"]
            xaxis = min(abs(y - 1290), abs(y - 1429)) < 3 if isf else abs(y - 2013) < 2
            yaxis = "e" in t and any(c.isdigit() for c in t) if isf else x < 1056
            try:
                v = float(t.replace("−", "-"))
            except ValueError:
                continue
            if xaxis:
                p.labels[item["key"]] = f"{v * xfactor:.4g}"
            elif yaxis:
                p.labels[item["key"]] = f"{v * yfactor:.4g}"
    for i, (xl, zero, w, yscale) in enumerate(ranges):
        sub = [r for r in rows if int(r["facet"]) == i]
        if not sub:
            continue
        low, high = (-0.00098, 0.00150) if isf else (-0.09, 1.23)
        scale = yscale / (0.001 if isf else 1)
        groups = list(dict.fromkeys(str(r["series"]) for r in sub))
        co = [p.c["series_colors"][int(g)] for g in groups]
        data = [dict(group=str(r["series"]), x=r["x"], y=r["y"]) for r in sub]
        p.sub(
            "line",
            [xl, zero - high * scale, w, (high - low) * scale],
            dict(
                design=dict(size=[w, (high - low) * scale]),
                trace_only=True,
                stroke=2.7 if isf else 1.55,
                palette=co,
                xlim=[0, xfactor * (1000 if isf else 1)],
                ylim=[low * yfactor, high * yfactor],
                markers=False,
                legend=False,
            ),
            data,
        )


def counts_panel(p):
    c = p.c
    raw = p.rows("cells")
    colors = c["palette"]
    counts = (
        {
            int(r["section"]): [int(r[k]) for k in ("marker_n", "target_n", "both_n")]
            for r in p.rows("published")
        }
        if p.ref
        else cell_counts(raw)
    )
    if not counts:
        return
    if not p.ref:
        peak = max(max(v) for v in counts.values())
        step = max(
            1,
            math.ceil(peak / 5 / 10 ** max(0, math.floor(math.log10(max(1, peak / 5)))))
            * 10 ** max(0, math.floor(math.log10(max(1, peak / 5)))),
        )
    else:
        step = 1000
    per = 37.18 / step
    zero = 1995.2
    specs = []
    data = []
    for i in (0, 1):
        for j in range(3):
            val = counts.get(i, [0, 0, 0])[j]
            key = f"{i}_{j}"
            cx = 759.4 + i * 148 + j * 39.44
            specs.append(dict(key=key, x=cx, width=39.44, fill=colors[j]))
            data.append(dict(group=key, value=val))
            if not p.ref:
                tag = c["count_keys"][i][j]
                p.labels[tag] = ""
                p.items.append(
                    dict(
                        type="text",
                        text=f"{val:,}",
                        at=[cx - p.x, zero - val * per - 3.5 - p.y],
                        size=13.76,
                        va="baseline",
                        ha="center",
                        z=8,
                    )
                )
    if not p.ref:
        for j, tag in enumerate(c["tick_keys"]):
            p.labels[tag] = f"{j * step:,}"
    p.bars(
        [728.7, 1769, 281.0, zero - 1769],
        data,
        specs,
        [728.7, 1009.7],
        [0, (zero - 1769) / per],
    )


def build(letter, settings):
    c = read(settings) if isinstance(settings, (Path, str)) else settings
    p = Panel(letter, c)
    base(p)
    if letter == "A":
        umaps(p)
    if letter == "D":
        tissue(p)
    if letter == "E":
        matrices(p)
    if letter in ("F", "J"):
        profiles(p)
    if letter == "I":
        counts_panel(p)
    return p.finish()
