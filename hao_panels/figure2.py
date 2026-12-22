"""Build the eight independent Fig. 2 projects. All coordinates are in source-design pixels."""

import csv
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import figurekit as fk
from figurekit.model import digest
from PIL import Image
from render import png_uri

ROOT = Path(__file__).resolve().parents[1] / "figures/fig02"
BOX = {
    "A": (0, 0, 907, 433),
    "B": (908, 0, 560, 475),
    "C": (0, 448, 490, 415),
    "D": (483, 465, 561, 388),
    "E": (1001, 464, 465, 408),
    "F": (0, 862, 1433, 571),
    "G": (0, 1443, 1468, 355),
    "H": (0, 1798, 1468, 250),
}
TYPE_COLORS = [
    "#ada1c5",
    "#6b6ca2",
    "#dba12e",
    "#987135",
    "#7ec1b8",
    "#5696a3",
    "#a0c88b",
    "#4a9746",
    "#c63c80",
    "#eaa46b",
    "#e57933",
    "#863c74",
    "#30649e",
    "#df7974",
    "#c3282c",
]
SPEC_COLORS = ["#397e48", "#c22d2c", "#404c82"]
REGIONS = ["100", "110", "010", "111", "101", "011", "001"]
BLACK = "#050101"


def readjs(path):
    return json.loads(path.read_text())


def readcsv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class Panel:
    def __init__(self, letter, cfg, base=ROOT, *, canvas=None):
        self.letter = letter
        self.cfg = cfg
        self.mode = cfg["mode"]
        self.base = base
        self.canvas = tuple(canvas) if canvas else BOX[letter]
        self.x, self.y, self.w, self.h = self.canvas
        self.doc = fk.project(f"Figure 2{letter} · {self.mode}", self.w, self.h)
        self.doc["notes"] = cfg.get("provenance", "")
        self.items = []
        self.slots = {}
        self.boxes = {} if canvas else readjs(base / "source/slot_boxes.json")
        self.type = [] if canvas else readjs(base / "source/printed_type.json")
        self.rows = readcsv(base / cfg["table"]) if cfg.get("table") else []
        self.assets = cfg.get("images", {})

    def sub(self, kind, box, params, data=(), assets=None):
        x, y, w, h = box
        p = fk.panel(
            kind,
            [x - self.x, y - self.y, w, h],
            data=data,
            params=params,
            assets=assets,
            source=self.mode,
        )
        p["panel_group"] = self.letter
        if self.mode == "reference":
            p["digest"] = digest(p["data"])
        self.doc["panels"].append(p)

    def embed(self, key, path):
        if path:
            k = self.letter + "_" + key
            self.doc["assets"][k] = fk.embed(self.base / path)
            return k

    def image(self, key, box=None, uri=None):
        x, y, w, h = box or self.boxes[key]
        if uri:
            name = self.letter + "_" + key
            self.doc["assets"][name] = uri
        else:
            name = self.embed(key, self.assets.get(key))
        if name:
            self.slots[key] = name
        self.items.append(
            dict(
                type="image",
                slot=key,
                box=[x - self.x, y - self.y, w, h],
                optional=True,
                z=1,
                fit="fill",
            )
        )

    def text(
        self,
        x,
        y,
        t,
        size=14,
        *,
        color="#171310",
        ha="left",
        va="baseline",
        angle=0,
        bold=False,
        italic=False,
        **opts,
    ):
        self.items.append(
            dict(
                type="text",
                text=str(t),
                at=[x - self.x, y - self.y],
                size=size,
                color=color,
                ha=ha,
                va=va,
                rotation=angle,
                weight="bold" if bold else "normal",
                style="italic" if italic else "normal",
                z=8,
                **opts,
            )
        )

    def source_text(self, r, value=None):
        self.text(
            r["x"],
            r["y"],
            r["value"] if value is None else value,
            r["size"],
            color=r["color"],
            angle=r["rotation"],
            bold=r["bold"],
            italic=r["italic"],
        )

    def line(self, pts, color="#161616", w=1.2, style="-", z=4):
        self.items.append(
            dict(
                type="line",
                points=[[x - self.x, y - self.y] for x, y in pts],
                color=color,
                width=w,
                style=style,
                z=z,
                capstyle="butt",
            )
        )

    def rect(self, x, y, w, h, fill="none", edge="none", lw=1, z=2, kind="rect"):
        self.items.append(
            dict(type=kind, box=[x - self.x, y - self.y, w, h], color=fill, edge=edge, width=lw, z=z)
        )

    def arrow(self, x1, y1, x2, y2, size=11):
        self.line([(x1, y1), (x2, y2)])
        v = np.array([x2 - x1, y2 - y1], float)
        v /= np.linalg.norm(v)
        n = np.array([-v[1], v[0]])
        tip = np.array([x2, y2])
        pts = [
            tip,
            tip - v * size + n * size * 0.55,
            tip - v * (size * 0.73),
            tip - v * size - n * size * 0.55,
            tip,
        ]
        self.items.append(
            dict(
                type="path",
                vertices=[[float(x - self.x), float(y - self.y)] for x, y in pts],
                codes=["MOVETO", "LINETO", "LINETO", "LINETO", "CLOSEPOLY"],
                color="#111111",
                z=5,
            )
        )

    def finalize(self, letter_at=None):
        if letter_at is None:
            r = next(r for r in self.type if r["value"] == self.letter and r["bold"] and r["size"] > 30)
            letter_at = (r["x"], r["y"])
        self.text(*letter_at, self.letter, 38, bold=True, family="Nimbus Sans Narrow")
        design = dict(size=[self.w, self.h], diagram=True, letter_in_items=True, items=self.items)
        self.sub("image_grid", self.canvas, {"design": design}, assets=self.slots)
        self.doc["panels"][-1]["letter"] = self.letter
        return fk.validate(self.doc)


def umap(p):
    c = p.cfg
    cells = c["cells"]
    sp = c["species"]
    for j, k in enumerate(["cell_cloud", "species_cloud"]):
        x, y, w, h = p.boxes[k]
        rows = []
        assets = {}
        keys = cells if j == 0 else sp
        opt = dict(
            view="embedding",
            legend=False,
            category_order=keys,
            marker_size=1.4,
            equal_aspect=False,
            palette=c["cell_colors"] if not j else c["species_colors"],
            design=dict(size=[w, h], plot=[0, 0, w, h]),
        )
        if p.mode == "reference":
            key = p.embed(k, p.assets[k])
            assets[k] = key
            opt["source_cloud"] = {"slot": k}
        elif not p.rows:
            p.image(k)
        else:
            if p.assets.get(k):
                raise ValueError("Supply UMAP coordinates or prepared cloud images")
            rows = [dict(x=r["x"], y=r["y"], group=r["species" if j else "cell_type"]) for r in p.rows]
        if rows or assets:
            p.sub("scatter", [x, y, w, h], opt, rows, assets)
    for x, y in [(29, 398), (474, 401)]:
        p.arrow(x, y, x + 41, y, 10)
        p.arrow(x, y, x, y - 39, 10)
        p.text(x + 19, y + 20, "UAMP 1" if p.mode == "reference" else "UMAP 1", 13.8, ha="center")
        p.text(x - 12, y - 19, "UMAP 2", 13.8, ha="center", angle=90)
    for i, s in enumerate(sp):
        yy = [45, 79.5, 114.5][i]
        p.rect(792.7, yy - 8, 16, 16, c["species_colors"][i], kind="ellipse")
        p.text(817, yy + 6, s, 19)
    for text, (x, y) in zip(cells, c["label_positions"], strict=True):
        p.text(x, y, text, 16.5)


def dots(p):
    c = p.cfg
    b = p.letter == "B"
    rs = c["row_labels"]
    cols = c["column_labels"]
    if b:
        grid = [1032.56, 24, 319.44, 388.6]
        grids = [grid]
        p.arrow(1021, 418, 1388, 418, 11)
        p.arrow(1021, 418, 1021, 5, 11)
        for i, n in enumerate(rs):
            ns = len(c["species"])
            step = grid[3] / max(1, len(rs) * ns - 1)
            yy = 34 + i * 26.47 if p.mode == "reference" else grid[1] + (ns * i + (ns - 1) / 2) * step
            bar_h = min(18, ns * step * 0.72)
            p.rect(958, yy - bar_h / 2, 59, bar_h, c["row_colors"][i % len(c["row_colors"])])
            p.text(1009, yy + 4, n, 10.7, ha="right")
        for i, n in enumerate(cols):
            x = grid[0] + grid[2] * i / max(1, len(cols) - 1)
            p.line([(x, 417), (x, 421)], w=1)
            if p.mode == "reference":
                p.source_text(
                    next(r for r in p.type if r["value"] == n and 417 < r["y"] < 476 and r["x"] > 985)
                )
            else:
                p.text(x + 4, 427, n, 13.75, ha="right", angle=46, italic=True)
        p.text(1359, 209.5, c["size_label"], 16.5)
        for i, v in enumerate([0, 25, 50, 75]):
            yy = [226.5, 245.6, 264.5, 283.6][i]
            d = 0.7 + 0.109 * v
            p.rect(1392 - d / 2, yy - d / 2, d, d, "#090303", kind="ellipse")
            p.text(1404, yy + 5, str(v), 15)
    else:
        grids = [[40.14, 510.91, 109.77, 290.78], [180.29, 510.91, 109.77, 290.78]]
        for k in ("c_left_top", "c_right_top", "c_left_base", "c_right_base"):
            p.image(k)
        for x in (34.7, 174.2):
            p.rect(x, 499, 126, 314.5, edge="#161616", lw=1.35)
        for i, (lab, co) in enumerate(zip(rs[::-1], c["row_colors"][::-1], strict=True)):
            x, y = (315, 513.5 + i * 22.3) if i < 8 else (420.5, 513.5 + (i - 8) * 22.3)
            p.rect(x - 3.4, y - 3.4, 6.8, 6.8, co, kind="ellipse")
            p.text(x + 9, y + 5, lab, 16)
        p.text(309, 720, c["size_label"], 13.6)
        for i, v in enumerate((25, 50, 75, 100)):
            d = [7, 9.5, 11.6, 13.1][i]
            yy = 729.5 + i * 14.3
            p.rect(328.5 - d / 2, yy - d / 2, d, d, "#080505", kind="ellipse")
            p.text(339, yy + 4.5, str(v), 13.6)
    for i, (x, y, w, h) in enumerate(grids):
        rows = [r for r in p.rows if b or int(r["facet"]) == i]
        if not rows:
            continue
        opt = dict(
            rows=rs,
            columns=cols,
            series=c["species"] if b else [""],
            limits=[0, 100] if b else [0, 1],
            color_by="series" if b else "row",
            palette=c["species_colors"] if b else c["row_colors"],
            max_diameter=11.35 if b else 13.55,
            min_diameter=0.6 if b else 0,
            size_scale="diameter" if b else "area",
            reference_geometry=(p.mode == "reference"),
            design=dict(size=[p.w, p.h], grid_box=[x - p.x, y - p.y, w, h]),
        )
        p.sub("dot_matrix", BOX[p.letter], opt, rows)


def heat(p):
    c = p.cfg
    rows = p.rows
    names = c["species"]
    groups = c["gene_groups"]
    colors = c["heat_colors"]
    genes = list(dict.fromkeys(r["gene"] for r in rows))
    # Each gene belongs to one displayed gene class, shared by all three strips.
    classes = {r["gene"]: r["gene_group"] for r in rows}
    if any(classes[r["gene"]] != r["gene_group"] or r["gene_group"] not in groups for r in rows):
        raise ValueError("Each gene must have one known group across all strips")
    gene_species = {r["gene"]: r.get("enriched_species", "") for r in rows}
    if any(
        gene_species[r["gene"]] != r.get("enriched_species", "")
        or r.get("enriched_species", "") not in ["", *names]
        or (r.get("enriched_species") and classes[r["gene"]] == groups[0])
        for r in rows
    ):
        raise ValueError("Enriched species must be consistent per gene and empty for shared genes")
    ref_order = list(reversed(names))

    def gene_order(gene):
        match = gene_species[gene]
        return (classes[gene] != groups[0], ref_order.index(match) if match else -1)

    genes.sort(key=gene_order)
    types = list(dict.fromkeys(r["cell_type"] for r in rows))
    lookup = {(r["species"], r["cell_type"], r["gene"]): r["value"] for r in rows}
    if rows and (
        len(lookup) != len(rows)
        or set(r["species"] for r in rows) != set(names)
        or len(lookup) != len(names) * len(genes) * len(types)
    ):
        raise ValueError("Supply one expression value per species, cell type and gene")
    cons = (
        c.get("conserved_fraction", 0.23)
        if not genes
        else sum(classes[v] == groups[0] for v in genes) / len(genes)
    )
    cut = 552 + 383 * cons
    for x1, x2, label in [(554, cut - 3, groups[0]), (cut + 2, 936, groups[1])]:
        if x2 > x1:
            p.line([(x1, 499), (x2, 499)], w=2.6)
            p.line([(x1, 496), (x1, 502)], w=2.4)
            p.line([(x2, 496), (x2, 502)], w=2.4)
            p.text((x1 + x2) / 2, 492, label, 19, ha="center")
    for i, sp in enumerate(names):
        x, y, w, h = p.boxes[f"heat_{i}"]
        p.image(f"d_icon_{i}")
        if rows and (p.assets.get(f"heat_{i}") or p.assets.get(f"strip_{i}")):
            raise ValueError("Supply a matrix table or prepared heatmap strips")
        if not rows:
            p.image(f"heat_{i}")
            p.image(f"strip_{i}")
        if p.mode != "reference" and not p.assets.get(f"heat_{i}"):
            if rows:
                new = [
                    dict(feature=t, group=classes[g], sample=g, value=lookup[sp, t, g])
                    for t in types
                    for g in genes
                ]
                p.sub(
                    "heatmap",
                    [x, y, w, h],
                    dict(
                        matrix_only=True,
                        low=colors[i][0],
                        middle=colors[i][1],
                        high=colors[i][2],
                        limits=c["value_limits"],
                        grid=False,
                    ),
                    new,
                )
                for j, t in enumerate(types):
                    p.rect(
                        x - 13,
                        y + h * j / len(types),
                        8,
                        h / len(types),
                        c["row_colors"][j % len(c["row_colors"])],
                    )
            p.rect(x, y, w, h, edge="#948c86", lw=0.6)
            if cons > 0:
                p.rect(x, y, cons * w, h, edge="#756a64", lw=0.9)
            if rows:
                indices = [j for j, g in enumerate(genes) if gene_species[g] == sp]
                if indices:
                    p.rect(
                        x + w * indices[0] / len(genes),
                        y,
                        w * len(indices) / len(genes),
                        h,
                        edge="#756a64",
                        lw=0.9,
                    )
            else:
                lo, hi = [(0.76, 1), (0.5, 0.76), (0.23, 0.5)][i]
                p.rect(x + w * lo, y, w * (hi - lo), h, edge="#756a64", lw=0.9)
        yy = [538, 638, 738][i]
        # Continuous scale rendered from its own replaceable palette.
        from matplotlib.colors import LinearSegmentedColormap

        cm = LinearSegmentedColormap.from_list("strip", colors[i])
        arr = np.uint8(255 * cm(np.linspace(1, 0, 160)))[:, None, :]
        p.image(f"colorbar_{i}", [947, yy, 12, 68], png_uri(Image.fromarray(arr)))
        p.text(964, yy + 13, "High", 16.5)
        p.text(964, yy + 72, "Low", 16.5)
    p.text(942, 528, "% Expression", 16.5)
    total = c.get("printed_gene_count") if p.mode == "reference" else len(genes)
    p.text(
        733,
        839,
        (f"{total:,} gene" if total == 1 else f"{total:,} genes") if total else "",
        19.3,
        ha="center",
    )


def venn(p):
    c = p.cfg
    for i, (cx, yy) in enumerate([(1122, 0), (1332, 0), (1122, 197), (1332, 197)]):
        x = cx - 87
        y = 475 + yy
        w = 174
        h = 193
        name = c["cell_types"][i]
        sets = c["sets"]
        p.text(cx, 494 + yy, name, 19.3, bold=True, ha="center")
        for label, dx, dy in zip(sets, [-52, 60, 0], [512, 512, 670]):
            p.text(cx + dx, dy + yy, label, 16.5, ha="center")
        geo = dict(
            centers=[[60, 94], [116, 94], [88, 136]],
            diameter=90,
            counts=[[45, 80], [85, 80], [127, 80], [87, 106], [65, 121], [113, 121], [88, 155]],
            p_slots=[[87, 47, 0], [24, 144, -60], [148, 144, 60]],
            size=13.6,
        )
        printed = [r for r in p.type if x < r["x"] < x + w and y < r["y"] < y + h]
        numbers = sorted((r for r in printed if r["value"].isdigit()), key=lambda r: (r["y"], r["x"]))
        if len(numbers) == 7:
            geo["counts"] = [[r["x"] - x + len(r["value"]) * 3.82, r["y"] - y - 4.5] for r in numbers]
        comparisons = sorted(
            (r for r in printed if r["value"] == "p < 0.001"),
            key=lambda r: (abs(r["rotation"]) > 0, r["rotation"]),
        )
        if len(comparisons) == 3:
            geo["p_baseline"] = True
            geo["p_slots"] = [[r["x"] - x, r["y"] - y, r["rotation"]] for r in comparisons]
        rr = [r for r in p.rows if r["cell_type"] == name]
        opt = dict(
            design=dict(size=[w, h]),
            sets=sets if any(sets) else ["1", "2", "3"],
            geometry=geo,
            show_counts=bool(p.rows) or p.mode == "reference",
            comparisons=c["comparisons"][i],
            palette=["#e5b598", "#d5a6bd", "#e4aa95"],
            region_colors={"110": "#c88981", "111": "#a1625c", "101": "#d78a69", "011": "#ca7c8d"},
        )
        if p.mode == "reference":
            opt["published_counts"] = {r["region"]: int(r["count"]) for r in rr}
            rr = []
        p.sub("venn3", [x, y, w, h], opt, rr)


def spatial_zoom(p, overview_box, roi, zoom_box, *, image=None, border=4, border_box=None, lower_leader_inset=0):
    """Enlarge a native pixel crop and connect it to its rectangle, as in Hao 2F."""
    x, y, width, height = overview_box
    fx, fy, fw, fh = roi
    if not (0 <= fx < fx+fw <= 1 and 0 <= fy < fy+fh <= 1):
        raise ValueError("ROI is outside its overview")
    rx, ry, rw, rh = x+fx*width, y+fy*height, fw*width, fh*height
    if image is None:
        p.image("zoom", zoom_box)
    else:
        bounds = [round(t*n) for t,n in zip([fx,fy,fx+fw,fy+fh],image.size*2)]
        p.image("zoom",zoom_box,uri=png_uri(image.crop(bounds)))
    zx, zy, zw, zh = border_box or zoom_box
    p.rect(rx,ry,rw,rh,edge="white",lw=1.6,z=5)
    p.rect(zx,zy,zw,zh,edge="white",lw=border,z=5)
    p.line([(rx+rw,ry),(zx,zy)],"white",1.55)
    p.line([(rx+rw,ry+rh),(zx,zy+zh-lower_leader_inset)],"white",1.55)
    return rw


def spatial_key(p, names, colors, xs, top, row_step, nrows, *, text_size=13.6):
    """Draw the shared multicolumn color key used on the Hao 2F black tissue plate."""
    for j,(name,col) in enumerate(zip(names,colors,strict=True)):
        x,y=xs[j//nrows],top+(j%nrows)*row_step
        p.rect(x-5,y-5,10,10,col,kind="ellipse",z=3)
        p.text(x+11,y+6,name,text_size,color="white")


def spatial_scale(p, at, length_um, um_per_design_pixel, unit="µm", label_dx=0):
    if um_per_design_pixel <= 0 or length_um <= 0:
        raise ValueError("Positive physical scale and calibration required")
    x,y=at
    p.line([(x,y),(x+length_um/um_per_design_pixel,y)],"white",2.6)
    label = f"{length_um/1000:g} mm" if unit=="mm" else f"{length_um:g} µm"
    p.text(x+label_dx,y-7,label,13.7,color="white")


def spatial(p):
    c = p.cfg
    for x, r in [(44, 374), (387, 718), (734, 1065), (1080, 1429)]:
        p.rect(x, 890, r - x, 535, BLACK, z=-3)
    for i in range(3):
        p.image(f"overview_{i}")
        p.image(f"f_icon_{i}")
        p.text([112, 453, 817][i], [939, 945, 942][i], c["coordinates"][i], 13.75, color="white")
        p.line(
            [([69, 398, 750][i], 1179), ([353, 689, 1045][i], 1179)],
            color="#eeeeee",
            w=1,
            style=(0, (9, 8)),
        )
        for j in range(6):
            k = f"tile_{i}_{j}"
            p.image(k)
            x, y, w, h = p.boxes[k]
            anchor = next(
                r
                for r in p.type
                if r["value"] == ["MLI1", "MLI2", "Granule", "Purkinje", "Bergmann", "ODC"][j]
                and [45, 385, 735][i] < r["x"] < [374, 718, 1065][i]
                and 1280 < r["y"] < 1422
            )
            p.source_text(anchor, c["tile_names"][j] if p.assets.get(k) else "")
    derived = bool(p.assets.get("overview_2") and not p.assets.get("zoom"))
    overview = Image.open(p.base / p.assets["overview_2"]).convert("RGB") if derived else None
    rw = spatial_zoom(p, p.boxes["overview_2"], c["roi"], p.boxes["zoom"], image=overview,
                      border_box=(1120,955,255,216), lower_leader_inset=2.2)
    for j, s in enumerate(c["scales"]):
        if s["length_um"] is None:
            continue
        cal = s["um_per_design_pixel"]
        if j == 6 and derived:
            cal = c["scales"][2]["um_per_design_pixel"] * rw / p.boxes["zoom"][2]
        spatial_scale(p,s["at"],s["length_um"],cal,s.get("unit","µm"),s.get("label_dx",0))
    nrows = max(3, (len(c["legend"])+3)//4)
    spatial_key(p,c["legend"],c["legend_colors"],[1099,1165,1261,1360],1290,29.8,nrows)


def trace(p, rows, box, xlim, ylim, palette, transpose=False, stroke=1.5):
    if rows:
        p.sub(
            "line",
            box,
            dict(
                trace_only=True,
                transpose=transpose,
                stroke=stroke,
                xlim=list(xlim),
                ylim=list(ylim),
                markers=False,
                legend=False,
                palette=palette,
                design=dict(size=list(box[2:])),
            ),
            rows,
        )


def profile_correlations(rows, names):
    series = defaultdict(dict)
    for r in rows:
        x = float(r["depth"])
        v = float(r["fraction"])
        group = r["species"]
        if x in series[group]:
            raise ValueError("Duplicate depth per species and cell type")
        if not np.isfinite([x, v]).all():
            raise ValueError("Nonfinite profile observation")
        series[group][x] = v
    out = []
    for a, b in combinations(range(len(names)), 2):
        aa, bb = series[names[a]], series[names[b]]
        keys = sorted(set(aa) & set(bb))
        if len(keys) < 2:
            continue
        xx = [aa[k] for k in keys]
        yy = [bb[k] for k in keys]
        if np.ptp(xx) and np.ptp(yy):
            out.append((a, b, float(np.corrcoef(xx, yy)[0, 1])))
    return out


def profiles(p):
    c = p.cfg
    lefts = [90, 230.6, 371.2, 511.9, 652.5, 793.2, 933.8, 1074.4, 1215.1]
    for i, (name, left) in enumerate(zip(c["cell_types"], lefts, strict=True)):
        w = 106.6
        y = 1495.2
        h = 247.4
        p.rect(left, y, w, h / 2, "#cca8c9", z=-3)
        p.rect(left, y + h / 2, w, h / 2, "#c0d5a0", z=-3)
        p.rect(left, y, w, h, edge="#5a595a", lw=0.85)
        p.rect(left, 1477.1, w, 18.1, "#d0d1d2", "#454545", 0.8)
        p.text(left + w / 2, 1489.6, name, 13.75, ha="center")
        for v in [-1, -0.5, 0, 0.5, 1]:
            yp = 1619.08 - 112.5 * v
            if v in (-1, 0, 1):
                p.line([(left, yp), (left + w, yp)], "#353333", 0.85, (0, (4, 5)))
            p.line([(left - 3, yp), (left, yp)], "#333333", 0.8)
            p.text(left - 5, yp + 4, f"{v:.1f}", 13, ha="right")
        rows = [r for r in p.rows if r["cell_type"] == name]
        xr = c["x_ranges"][i]
        for v in c["x_ticks"][i]:
            xp = left + w * (v - xr[0]) / (xr[1] - xr[0])
            p.line([(xp, y + h), (xp, y + h + 3)], w=0.75)
            p.text(xp, y + h + 17, f"{v:g}", 13, ha="center")
        data = [
            dict(x=r["depth"], y=r["fraction"], group=sp)
            for sp in c["species"]
            for r in rows
            if r["species"] == sp
        ]
        active = {r["species"] for r in rows}
        palette = [co for sp, co in zip(c["species"], c["species_colors"], strict=True) if sp in active]
        trace(p, data, [left, y, w, h], xr, [-1.1, 1.1], palette, True, 1.45)
        if p.mode == "reference":
            cor = c["printed_correlations"][i]
        else:
            all_r = profile_correlations(rows, c["species"])
            cor = (
                all_r
                if i == c["all_pairs_facet"]
                else ([min(all_r, key=lambda n: n[2])] if all_r else [])
            )
        x = [98, 238, 379, 539, 684, 802, 961, 1102, 1242][i]
        for j, (a, b, r) in enumerate(cor):
            yy = 1526 + j * 15.8
            co = "#cf3837" if len(cor) > 1 and j < 2 else "#151212"
            p.text(x, yy, "R", 13.75, color=co)
            p.text(
                x + 9.8, yy + 4.5, c["short_species"][a] + " vs " + c["short_species"][b], 8.0, color=co
            )
            p.text(
                x + (57 if len(cor) > 1 else 0),
                yy + (2.3 if len(cor) > 1 else 16.4),
                f"= {r:.2f}",
                13.75,
                color=co,
            )
    p.text(48, 1658, c["depth_label"], 17, angle=90)
    p.text(705, 1791, c["fraction_label"], 22, ha="center")
    for j, n in enumerate(c["species"]):
        y = 1593.6 + j * 20.2
        p.line([(1342, y), (1357, y)], c["species_colors"][j], 2)
        p.text(1364, y + 4, n, 13.75)
    for j, col in enumerate(["#c0d5a0", "#cca8c9"]):
        y = 1654 + j * 16.5
        p.rect(1342, y, 23, 8, col)
        p.text(1371, y + 8, c["layers"][j], 13.75)


def lobules(p):
    c = p.cfg
    scales = [
        (291.8, 1975.8, 491.1, 1845, 1974.6, 1418.75, 300.9),
        (750.8, 1975.8, 931.7, 1847, 2009.45, 4755, 760.0),
        (1226.1, 1981.1, 1435, 1846, 1983.0, 1548.5, 1235.7),
    ]
    for i, (x, y, right, top, zero, px, start) in enumerate(scales):
        sp = c["species"][i]
        p.image(f"lobules_{i}")
        p.image(f"h_icon_{i}")
        p.text([44, 547, 984][i], [1838, 1838, 1838][i], c["coordinates"][i], 13.75)
        for a in c["map_annotations"][i]:
            p.text(a["x"], a["y"], a["label"], 13.75)
        p.arrow(x, y, x, top - 8)
        p.arrow(x, y, right + 12, y)
        rs = sorted([r for r in p.rows if r["species"] == sp], key=lambda r: int(r["order"]))
        # The middle published plot uses a truncated vertical scale.
        ymin = c["axis_min"][i]
        ymax = c["axis_top"][i]
        if not ymin < ymax:
            raise ValueError("Invalid lobule axis range")
        for v in c["y_ticks"][i]:
            yy = y - (v - ymin) * (y - top) / (ymax - ymin)
            p.line([(x - 3, yy), (x, yy)], w=0.8)
            label = f"{v:.{3 if i == 1 else 2}f}"
            if p.mode == "reference":
                p.source_text(
                    next(
                        r
                        for r in p.type
                        if r["value"] == label
                        and r["rotation"] == 45
                        and x - 36 < r["x"] < x
                        and r["y"] > 1800
                    )
                )
            else:
                p.text(x - 6, yy + 2, label, 13.75, ha="right", angle=45)
        locs = c["lobule_names"][i] if not rs else [r["lobule"] for r in rs]
        n = len(locs)
        for j, nm in enumerate(locs):
            xp = start + j * (right - start) / max(1, n - 1)
            p.line([(xp, y), (xp, y + 3)], w=0.8)
            if p.mode == "reference":
                p.source_text(
                    next(
                        r
                        for r in p.type
                        if r["value"] == nm
                        and r["rotation"] > 46
                        and x - 4 < r["x"] < right + 15
                        and r["y"] > 1980
                    )
                )
            else:
                p.text(xp + 4, y + 12, nm, 12.6, ha="right", angle=46)
        data = [dict(x=j, y=r["enrichment"], group="measurement") for j, r in enumerate(rs)]
        trace(
            p,
            data,
            [start, top, right - start, y - top],
            [0, max(1, len(rs) - 1)],
            [ymin, ymax],
            ["#3472a1"],
            stroke=2.1,
        )
        lx = [395, 847, 1345][i]
        ly = [1843.2, 1848.5, 1851.3][i]
        p.line([(lx, ly), (lx + 14, ly)], "#3472a1", 2)
        p.text(lx + 18, ly + 4, c["legend"], 13.75)
        bar = c["scales"][i]
        if bar["label"]:
            p.line([(bar["x"], 2044), (bar["x"] + bar["width"], 2044)], w=2.7)
            p.text(bar["x"] + bar["width"] / 2, 2037, bar["label"], 16, ha="center")


DRAW = {"A": umap, "B": dots, "C": dots, "D": heat, "E": venn, "F": spatial, "G": profiles, "H": lobules}


def build(letter, settings, base=ROOT):
    c = readjs(Path(settings)) if isinstance(settings, (Path, str)) else settings
    p = Panel(letter, c, base)
    keys = {
        "A": {"cell_type": "cells", "species": "species"},
        "D": {"species": "species"},
        "E": {"cell_type": "cell_types"},
        "G": {"cell_type": "cell_types", "species": "species"},
        "H": {"species": "species"},
    }.get(letter, {})
    for field, order in keys.items():
        if any(row[field] not in c[order] for row in p.rows):
            raise ValueError(f"Unexpected {field} in panel {letter}, check {order} in settings")
    if letter == "C" and any(r["facet"] not in ("0", "1") for r in p.rows):
        raise ValueError("C facet must be 0 or 1")
    DRAW[letter](p)
    return p.finalize()
