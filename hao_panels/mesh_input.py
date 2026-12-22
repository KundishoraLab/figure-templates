"""Bind CSV vertex fields and triangle faces to portable image-grid slots."""

import base64
from collections import defaultdict
from io import BytesIO
import numpy as np
from .figure3 import table
from .surface import surface_image, view_scale, GRADIENT, POSITIVE, NEGATIVE


def bind_mesh(panel):
    settings = panel.c.get("surface_mesh")
    if not settings:
        return {}, {}
    paths = panel.values
    vertex_path = settings.get("vertices") or paths.get("vertices")
    if not vertex_path or not settings.get("faces"):
        raise ValueError("A surface mesh requires coordinates and faces")
    vertices = defaultdict(list)
    faces = defaultdict(list)
    express = {}
    for r in table(panel.root / vertex_path):
        vertices[int(r["species"])].append(r)
    for r in table(panel.root / settings["faces"]):
        faces[int(r["species"])].append(r)
    expr_path = settings.get("expression") or paths.get("expression")
    if expr_path:
        for r in table(panel.root / expr_path):
            key = (int(r["species"]), r["position"], r["vertex"])
            if key in express:
                raise ValueError("Duplicate vertex in a mapped gene field")
            express[key] = float(r["expression"])
    geo = {}
    for s in {int(spec["species"]) for spec in settings["slots"].values()}:
        rr = vertices[s]
        ids = {r["vertex"]: i for i, r in enumerate(rr)}
        if not ids or "" in ids or len(ids) != len(rr):
            raise ValueError("Each mesh needs distinct nonempty vertex IDs")
        xyz = np.array(
            [
                [
                    float(r[axis])
                    for axis in settings.get("coordinates", ["x_mm", "y_mm", "z_mm"])
                ]
                for r in rr
            ]
        )
        try:
            tri = np.array(
                [[ids[r[k]] for k in ("i", "j", "k")] for r in faces[s]], dtype=int
            )
        except KeyError as e:
            raise ValueError("A triangle contains an unknown vertex ID") from e
        geo[s] = (xyz, tri, rr)
    slots = {}
    limits = {}
    rendered = {}
    calibrations = {}
    for slot, spec in settings["slots"].items():
        meta = panel.layout["slots"].get(slot)
        if meta is None or meta["role"] != "surface":
            raise ValueError(f"Unknown surface slot {slot}")
        if ("field" in spec) == ("position" in spec):
            raise ValueError("Specify a vertex field or gene position for each slot")
        s = int(spec["species"])
        w, h = meta["box"][2:]
        views = spec["views"]
        xyz, tri, rr = geo[s]
        if "position" in spec:
            values = np.array(
                [express.get((s, spec["position"], r["vertex"]), np.nan) for r in rr]
            )
        else:
            values = np.array([float(r[spec["field"]]) for r in rr])
        group = spec.get("scale_group", slot)
        fit = view_scale(xyz, (w, h), views)
        limits[group] = min(fit, limits.get(group, fit))
        slots[slot] = (xyz, tri, values, (w, h), views, group, spec)
    palettes = {"gradient": GRADIENT, "positive": POSITIVE, "negative": NEGATIVE}
    for k, (xyz, tri, val, size, views, group, spec) in slots.items():
        palette = spec.get("palette", "gradient")
        palette = palettes[palette] if isinstance(palette, str) else palette
        im, scale = surface_image(
            xyz,
            tri,
            val,
            size,
            views,
            palette=palette,
            limits=spec.get("limits"),
            scale=limits[group],
        )
        buf = BytesIO()
        im.save(buf, format="PNG")
        rendered[k] = "data:image/png;base64," + base64.b64encode(
            buf.getvalue()
        ).decode("ascii")
        if settings.get("unit_um") is not None:
            unit = float(settings["unit_um"])
            if not np.isfinite(unit) or unit <= 0:
                raise ValueError("Coordinate unit length must be positive")
            calibrations[k] = unit / scale
    return rendered, calibrations
