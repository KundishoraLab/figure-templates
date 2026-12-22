"""Closed radial profiles with one aligned observation per series and spoke."""

import numpy as np
from matplotlib.lines import Line2D
from .model import Field, register


@register(
    "radar",
    "Radar profiles",
    "Expression",
    "series,spoke,value",
    "Closed profiles on equally spaced spokes with adjustable start angle and direction.",
    params={
        "design": Field("json", None),
        "series": Field("json", ["A"]),
        "palette": Field("json", ["#25a9ff"]),
        "spokes": Field("json", ["1", "2", "3"]),
        "limit": Field("number", 1, low=1e-12),
        "marker": Field("number", 6, low=0),
        "stroke": Field("number", 3, low=0),
        "grid": Field("bool", True),
        "start_angle": Field("number", 0, "Clockwise degrees from twelve o’clock"),
        "clockwise": Field("bool", True),
        "series_styles": Field(
            "json", {}, "Optional stroke and marker sizes by series"
        ),
    },
    example=[
        dict(series="A", spoke=str(i), value=v)
        for i, v in enumerate([0.7, 0.9, 0.4], 1)
    ],
)
def radar(g):
    from .design import Frame

    fr = g.frame or Frame(g, (g.width, g.height))
    names = g.opts["spokes"]
    keys = g.opts["series"]
    if (
        len(names) < 3
        or len(set(names)) != len(names)
        or len(keys) != len(set(keys))
        or len(keys) > len(g.opts["palette"])
    ):
        raise ValueError(
            "Supply distinct series, at least three distinct spokes and a color per series"
        )
    center = fr.spec.get("center", [fr.w / 2, fr.h / 2])
    radius = fr.spec.get("radius", min(fr.w, fr.h) * 0.37)
    if radius <= 0:
        raise ValueError("Radar radius must be positive")
    theta = np.deg2rad(g.opts["start_angle"]) + (
        1 if g.opts["clockwise"] else -1
    ) * 2 * np.pi * np.arange(len(names)) / len(names)
    unit = np.column_stack((np.sin(theta), -np.cos(theta)))
    if g.opts["grid"]:
        for k, (dx, dy) in enumerate(unit):
            fr.line(
                [center, [center[0] + dx * radius, center[1] + dy * radius]],
                color="#888888",
                width=1,
            )
            fr.text(
                center[0] + dx * radius * 1.14,
                center[1] + dy * radius * 1.14,
                names[k],
                fr.spec.get("label_size", 13),
            )
    rows = {}
    for r in g.rows:
        k = (r["series"], r["spoke"])
        v = float(r["value"])
        if (
            k in rows
            or k[0] not in keys
            or k[1] not in names
            or not np.isfinite(v)
            or v < 0
            or v > g.opts["limit"] + 1.0e-6
        ):
            raise ValueError(
                "Each series/spoke requires one finite value within the radial scale"
            )
        rows[k] = v
    for key, color in zip(keys, g.opts["palette"]):
        if any((key, n) not in rows for n in names):
            raise ValueError("Each series must include all spokes")
        style = g.opts["series_styles"].get(key, {})
        vals = np.array([rows[key, n] for n in names]) / g.opts["limit"]
        xy = center + unit * vals[:, None] * radius
        pts = [fr.pt(*p) for p in np.vstack((xy, xy[0]))]
        g.fig.add_artist(
            Line2D(
                *zip(*pts),
                transform=g.fig.transFigure,
                lw=fr.u * style.get("stroke", g.opts["stroke"]),
                color=color,
                marker="o",
                markersize=fr.u * style.get("marker", g.opts["marker"]),
                markeredgewidth=0,
                solid_joinstyle="round",
                zorder=4.3,
            )
        )
