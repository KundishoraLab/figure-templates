"""Position existing bar and heatmap designs inside a measured publication layout."""

from collections import defaultdict
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from ._paper import number


def framed_bars(g):
    """Render per-group bars, optional paired dots and intervals at explicit x positions."""
    frame = g.opts["data_frame"]
    ax = g.axes(0, 0, 1, 1)
    ax.set_axis_off()
    ax.patch.set_visible(False)
    ax.set_zorder(2.2)
    ax.set_xlim(frame["xlim"])
    ax.set_ylim(frame["ylim"])
    u = g.frame.u
    specs = {x["key"]: x for x in frame["bars"]}
    if frame.get("error", "none") not in ("none", "sd", "sem", "ci95"):
        raise ValueError("Unknown error interval")
    rows = defaultdict(list)
    for row in g.rows:
        if row["group"] not in specs:
            raise ValueError("Unknown bar group")
        rows[row["group"]].append(row)
    points = defaultdict(list)
    for group, group_rows in rows.items():
        s = specs[group]
        v = np.array([number(r, "value") for r in group_rows])
        mean = v.mean()
        ax.bar(
            s["x"],
            mean,
            s["width"],
            color=s["fill"],
            bottom=s.get("bottom", 0),
            edgecolor=s.get("edge", "none"),
            linewidth=u * s.get("stroke", 1),
        )
        error = frame.get("error", "none")
        if len(v) > 1 and error != "none":
            e = np.std(v, ddof=1)
            if error in ("sem", "ci95"):
                e /= np.sqrt(len(v))
            if error == "ci95":
                from scipy.stats import t

                e *= t.ppf(0.975, len(v) - 1)
            ax.errorbar(
                s["x"],
                mean,
                yerr=e,
                fmt="none",
                ecolor="#252525",
                lw=u,
                capthick=u,
                capsize=1.8 * u,
                zorder=3,
            )
        if frame.get("points"):
            for i, r in enumerate(group_rows):
                dx = (0.50 - ((i * 0.61803399 + 0.17) % 1)) * 0.46 * s["width"]
                x = s["x"] + dx
                points[r.get("replicate", str(i))].append((x, v[i]))
            ax.scatter(
                [
                    s["x"] + (0.50 - ((i * 0.61803399 + 0.17) % 1)) * 0.46 * s["width"]
                    for i in range(len(v))
                ],
                v,
                s=(frame.get("dot", 2.4) * u) ** 2,
                facecolor=s.get("dot_fill", "white"),
                edgecolor=s.get("dot_edge", s.get("edge", "black")),
                lw=0.65 * u,
                zorder=4,
            )
    if frame.get("connect"):
        for pt in points.values():
            pt = sorted(pt)
            if len(pt) != 2:
                raise ValueError(
                    "One observation per replicate in each of the two paired groups is required"
                )
            ax.plot(*zip(*pt), lw=0.7 * u, color="#bcbcbc", zorder=2.5)


def positioned_heatmap(g):
    """An irregular matrix with separate annotations and fill measurements."""
    fr = g.frame
    cells = g.opts["cell_layout"]
    lookup = {r["cell"]: r for r in g.rows}
    if len(lookup) != len(g.rows) or set(lookup) != set(cells):
        raise ValueError("Supply exactly one row for every positioned matrix cell")
    palette = LinearSegmentedColormap.from_list(
        "counts", [g.opts["low"], g.opts["middle"], g.opts["high"]]
    )
    for key, spec in cells.items():
        r = lookup[key]
        if g.panel["source"] == "reference" and r.get("printed_color"):
            fill = r["printed_color"]
        else:
            lo, hi = spec["limits"]
            if hi <= lo:
                raise ValueError("Matrix color limits must increase")
            fill = palette(np.clip((number(r, "value") - lo) / (hi - lo), 0, 1))
        fr.shape(
            "rect", spec["box"], color=fill, edge="white", width=spec["stroke"], z=2
        )


def framed_violin(g):
    """Outline KDE violins, quartile boxes, median, whiskers and individual outliers."""
    from scipy.stats import gaussian_kde
    from matplotlib.patches import Rectangle

    frame = g.opts["violin_frame"]
    ax = g.axes(0, 0, 1, 1)
    ax.set_axis_off()
    ax.patch.set_visible(False)
    ax.set_zorder(3.5)
    ax.set_xlim(frame["xlim"])
    ax.set_ylim(frame["ylim"])
    for spec in frame["groups"]:
        vals = np.array(
            [number(r, "value") for r in g.rows if r["group"] == spec["key"]]
        )
        if not len(vals):
            continue
        x = spec["x"]
        c = spec["color"]
        half = spec["half_width"]
        u = g.frame.u
        if len(vals) > 1 and np.ptp(vals) > 1e-12:
            yy = np.linspace(vals.min(), vals.max(), 160)
            d = gaussian_kde(vals)(yy)
            rad = half * d / d.max()
            ax.plot(
                np.r_[x - rad, (x + rad)[::-1], x - rad[0]],
                np.r_[yy, yy[::-1], yy[0]],
                color=c,
                lw=1.5 * u,
            )
        q1, med, q3 = np.quantile(vals, [0.25, 0.5, 0.75])
        iqr = q3 - q1
        inside = vals[(vals >= q1 - 1.5 * iqr) & (vals <= q3 + 1.5 * iqr)]
        lo, hi = inside.min(), inside.max()
        ax.vlines([x, x], [lo, q3], [q1, hi], colors=c, lw=1.2 * u)
        dx = half * 0.25
        ax.add_patch(
            Rectangle(
                (x - dx, q1), 2 * dx, q3 - q1, fill=False, edgecolor=c, lw=1.5 * u
            )
        )
        ax.hlines(med, x - dx, x + dx, colors=c, lw=1.5 * u)
        out = vals[(vals < lo) | (vals > hi)]
        if len(out):
            ax.scatter(np.full(len(out), x), out, s=(1.25 * u) ** 2, c=c, lw=0)
