"""Project a triangular mesh with a value at each vertex into a replaceable RGBA image."""

import numpy as np
from PIL import Image, ImageDraw

GRADIENT = ["#66c2db", "#22449d", "#140c2d", "#090606", "#b81c24", "#f98022", "#ffed36"]
POSITIVE = ["#f3efeb", "#e7c2ad", "#ca7363", "#a12738", "#751023"]
NEGATIVE = ["#f0f0f1", "#d0d5e7", "#a4a9d5", "#686ca8", "#393369"]


def project(xyz, azimuth, elevation):
    az, el = np.deg2rad([azimuth, elevation])
    horizontal = np.array([np.cos(az), np.sin(az), 0])
    depth = np.array([-np.sin(az) * np.cos(el), np.cos(az) * np.cos(el), np.sin(el)])
    up = np.cross(horizontal, depth)
    return xyz @ np.stack([horizontal, -up, depth]).T


def view_scale(xyz, size, views):
    """Uniform design pixels per coordinate unit that fit all requested views."""
    w, h = size
    count = len(views)
    limits = []
    for az, el in views:
        xy = project(xyz, az, el)[:, :2]
        dx, dy = np.ptp(xy, axis=0)
        if min(dx, dy) <= 0:
            raise ValueError("Degenerate surface view")
        limits.extend([0.94 * w / count / dx, 0.91 * h / dy])
    return min(limits)


def surface_image(
    xyz,
    faces,
    values,
    size,
    views,
    *,
    palette=GRADIENT,
    limits=None,
    scale=None,
    supersample=2,
):
    """Render an orthographic map. Input and calibration use the same coordinate units."""
    xyz = np.asarray(xyz, float)
    faces = np.asarray(faces)
    values = np.asarray(values, float)
    if (
        xyz.ndim != 2
        or xyz.shape[1] != 3
        or values.shape != (len(xyz),)
        or not np.isfinite(xyz).all()
    ):
        raise ValueError("Each finite 3D vertex needs one value")
    if (
        faces.ndim != 2
        or faces.shape[1] != 3
        or faces.dtype.kind not in "iu"
        or len(faces) == 0
        or faces.min() < 0
        or faces.max() >= len(xyz)
    ):
        raise ValueError("Faces must contain three valid zero-based vertex indices")
    if not views or min(size) <= 0 or supersample < 1:
        raise ValueError("Supply views and positive image dimensions")
    if not np.isfinite(values).any():
        raise ValueError("A surface needs at least one finite value")
    lo, hi = limits if limits is not None else [np.nanmin(values), np.nanmax(values)]
    if hi == lo:
        lo, hi = lo - 0.5, hi + 0.5
    if not np.isfinite([lo, hi]).all() or hi <= lo:
        raise ValueError("Color limits must be finite and increase")
    colors = np.array([[int(c[j : j + 2], 16) for j in (1, 3, 5)] for c in palette])
    if len(colors) < 2:
        raise ValueError("A surface colormap needs at least two colors")
    fit = view_scale(xyz, size, views)
    if scale is None:
        scale = fit
    if not 0 < scale <= fit * (1 + 1e-6):
        raise ValueError("Surface scale exceeds the available view bounds")
    w, h = size
    image = Image.new("RGBA", (w * supersample, h * supersample))
    triangle_values = values[faces].mean(axis=1)
    good = np.isfinite(triangle_values)
    t = np.clip(np.nan_to_num((triangle_values - lo) / (hi - lo)), 0, 1)
    rgb = np.stack(
        [np.interp(t, np.linspace(0, 1, len(colors)), colors[:, i]) for i in range(3)],
        axis=1,
    )
    draw = ImageDraw.Draw(image)
    for view, (az, el) in enumerate(views):
        points = project(xyz, az, el)
        xy = points[:, :2]
        mid = (xy.min(0) + xy.max(0)) / 2
        projected = np.rint(
            ((xy - mid) * scale + [w * (view + 0.5) / len(views), h * 0.5])
            * supersample
        ).astype(int)
        tri = points[faces]
        norm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        length = np.linalg.norm(norm, axis=1)
        norm /= np.maximum(length, 1e-12)[:, None]
        norm *= np.where(norm[:, 2] >= 0, 1, -1)[:, None]
        light = 0.61 + 0.39 * np.maximum(0, norm @ np.array([-0.3, -0.45, 0.84]))
        tint = np.clip(rgb * light[:, None], 0, 255).astype("uint8")
        for k in np.argsort(tri[:, :, 2].mean(1)):
            if good[k] and length[k] > 1e-12:
                draw.polygon(
                    projected[faces[k]].ravel().tolist(), fill=tuple(tint[k]) + (255,)
                )
    return image, scale
