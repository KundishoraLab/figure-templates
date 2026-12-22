"""Standalone projects and a placement API for composing them on another page."""

from copy import deepcopy
from pathlib import Path

import figurekit as fk
from render import FIG, assemble, read_json
from . import figure2, figure3, figure4, figure5, figure6

FIGURES = {1: "ABC", 2: "ABCDEFGH", 3: "ABCDEFGHIJ", 4: "ABCDEF", 5: "ABCDEFGHIJK", 6: "ABCDEF"}


def first_panel(source, letter):
    return fk.extract(source, letter, pad=0)


def panel(figure, letter, variant="reference", settings=None):
    """Return one portable document with its own data, geometry and embedded assets."""
    letter = letter.upper()
    if letter not in list(FIGURES[figure]):
        raise ValueError(f"Figure {figure} has panels {FIGURES[figure]}")
    if figure == 1:
        settings = settings or FIG / "inputs" / variant / "settings.json"
        config = (
            read_json(Path(settings)) if isinstance(settings, (str, Path)) else settings
        )
        return first_panel(assemble(config), letter)
    module = {2: figure2, 3: figure3, 4: figure4, 5: figure5, 6: figure6}[figure]
    settings = settings or module.ROOT / "inputs" / variant / f"{letter}.json"
    return module.build(letter, settings)


def place(page, component, left, top, *, width=None, prefix=""):
    """Place a standalone document with uniform scaling. Return the destination page."""
    scale = width / component["width"] if width is not None else 1
    if scale <= 0:
        raise ValueError("Panel width must be positive")
    bindings = {k: prefix + k for k in component["assets"]}
    for key, new in bindings.items():
        if new in page["assets"] and page["assets"][new] != component["assets"][key]:
            raise ValueError(f"Asset key {new} is in use. Supply a distinct prefix.")
    parts = []
    for original in component["panels"]:
        p = deepcopy(original)
        x, y, w, h = p["box"]
        p["box"] = [left + x * scale, top + y * scale, w * scale, h * scale]
        p["assets"] = {k: bindings[v] for k, v in p["assets"].items()}
        if "panel_group" in p:
            p["panel_group"] = prefix + p["panel_group"]
        parts.append(p)
    combined = dict(
        page,
        panels=page["panels"] + parts,
        assets={
            **page["assets"],
            **{new: component["assets"][key] for key, new in bindings.items()},
        },
    )
    fk.validate(combined)
    page.update(combined)
    return page


def composite(figure, variant="reference", components=None):
    if figure == 1:
        return assemble(read_json(FIG / "inputs" / variant / "settings.json"))
    module = {2: figure2, 3: figure3, 4: figure4, 5: figure5, 6: figure6}[figure]
    result = fk.project(
        f"Hao Fig. {figure} · {variant}", {2: 1468, 3: 1369, 4: 1320, 5: 1452, 6: 1421}[figure], 2048
    )
    for letter, (x, y, _, _) in module.BOX.items():
        part = components[letter] if components else panel(figure, letter, variant)
        place(result, part, x, y)
    if variant == "reference":
        result["reference"] = fk.embed(
            module.ROOT / f"source/science.ado3927-f{figure}.webp"
        )
        result["notes"] = (
            f"Hao et al. Fig. {figure}. See SOURCE.md for mark digitization and published artwork."
        )
    return fk.validate(result)
