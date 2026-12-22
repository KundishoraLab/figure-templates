"""Native Figure 3 geometry in design pixels, top-left origin."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "figures/fig03"
BOX = {
    "A": (0, 0, 565, 651),
    "B": (573, 0, 400, 630),
    "C": (975, 0, 394, 628),
    "D": (0, 641, 1369, 500),
    "E": (0, 1142, 692, 596),
    "F": (696, 1141, 673, 315),
    "G": (696, 1464, 673, 237),
    "H": (0, 1738, 653, 292),
    "I": (659, 1739, 363, 291),
    "J": (1018, 1737, 351, 311),
}
# Slot bounds for user-supplied images and spatial coordinates.
MAPS = [(27, 657, 386, 466), (456, 661, 444, 479)]
DCHARTS = [(980.5, 727.9, 381.0, 134.8), (980.5, 946.2, 381.0, 124.6)]
FCHARTS = [
    (774.9, 1242.3, 209.3, 32.55),
    (1107.5, 1242.3, 210.5, 32.55),
    (774.9, 1381.7, 209.3, 32.55),
    (1107.5, 1381.7, 210.5, 32.55),
]
JCHART = (1076.4, 1982.0, 277.1, 182.5)
ECHARTS = [
    (568.6, 1301.2, 99.4, 41.0),
    (569, 1490.0, 99.4, 58.2),
    (567.1, 1679.3, 99.4, 33.35),
]


def owner(x, y):
    if y < 651:
        if x < 569 and (y < 640 or x > 70):
            return "A"
        if x >= 975:
            return "C"
        if x >= 569:
            return "B"
    if y < 1142:
        return "D"
    if y < 1738:
        return "E" if x < 695 else ("F" if y < 1464 else "G")
    return "H" if x < 655 else ("I" if x < 1018 else "J")
