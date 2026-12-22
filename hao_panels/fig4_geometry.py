"""Registration and native panel bounds for the layer-specific expression figure."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "figures/fig04"
BOX = {
    "A": (0, 0, 586, 391),
    "B": (592, 0, 728, 391),
    "C": (0, 392, 213, 329),
    "D": (218, 392, 1102, 339),
    "E": (0, 731, 1320, 687),
    "F": (0, 1399, 1320, 649),
}
SIZE = (1320, 2048)
X0, Y0, SX, SY = 202.66000073, 164.34045954, 3.72358272, 3.72358807
REGIONS = [
    ["110", "111", "100", "010", "101", "001", "011"],
    ["001", "010", "011", "111", "100", "110", "101"],
    ["100", "010", "110", "001", "111", "011", "101"],
]
PUBLISHED = [
    [4567, 2280, 1966, 808, 287, 172, 148],
    [2544, 520, 459, 395, 216, 167, 137],
    [113, 92, 58, 34, 30, 11, 9],
]
PALETTE = ["#d94b35", "#4cb0c8", "#129880"]
DOT_GRADIENT = ["#498ea4", "#898284", "#af7465", "#cc6246", "#e54924"]
BBOX = [(594, 53, 240, 311), (837, 53, 240, 311), (1080, 53, 240, 311)]


def owner(x, y):
    if y < 391:
        return "A" if x < 589 else "B"
    if y < 731:
        return "C" if x < 215 else "D"
    if y < 1418 and not (x < 34 and y > 1398):
        return "E"
    return "F"
