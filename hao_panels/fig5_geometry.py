"""Measured positions in the supplied 1452 by 2048 graphic. Units are design pixels."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "figures/fig05"
SIZE = (1452, 2048)
REGISTRATION = (201.69481578, 49.30436374, 4.08747008, 4.08772543)
BOX = dict(
    A=(4, 4, 1130, 353),
    B=(1096, 4, 353, 634),
    C=(4, 351, 506, 285),
    D=(510, 351, 624, 285),
    E=(4, 632, 1445, 347),
    F=(4, 977, 1445, 309),
    G=(4, 1268, 1445, 200),
    H=(4, 1455, 1445, 296),
    I=(4, 1750, 484, 294),
    J=(488, 1750, 483, 294),
    K=(971, 1750, 478, 294),
)


def owner(x, y):
    if (x > 1132 and y < 639) or (x > 1095 and y < 70):
        return "B"
    if y < 351 or (y < 357 and 710 < x < 805):
        return "A"
    if y < 636:
        return "C" if x < 508 else "D"
    if y < 979:
        return "E"
    if y < 1285 and (y < 1268 or x > 37):
        return "F"
    if y < 1468 and not (x < 35 and y > 1454):
        return "G"
    if y < 1750:
        return "H"
    return "I" if x < 489 else ("J" if x < 973 else "K")


CLOUDS = {
    "lobules": ("B", (1140, 89, 273, 194)),
    "section_0": ("B", (1148, 413, 134, 105)),
    "section_1": ("B", (1282, 413, 135, 105)),
    "section_2": ("B", (1148, 529, 134, 101)),
    "section_3": ("B", (1282, 529, 135, 101)),
    "ap": ("C", (338, 364, 159, 125)),
    "vh": ("C", (338, 495, 160, 125)),
}
ARTWORK = {
    "A": dict(
        unregistered=(32, 64, 226, 135),
        registered=(33, 220, 218, 117),
        surface=(289, 212, 117, 129),
        section_mesh=(405, 212, 118, 130),
        total_rna=(579, 102, 105, 119),
        lobules_3d=(691, 102, 99, 121),
        gene_view_1=(577, 227, 104, 119),
        gene_view_2=(692, 227, 100, 119),
        coordinate_key=(920, 304, 150, 23),
    ),
    "F": {
        **{
            f"sagittal_{i}": b
            for i, b in enumerate(
                [
                    (35, 1049, 176, 208),
                    (231, 1047, 259, 211),
                    (537, 1046, 168, 212),
                    (732, 1046, 262, 212),
                    (1027, 1060, 188, 208),
                    (1228, 1060, 189, 208),
                ]
            )
        },
        "expression_key": (796, 1266, 161, 17),
    },
    "G": {
        **{
            f"surface_{i}": b
            for i, b in enumerate(
                [
                    (42, 1316, 232, 131),
                    (296, 1324, 211, 119),
                    (520, 1338, 205, 96),
                    (754, 1316, 234, 131),
                    (1006, 1324, 211, 119),
                    (1228, 1338, 210, 96),
                ]
            )
        },
        "expression_key": (1232, 1447, 160, 17),
    },
    "H": {
        **{
            f"coronal_{i}": b
            for i, b in enumerate(
                [
                    (38, 1503, 217, 216),
                    (254, 1503, 230, 216),
                    (489, 1503, 251, 216),
                    (749, 1503, 211, 216),
                    (963, 1503, 228, 216),
                    (1193, 1503, 248, 216),
                ]
            )
        },
        "expression_key": (1230, 1731, 161, 19),
    },
}
RADAR_CENTERS = [
    (195.56, 813.42),
    (551.785, 811.645),
    (912.45, 811.67),
    (1273.02, 811.67),
]
SPOKES = [
    "VI",
    "IV_V",
    "III",
    "I_II",
    "PFl",
    "Fl",
    "X",
    "Sim",
    "Crus II",
    "Crus I",
    "Par",
    "Cop",
    "IX",
    "VIII",
    "VII",
]
RADAR_COLORS = [["#ee1d25", "#fff101", "#25a9ff"]] * 2 + [
    ["#e60012", "#fff100", "#2ea7e0"]
] * 2
REGIONS = ["100", "110", "010", "111", "101", "011", "001"]
VENN_COUNTS = [[254, 232, 394, 51, 57, 170, 261], [377, 69, 355, 36, 81, 84, 336]]
V_CENTERS = [
    [(123.10, 1869.10), (203.07, 1869.10), (163.58, 1934.45)],
    [(328.02, 1869.85), (406.68, 1869.85), (367.98, 1933.68)],
]
# Optional image slots for the source silhouettes. These also accept a replacement symbol.
ICON_BOXES = {
    "A": [(39, 69, 53, 34)],
    "F": [
        (162, 1033, 53, 35),
        (454, 1035, 28, 31),
        (660, 1033, 53, 35),
        (946, 1035, 28, 31),
    ],
    "G": [
        (221, 1327, 53, 34),
        (455, 1329, 28, 31),
        (667, 1328, 41, 28),
        (945, 1327, 53, 34),
        (1179, 1329, 28, 31),
        (1391, 1328, 41, 28),
    ],
    "H": [
        (43, 1505, 53, 34),
        (261, 1507, 28, 31),
        (494, 1506, 41, 28),
        (761, 1505, 53, 34),
        (963, 1507, 28, 31),
        (1196, 1506, 41, 28),
    ],
    "I": [
        (108, 1821, 31, 21),
        (185, 1818, 40, 26),
        (152, 1962, 21, 23),
        (311, 1821, 31, 21),
        (387, 1818, 40, 26),
        (356, 1959, 21, 23),
    ],
}
SPECIES = ["Macaque", "Marmoset", "Mouse"]
LOBULES = [
    "Cop",
    "Crus I",
    "Crus II",
    "Fl",
    "I",
    "II",
    "III",
    "IV",
    "IX",
    "V",
    "VI",
    "VII",
    "VIII",
    "X",
    "PFl",
    "Par",
    "Sim",
]
FEATURES = ["IGFBP5", "SNCA", "SP5", "OTX2"]


def name_fields(letter):
    fields = {}
    if letter in "DEJK":
        fields["species"] = SPECIES
    if letter in "EFGH":
        fields["features"] = FEATURES
    if letter in "IJK":
        fields["regions"] = ["Anterior", "Posterior"]
    if letter == "E":
        fields.update(spokes=SPOKES, regions=["Anterior", "Posterior", "Vestibular"])
    if letter == "B":
        fields["lobules"] = LOBULES
    if letter == "D":
        fields["schemes"] = ["Vestibular", "AP", "VH"]
    if letter == "J":
        fields["layers"] = ["Granular layer", "Purkinje layer", "Molecular layer"]
    if letter == "K":
        fields["associations"] = ["Plcb4-related genes", "Aldoc-related genes"]
    return fields
