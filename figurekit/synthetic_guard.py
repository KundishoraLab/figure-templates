"""Reusable provenance and watermark guards for synthetic / mock FigureKit renders.

When an assay readout (for example, post-Xenium KRAS G12D protein or BaseScope RNA
staining) is not yet available, figure prototypes can render synthetic overlays and
placeholder quantitative panels while guaranteeing two invariants:

1. Every synthetic composite or panel carries an unmistakable visual watermark
   (banner and/or corner badge) plus machine-readable provenance in ``doc["notes"]``.
2. Measured-mode builds validate required input slots against an explicit
   ``DataSlotContract`` and refuse to mix synthetic fixtures into real exports.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from . import model

DEFAULT_WATERMARK = "MOCK / SYNTHETIC — AWAITING REAL ASSAY DATA"


def stamp_synthetic_watermark(
    doc: dict,
    label: str = DEFAULT_WATERMARK,
    *,
    detail: str | None = None,
    banner: bool = True,
    corner_badge: bool = True,
    diagonal: bool = False,
    banner_height: float | None = None,
    bg_color: str = "#9e1c20",
    text_color: str = "#ffffff",
) -> dict:
    """Attach a non-destructive synthetic watermark panel and provenance note to a FigureKit doc.

    The watermark is added as a top-level ``image_grid`` diagram panel whose items
    use standard FigureKit primitives, so the resulting document remains valid under
    ``figurekit.validate(doc)`` and exports cleanly to PNG, PDF, SVG, and JSON.
    """
    w = float(doc["width"])
    h = float(doc["height"])
    bh = float(banner_height) if banner_height is not None else max(22.0, min(36.0, round(h * 0.024)))
    font_size = max(10.0, min(16.0, round(bh * 0.48)))

    items: list[dict] = []
    if banner:
        items.append(
            {
                "type": "rect",
                "box": [0, 0, w, bh],
                "color": bg_color,
                "edge": "none",
                "width": 0,
                "z": 90,
            }
        )
        items.append(
            {
                "type": "text",
                "at": [w / 2.0, bh / 2.0],
                "text": label,
                "size": font_size,
                "weight": "bold",
                "color": text_color,
                "ha": "center",
                "va": "center",
                "z": 91,
            }
        )

    if corner_badge:
        badge_w = min(w * 0.36, max(160.0, len("SYNTHETIC MOCK") * font_size * 0.78))
        badge_h = max(18.0, bh * 0.78)
        bx = w - badge_w - 8.0
        by = h - badge_h - 8.0
        items.append(
            {
                "type": "rect",
                "box": [bx, by, badge_w, badge_h],
                "color": "#fff3cd",
                "edge": bg_color,
                "width": 1.6,
                "z": 90,
            }
        )
        items.append(
            {
                "type": "text",
                "at": [bx + badge_w / 2.0, by + badge_h / 2.0],
                "text": "SYNTHETIC / MOCK",
                "size": max(9.0, font_size * 0.82),
                "weight": "bold",
                "color": bg_color,
                "ha": "center",
                "va": "center",
                "z": 91,
            }
        )

    if diagonal:
        items.append(
            {
                "type": "text",
                "at": [w / 2.0, h / 2.0],
                "text": "SYNTHETIC MOCK",
                "size": max(28.0, min(72.0, w * 0.045)),
                "weight": "bold",
                "color": "#d6b8b9",
                "ha": "center",
                "va": "center",
                "rotation": 28,
                "z": 85,
            }
        )

    if items:
        watermark_panel = model.panel(
            "image_grid",
            box=[0, 0, w, h],
            letter="",
            title="",
            source="synthetic",
            params={
                "design": {
                    "size": [w, h],
                    "diagram": True,
                    "letter_in_items": True,
                    "watermark": True,
                    "items": items,
                }
            },
        )
        # Remove any existing watermark panel before appending to stay idempotent
        doc["panels"] = [
            p
            for p in doc.get("panels", [])
            if not (p.get("params", {}).get("design") or {}).get("watermark")
        ]
        doc["panels"].append(watermark_panel)

    note_prefix = f"[SYNTHETIC / MOCK] {label}"
    if detail:
        note_prefix = f"{note_prefix} — {detail}"
    existing_notes = (doc.get("notes") or "").strip()
    if note_prefix not in existing_notes:
        doc["notes"] = f"{note_prefix}\n{existing_notes}".strip()

    return model.validate(doc)


@dataclass(frozen=True)
class DataSlotSpec:
    """Declares one replaceable input slot (image, table, or manifest) for a figure."""

    name: str
    kind: str  # "table" | "image" | "json"
    description: str
    required_columns: tuple[str, ...] = ()
    synthetic_default: str | None = None
    requires_g12d_assay: bool = False


@dataclass
class DataSlotContract:
    """Validates whether a set of figure slots is ready for measured vs synthetic rendering."""

    figure_name: str
    slots: Sequence[DataSlotSpec] = field(default_factory=tuple)

    def check(
        self,
        resolved_paths: dict[str, Path | None],
        *,
        mode: str = "synthetic",
        synthetic_markers: Iterable[str] = ("synthetic", "mock", "simulated", "fixture"),
    ) -> dict:
        if mode not in ("synthetic", "measured"):
            raise ValueError(f"mode must be 'synthetic' or 'measured', got {mode!r}")

        missing: list[str] = []
        synthetic_leaks: list[str] = []
        ready: list[str] = []

        for slot in self.slots:
            path = resolved_paths.get(slot.name)
            if path is None or not Path(path).exists():
                missing.append(slot.name)
                continue
            p_str = str(path).lower()
            if mode == "measured" and any(tok in p_str for tok in synthetic_markers):
                synthetic_leaks.append(f"{slot.name} ({path})")
                continue
            ready.append(slot.name)

        ok = not missing and not synthetic_leaks
        return {
            "figure": self.figure_name,
            "mode": mode,
            "ok": ok,
            "ready": ready,
            "missing": missing,
            "synthetic_leaks": synthetic_leaks,
        }
