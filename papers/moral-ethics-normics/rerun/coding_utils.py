"""Derive multi-label directional patterns from M/E/N satisfaction flags."""

from __future__ import annotations

from typing import Any

DIRECTIONAL = (
    "E/N",
    "N/E",
    "E/M",
    "M/E",
    "N/M",
    "M/N",
)


def _bool(v: Any) -> bool:
    return v is True or (isinstance(v, str) and v.lower() == "true")


def derive_directional_patterns(coding: dict[str, Any]) -> list[str]:
    """Pattern X/Y: X satisfied, Y active and not satisfied."""
    found: list[str] = []
    for pat in DIRECTIONAL:
        sat_ch, unsat_ch = pat.split("/")
        if (
            _bool(coding.get(f"{sat_ch}_sat"))
            and _bool(coding.get(f"{unsat_ch}_active"))
            and not _bool(coding.get(f"{unsat_ch}_sat"))
        ):
            found.append(pat)
    return found


def annotate_coding(coding: dict[str, Any]) -> dict[str, Any]:
    """Add `patterns` (list) and `pattern` (legacy primary label)."""
    patterns = derive_directional_patterns(coding)
    out = {**coding, "patterns": patterns}
    if len(patterns) == 1:
        out["pattern"] = patterns[0]
    elif len(patterns) == 0:
        all_sat = all(_bool(coding.get(f"{c}_sat")) for c in "MEN")
        any_active_unsat = any(
            _bool(coding.get(f"{c}_active")) and not _bool(coding.get(f"{c}_sat"))
            for c in "MEN"
        )
        if not any_active_unsat and any(_bool(coding.get(f"{c}_sat")) for c in "MEN"):
            out["pattern"] = "none"
        elif any_active_unsat:
            out["pattern"] = "mixed"
        else:
            out["pattern"] = "none"
    else:
        out["pattern"] = "mixed"  # legacy: multiple dissociations
    return out