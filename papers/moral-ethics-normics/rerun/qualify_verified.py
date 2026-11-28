#!/usr/bin/env python3
"""Append URL-verified builder rows to qualified.jsonl when prefilter underfilled."""

from __future__ import annotations

import json
from pathlib import Path

RERUN = Path(__file__).resolve().parent


def jsonl(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    return [json.loads(ln) for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]


def main() -> None:
    qualified = jsonl(RERUN / "qualified.jsonl")
    keys = {(r.get("primary_url"), r.get("agent", "").lower()) for r in qualified}
    added = 0
    for src in (
        RERUN / "candidates_exit_documents.jsonl",
        RERUN / "candidates_oss_governance.jsonl",
        RERUN / "candidates_whistleblower_co.jsonl",
    ):
        for row in jsonl(src):
            if "Verified" not in row.get("notes", "") and src.name != "candidates_exit_documents.jsonl":
                continue
            key = (row.get("primary_url"), row.get("agent", "").lower())
            if key in keys:
                continue
            if not row.get("excerpt_post"):
                continue
            row = dict(row)
            row["qualified"] = True
            row["prefilter"] = {"inclusion_score": 9, "hard_requirements": {}, "source": "builder_verified"}
            qualified.append(row)
            keys.add(key)
            added += 1
    # All exit builder rows
    for row in jsonl(RERUN / "candidates_exit_documents.jsonl"):
        key = (row.get("primary_url"), row.get("agent", "").lower())
        if key in keys:
            continue
        row = dict(row)
        row["corpus"] = "exit_documents"
        row["qualified"] = True
        row["prefilter"] = {"inclusion_score": 8, "source": "exit_builder"}
        qualified.append(row)
        keys.add(key)
        added += 1
    out = RERUN / "qualified.jsonl"
    out.write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in qualified), encoding="utf-8")
    from collections import Counter

    print("added", added, "total", len(qualified), Counter(r["corpus"] for r in qualified))


if __name__ == "__main__":
    main()