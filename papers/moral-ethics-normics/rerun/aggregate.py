#!/usr/bin/env python3
"""Aggregate coded episodes into report, CSV, review queue."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from coding_utils import annotate_coding

RERUN_DIR = Path(__file__).resolve().parent


def jsonl_read(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def patterns_list(coding: dict) -> list[str]:
    pats = coding.get("patterns")
    if isinstance(pats, list) and pats:
        return [str(p) for p in pats]
    c = annotate_coding(coding)
    return c.get("patterns") or []


def flatten_row(row: dict) -> dict:
    c = annotate_coding(row.get("coding") or {})
    pats = patterns_list(c)
    return {
        "episode_id": row.get("episode_id", ""),
        "corpus": row.get("corpus", ""),
        "title": row.get("title", ""),
        "agent": row.get("agent", ""),
        "resolution_date": row.get("resolution_date", ""),
        "primary_url": row.get("primary_url", ""),
        "patterns": ";".join(pats),
        "pattern": c.get("pattern", ""),
        "M_active": c.get("M_active", ""),
        "M_sat": c.get("M_sat", ""),
        "E_active": c.get("E_active", ""),
        "E_sat": c.get("E_sat", ""),
        "N_active": c.get("N_active", ""),
        "N_sat": c.get("N_sat", ""),
        "evidence_tier": c.get("evidence_tier", ""),
        "confidence": c.get("confidence", ""),
        "adversarial_verdict": row.get("adversarial_verdict", ""),
        "accepted": row.get("accepted", False),
        "coding_rationale": (c.get("coding_rationale") or "")[:500],
    }


def main() -> None:
    rows = jsonl_read(RERUN_DIR / "coded_episodes.jsonl")
    accepted = [
        r for r in rows
        if r.get("accepted")
        and (r.get("coding") or {}).get("pattern") != "not_codable"
    ]
    if not accepted and rows:
        accepted = [
            r for r in rows
            if (r.get("coding") or {}).get("confidence", 0) >= 3
            and r.get("adversarial_verdict", "skip") != "reject"
        ]

    flat = [flatten_row(r) for r in accepted]
    csv_path = RERUN_DIR / "cases.csv"
    if flat:
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=flat[0].keys())
            w.writeheader()
            w.writerows(flat)

    by_corpus = Counter(r["corpus"] for r in flat)
    pattern_episodes = Counter()  # episodes with at least one tag
    pattern_assignments = Counter()  # multi-label: sum over tags
    for r in accepted:
        c = annotate_coding(r.get("coding") or {})
        pats = patterns_list(c)
        if not pats:
            pat = c.get("pattern", "none")
            pattern_episodes[pat] += 1
        else:
            for p in pats:
                pattern_assignments[p] += 1
            pattern_episodes["(any directional)"] += 1

    multi = sum(
        1 for r in accepted if len(patterns_list(annotate_coding(r.get("coding") or {}))) > 1
    )

    lines = [
        "# Archival rerun report",
        "",
        "## Summary",
        f"- Coded episodes (file): {len(rows)}",
        f"- Accepted for analysis: {len(flat)}",
        f"- Episodes with **2+ directional patterns**: {multi}",
        "",
        "### By corpus",
    ]
    for k, v in sorted(by_corpus.items()):
        lines.append(f"- `{k}`: {v}")
    lines.extend([
        "",
        "### Directional pattern **assignments** (multi-label; sum can exceed episodes)",
        "",
    ])
    for pat in ("E/N", "N/E", "E/M", "M/E", "N/M", "M/N"):
        lines.append(f"- `{pat}`: {pattern_assignments.get(pat, 0)}")
    lines.extend([
        "",
        "### Legacy primary `pattern` field",
        "",
    ])
    primary = Counter(r["pattern"] for r in flat)
    for pat in ("E/N", "N/E", "E/M", "M/E", "N/M", "M/N", "none", "mixed"):
        lines.append(f"- `{pat}`: {primary.get(pat, 0)}")
    lines.extend([
        "",
        "See `cases.csv` (`patterns` column) and `coding_audit.jsonl`.",
    ])
    (RERUN_DIR / "archival-rerun-report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    review = []
    for r in rows:
        c = r.get("coding") or {}
        conf = int(c.get("confidence", 5))
        adv = r.get("adversarial_verdict", "skip")
        if conf <= 2 or adv == "revise":
            review.append({
                "episode_id": r.get("episode_id"),
                "confidence": conf,
                "adversarial_verdict": adv,
                "pattern": c.get("pattern"),
                "patterns": patterns_list(c),
            })
    rq_lines = ["# Review queue", ""]
    for item in sorted(review, key=lambda x: x["confidence"]):
        rq_lines.append(
            f"- **{item['episode_id']}** conf={item['confidence']} "
            f"patterns={item['patterns']}"
        )
    (RERUN_DIR / "review_queue.md").write_text("\n".join(rq_lines) + "\n", encoding="utf-8")

    by_pat: dict[str, list] = defaultdict(list)
    for r in flat:
        for p in (r["patterns"].split(";") if r["patterns"] else [r["pattern"]]):
            if p:
                by_pat[p].append(r)
    cp_lines = ["# Cases by pattern", ""]
    for pat, items in sorted(by_pat.items()):
        cp_lines.append(f"## {pat}")
        for it in items[:5]:
            cp_lines.append(f"- `{it['episode_id']}` — {it['title']} ({it['agent']})")
        cp_lines.append("")
    (RERUN_DIR / "cases_by_pattern.md").write_text("\n".join(cp_lines), encoding="utf-8")
    print(f"Wrote report, {len(flat)} cases; multi-label episodes={multi}")


if __name__ == "__main__":
    main()