#!/usr/bin/env python3
"""Normative closure archival rerun — prefilter, code, adversarial."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import re
import sys
from pathlib import Path
from typing import Any

import yaml

from coding_utils import annotate_coding

try:
    from dotenv import load_dotenv
except ImportError:
    load_dotenv = None  # type: ignore

try:
    from openai import OpenAI
except ImportError:
    OpenAI = None  # type: ignore

RERUN_DIR = Path(__file__).resolve().parent
REPO_ROOT = RERUN_DIR.parents[3]
CRITERIA_PATH = RERUN_DIR / "criteria.yaml"
CACHE_DIR = RERUN_DIR / "cache"
PROMPTS_DIR = RERUN_DIR / "prompts"


def load_criteria() -> dict[str, Any]:
    with open(CRITERIA_PATH, encoding="utf-8") as f:
        return yaml.safe_load(f)


def load_env() -> None:
    if load_dotenv is None:
        return
    for p in (REPO_ROOT / ".env", RERUN_DIR / ".env"):
        if p.is_file():
            load_dotenv(p)


def read_prompt(name: str) -> str:
    return (PROMPTS_DIR / name).read_text(encoding="utf-8")


def jsonl_read(path: Path) -> list[dict[str, Any]]:
    if not path.is_file():
        return []
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def jsonl_write(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for row in rows:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")


def episode_key(row: dict[str, Any]) -> str:
    return str(row.get("episode_id") or hashlib.md5(
        json.dumps(row, sort_keys=True).encode()
    ).hexdigest()[:12])


def cache_path(stage: str, eid: str) -> Path:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    safe = re.sub(r"[^\w\-]", "_", eid)
    return CACHE_DIR / f"{stage}_{safe}.json"


def get_client() -> OpenAI:
    if OpenAI is None:
        sys.exit("Install openai: pip install openai")
    load_env()
    key = os.environ.get("OPENAI_API_KEY")
    if not key:
        sys.exit("OPENAI_API_KEY not set (repo-root .env)")
    return OpenAI(api_key=key)


def llm_json(
    client: OpenAI,
    model: str,
    system: str,
    user: str,
    stage: str,
    eid: str,
    use_cache: bool = True,
) -> dict[str, Any]:
    cp = cache_path(stage, eid)
    if use_cache and cp.is_file():
        return json.loads(cp.read_text(encoding="utf-8"))

    resp = client.chat.completions.create(
        model=model,
        messages=[
            {"role": "system", "content": system},
            {"role": "user", "content": user},
        ],
        response_format={"type": "json_object"},
        temperature=0.2,
    )
    text = resp.choices[0].message.content or "{}"
    data = json.loads(text)
    cp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def merge_candidates() -> None:
    patterns = [
        "candidates_oss_governance.jsonl",
        "candidates_exit_documents.jsonl",
        "candidates_whistleblower_co.jsonl",
        "candidates_judicial_dissent_overflow.jsonl",
        "seeds/calibration.jsonl",
        "seeds/curated_bootstrap.jsonl",
        "seeds/extra_whistleblower.jsonl",
        "candidates_conduct_discourse.jsonl",
    ]
    seen: set[tuple[str, str]] = set()
    merged: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []

    for rel in patterns:
        path = RERUN_DIR / rel
        for row in jsonl_read(path):
            agent = str(row.get("agent", "")).strip().lower()
            url = str(row.get("primary_url", "")).strip()
            key = (url, agent)
            if key in seen and url:
                rejected.append({"reason": "duplicate", **row})
                continue
            seen.add(key)
            if not row.get("episode_id"):
                slug = re.sub(r"[^a-z0-9]+", "_", row.get("title", "ep")[:40]).strip("_")
                row["episode_id"] = f"{row.get('corpus', 'unk')}_{slug}"
            merged.append(row)

    jsonl_write(RERUN_DIR / "candidates.jsonl", merged)
    jsonl_write(RERUN_DIR / "candidates_rejected.jsonl", rejected)
    print(f"Merged {len(merged)} candidates ({len(rejected)} duplicates)")


def prefilter_one(client: OpenAI, criteria: dict, row: dict) -> dict[str, Any]:
    model = criteria["models"]["prefilter"]
    system = read_prompt("prefilter.md")
    user = json.dumps(row, indent=2)
    pf = llm_json(client, model, system, user, "prefilter", episode_key(row))
    out = {**row, "prefilter": pf}
    hr = pf.get("hard_requirements") or {}
    score = int(pf.get("inclusion_score", 0))
    mins = criteria["prefilter"]["min_inclusion_score"]
    all_hard = all(hr.get(k, False) for k in criteria["inclusion_hard_requirements"])
    out["qualified"] = score >= mins and all_hard
    return out


def cmd_prefilter(limit: int | None, append: bool = False) -> None:
    criteria = load_criteria()
    client = get_client()
    rows = jsonl_read(RERUN_DIR / "candidates.jsonl")
    existing_pf: list[dict[str, Any]] = []
    existing_q: list[dict[str, Any]] = []
    seen_id: set[str] = set()
    if append:
        existing_pf = jsonl_read(RERUN_DIR / "prefilter_all.jsonl")
        existing_q = jsonl_read(RERUN_DIR / "qualified.jsonl")
        seen_id = {str(r.get("episode_id")) for r in existing_pf}
        rows = [r for r in rows if str(r.get("episode_id")) not in seen_id]
    if limit:
        rows = rows[:limit]
    out = list(existing_pf)
    qualified = list(existing_q)
    for i, row in enumerate(rows):
        print(f"prefilter {i+1}/{len(rows)} {row.get('episode_id')}")
        r = prefilter_one(client, criteria, row)
        out.append(r)
        if r.get("qualified"):
            qualified.append(r)
    jsonl_write(RERUN_DIR / "prefilter_all.jsonl", out)
    jsonl_write(RERUN_DIR / "qualified.jsonl", qualified)
    print(f"Qualified {len(qualified)}/{len(out)} (wrote {len(rows)} new)")


def code_one(client: OpenAI, criteria: dict, row: dict) -> dict[str, Any]:
    model = criteria["models"]["code"]
    system = read_prompt("code_men.md")
    user = json.dumps(row, indent=2)
    coding = llm_json(client, model, system, user, "code", episode_key(row))
    coding = annotate_coding(coding)
    return {**row, "coding": coding}


def cmd_code(limit: int | None, append: bool = False) -> None:
    criteria = load_criteria()
    client = get_client()
    rows = jsonl_read(RERUN_DIR / "qualified.jsonl")
    existing: dict[str, dict] = {}
    if append:
        for row in jsonl_read(RERUN_DIR / "coded_episodes.jsonl"):
            existing[str(row.get("episode_id"))] = row
        rows = [r for r in rows if str(r.get("episode_id")) not in existing]
    if limit:
        rows = rows[:limit]
    coded = list(existing.values()) if append else []
    for i, row in enumerate(rows):
        print(f"code {i+1}/{len(rows)} {row.get('episode_id')}")
        coded.append(code_one(client, criteria, row))
    jsonl_write(RERUN_DIR / "coded_episodes.jsonl", coded)
    print(f"Coded {len(coded)} episodes (wrote {len(rows)} new)")


def adversarial_one(client: OpenAI, criteria: dict, row: dict) -> dict[str, Any]:
    model = criteria["models"]["adversarial"]
    system = read_prompt("adversarial.md")
    user = json.dumps(
        {"episode": row, "coding": row.get("coding")}, indent=2
    )
    adv = llm_json(client, model, system, user, "adversarial", episode_key(row))
    out = {**row, "adversarial": adv}
    if adv.get("verdict") == "revise" and adv.get("revised_coding"):
        out["coding"] = annotate_coding(
            {**out.get("coding", {}), **adv["revised_coding"]}
        )
    verdict = adv.get("verdict", "uphold")
    c = out.get("coding") or {}
    out["accepted"] = verdict != "reject" and int(c.get("confidence", 0)) >= 1
    out["adversarial_verdict"] = verdict
    return out


def cmd_adversarial() -> None:
    criteria = load_criteria()
    client = get_client()
    rows = jsonl_read(RERUN_DIR / "coded_episodes.jsonl")
    if not rows:
        sys.exit("No coded_episodes.jsonl — run code first")
    frac = float(criteria["adversarial"]["sample_fraction"])
    conf_thr = int(criteria["adversarial"]["confidence_threshold"])
    rnd = random.Random(42)
    sample_idxs = set(
        rnd.sample(range(len(rows)), max(1, int(len(rows) * frac)))
    )
    audited = []
    audit_log = []
    for i, row in enumerate(rows):
        coding = row.get("coding") or {}
        run_adv = i in sample_idxs or int(coding.get("confidence", 5)) <= conf_thr
        if run_adv:
            row = adversarial_one(client, criteria, row)
            audit_log.append(row)
        else:
            row["adversarial_verdict"] = "skip"
            row["accepted"] = int(coding.get("confidence", 0)) >= 3
        audited.append(row)
    jsonl_write(RERUN_DIR / "coded_episodes.jsonl", audited)
    jsonl_write(RERUN_DIR / "coding_audit.jsonl", audit_log)
    print(f"Adversarial on {len(audit_log)} episodes")


def cmd_recode_patterns() -> None:
    rows = jsonl_read(RERUN_DIR / "coded_episodes.jsonl")
    out = []
    for row in rows:
        c = row.get("coding") or {}
        row = {**row, "coding": annotate_coding(c)}
        out.append(row)
    jsonl_write(RERUN_DIR / "coded_episodes.jsonl", out)
    multi = sum(1 for r in out if len((r.get("coding") or {}).get("patterns") or []) > 1)
    print(f"Re-derived patterns for {len(out)} episodes ({multi} multi-label)")


def cmd_calibrate() -> None:
    criteria = load_criteria()
    client = get_client()
    rows = jsonl_read(RERUN_DIR / "seeds" / "calibration.jsonl")
    for row in rows:
        pf = prefilter_one(client, criteria, row)
        coded = code_one(client, criteria, pf)
        pat = (coded.get("coding") or {}).get("pattern")
        print(f"{row['episode_id']}: qualified={pf.get('qualified')} pattern={pat}")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument(
        "command",
        choices=[
            "merge-candidates",
            "prefilter",
            "code",
            "adversarial",
            "calibrate",
            "recode-patterns",
        ],
    )
    p.add_argument("--limit", type=int, default=None)
    p.add_argument("--append", action="store_true")
    args = p.parse_args()
    if args.command == "merge-candidates":
        merge_candidates()
    elif args.command == "prefilter":
        cmd_prefilter(args.limit, append=args.append)
    elif args.command == "code":
        cmd_code(args.limit, append=args.append)
    elif args.command == "adversarial":
        cmd_adversarial()
    elif args.command == "calibrate":
        cmd_calibrate()
    elif args.command == "recode-patterns":
        cmd_recode_patterns()


if __name__ == "__main__":
    main()