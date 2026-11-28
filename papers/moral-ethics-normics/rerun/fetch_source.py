#!/usr/bin/env python3
"""Fetch primary URLs and store snapshots for audit."""

from __future__ import annotations

import argparse
import hashlib
import time
from pathlib import Path

import urllib.request

SNAPSHOT_DIR = Path(__file__).resolve().parent / "snapshots"


def fetch(url: str, timeout: int = 30) -> tuple[str, str]:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "agency-detect-normics-rerun/1.0"},
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read()
    text = raw.decode("utf-8", errors="replace")
    digest = hashlib.sha256(raw).hexdigest()[:16]
    return text, digest


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("url")
    p.add_argument("--sleep", type=float, default=1.0)
    args = p.parse_args()
    SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
    time.sleep(args.sleep)
    text, digest = fetch(args.url)
    out = SNAPSHOT_DIR / f"{digest}.txt"
    out.write_text(text[:500_000], encoding="utf-8")
    print(f"Wrote {out} ({len(text)} chars)")


if __name__ == "__main__":
    main()