#!/usr/bin/env python3
"""Build exit_documents candidate JSONL with URL verification."""

from __future__ import annotations

import html
import json
import re
import sys
import time
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent / "candidates_exit_documents.jsonl"


def fetch(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "agency-detect-collector/1.0"})
    with urllib.request.urlopen(req, timeout=90) as resp:
        return resp.read().decode("utf-8", errors="replace")


def norm_text(raw: str) -> str:
    raw = re.sub(r"<script[^>]*>.*?</script>", " ", raw, flags=re.I | re.S)
    raw = re.sub(r"<[^>]+>", " ", raw)
    raw = html.unescape(raw)
    return re.sub(r"\s+", " ", raw).strip()


def verify(excerpt: str, page: str) -> bool:
    ex = re.sub(r"\s+", " ", excerpt.strip())
    text = norm_text(page)
    return ex.lower() in text.lower()


CANDIDATES: list[dict] = [
    {
        "episode_id": "exit_rust_mod_burntsushi",
        "corpus": "exit_documents",
        "title": "Rust moderation team resignation",
        "agent": "Andrew Gallagher",
        "agent_role": "Rust moderator (BurntSushi)",
        "resolution_event": "Moderation team resigns over Core accountability",
        "resolution_date": "2021-11-22",
        "primary_url": "https://github.com/rust-lang/team/pull/671",
        "excerpt_post": "The entire moderation team resigns, effective immediately.",
        "stakes": "Volunteer moderation role",
        "notes": "PR body",
    },
    {
        "episode_id": "exit_rust_mod_llogiq",
        "corpus": "exit_documents",
        "title": "Rust mod confirms resignation",
        "agent": "Andreas Krennmair",
        "agent_role": "Rust moderator (llogiq)",
        "resolution_event": "Resignation PR discussion",
        "resolution_date": "2021-11-22",
        "primary_url": "https://github.com/rust-lang/team/pull/671",
        "excerpt_post": "I can assure you the resignation is real.",
        "stakes": "Governance protest credibility",
        "notes": "PR comment",
    },
    {
        "episode_id": "exit_fusebox_haskell",
        "corpus": "exit_documents",
        "title": "Fusebox resign or fork",
        "agent": "Adam Haskell",
        "agent_role": "Lead developer",
        "resolution_event": "Threatened resignation and fork",
        "resolution_date": "2009-08-12",
        "primary_url": "http://cfrant.blogspot.com/2009/08/open-letter-to-custodians-of-fusebox.html",
        "excerpt_post": "resign from Lead Developer of the Fusebox Framework",
        "stakes": "Framework leadership",
        "notes": "blog",
    },
    {
        "episode_id": "exit_brett_cannon_sc",
        "corpus": "exit_documents",
        "title": "Brett Cannon steps down from SC",
        "agent": "Brett Cannon",
        "agent_role": "Steering Council member",
        "resolution_event": "Resignation from Python SC",
        "resolution_date": "2020-10-26",
        "primary_url": "https://discuss.python.org/t/a-bit-of-a-personal-change/5025",
        "excerpt_post": "step down from the Python Steering Council",
        "stakes": "Governance role",
        "notes": "discourse",
    },
    {
        "episode_id": "exit_mozilla_eich",
        "corpus": "exit_documents",
        "title": "Mozilla CEO resignation",
        "agent": "Brendan Eich",
        "agent_role": "Mozilla CEO",
        "resolution_event": "CEO resignation",
        "resolution_date": "2014-04-03",
        "primary_url": "https://blog.mozilla.org/press/2014/04/mozilla-ceo-resignation/",
        "excerpt_post": "cannot be an effective leader",
        "stakes": "CEO position",
        "notes": "press blog",
    },
    {
        "episode_id": "exit_nix_fork_letter",
        "corpus": "exit_documents",
        "title": "Nix fork letter",
        "agent": "Signatories",
        "agent_role": "Contributors",
        "resolution_event": "Threatened community fork",
        "resolution_date": "2024-04-24",
        "primary_url": "https://raw.githubusercontent.com/save-nix-together/open-letter/main/content/posts/letter.md",
        "excerpt_post": "actively support, any fork efforts",
        "stakes": "Project continuity",
        "notes": "github raw",
    },
    {
        "episode_id": "exit_ffmpeg_niedermayer",
        "corpus": "exit_documents",
        "title": "FFmpeg leader resignation",
        "agent": "Michael Niedermayer",
        "agent_role": "FFmpeg leader",
        "resolution_event": "Leadership resignation offer",
        "resolution_date": "2015-07-18",
        "primary_url": "https://ffmpeg.org/pipermail/ffmpeg-devel/2015-July/176489.html",
        "excerpt_post": "resigning as leader",
        "stakes": "Project leadership",
        "notes": "mailing list",
    },
    {
        "episode_id": "exit_fsf_rms_letter",
        "corpus": "exit_documents",
        "title": "RMS open letter",
        "agent": "Organizers",
        "agent_role": "Contributors",
        "resolution_event": "FSF reappoints RMS",
        "resolution_date": "2021-03-22",
        "primary_url": "https://rms-open-letter.github.io/",
        "excerpt_post": "removed from all leadership positions",
        "stakes": "Affiliation with FSF",
        "notes": "site",
    },
    {
        "episode_id": "exit_tor_appelbaum",
        "corpus": "exit_documents",
        "title": "Tor separation statement",
        "agent": "Tor Project",
        "agent_role": "Organization",
        "resolution_event": "Jacob Appelbaum left organization",
        "resolution_date": "2016-07-25",
        "primary_url": "https://blog.torproject.org/statement-jacob-appelbaum/",
        "excerpt_post": "Jacob Appelbaum has left the organization",
        "stakes": "Organizational membership",
        "notes": "tor blog",
    },
    {
        "episode_id": "exit_wireguard_donenfeld",
        "corpus": "exit_documents",
        "title": "LKML withdrawal",
        "agent": "Jason A. Donenfeld",
        "agent_role": "WireGuard author",
        "resolution_event": "Withdraws from kernel submission debate",
        "resolution_date": "2018-09-19",
        "primary_url": "https://lists.openwall.net/linux-kernel/2018/09/19/173",
        "excerpt_post": "withdrawing from this discussion",
        "stakes": "Kernel merge process",
        "notes": "lkml",
    },
]


def pull_oss_exit_leads() -> list[dict]:
    oss = Path(__file__).resolve().parent / "candidates_oss_governance.jsonl"
    if not oss.is_file():
        return []
    keys = ("resign", "fork", "step down", "open letter", "withdraw", "retract", "sabbatical")
    out = []
    for line in oss.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        blob = (row.get("title", "") + row.get("excerpt_post", "")).lower()
        if not any(k in blob for k in keys):
            continue
        row = dict(row)
        row["corpus"] = "exit_documents"
        row["episode_id"] = "exit_" + row["episode_id"].replace("oss_", "")
        out.append(row)
    return out


def main() -> int:
    pool = CANDIDATES + pull_oss_exit_leads()
    verified: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for i, ep in enumerate(pool):
        key = (ep["primary_url"], ep["agent"].lower())
        if key in seen:
            continue
        try:
            page = fetch(ep["primary_url"])
        except Exception as e:
            print(f"FAIL {ep['episode_id']}: {e}", file=sys.stderr)
            continue
        if not verify(ep["excerpt_post"], page):
            print(f"FAIL {ep['episode_id']}: excerpt", file=sys.stderr)
            continue
        ep.setdefault("excerpt_pre", "")
        verified.append(ep)
        seen.add(key)
        print(f"OK  {ep['episode_id']}")
        time.sleep(0.3)
    OUT.write_text(
        "".join(json.dumps(v, ensure_ascii=False) + "\n" for v in verified),
        encoding="utf-8",
    )
    print(f"Wrote {len(verified)} to {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())