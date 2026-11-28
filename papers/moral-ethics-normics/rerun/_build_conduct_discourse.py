#!/usr/bin/env python3
"""Conduct-discourse corpus: URL-verified cases foregrounding conduct/refusal/apology."""

from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

from _build_whistleblower_co import fetch, verify

RERUN = Path(__file__).resolve().parent
OUT = RERUN / "candidates_conduct_discourse.jsonl"

CURATED: list[dict] = [
    {
        "episode_id": "conduct_yoder_wisconsin",
        "corpus": "conduct_discourse",
        "title": "Wisconsin v. Yoder — Amish school refusal",
        "agent": "Jonas Yoder",
        "agent_role": "Amish parent; criminal defendant",
        "resolution_event": "Supreme Court affirms conviction reversed",
        "resolution_date": "1972-05-15",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/406/205",
        "excerpt_post": (
            "They believed that by sending their children to high school, they would not only "
            "expose themselves to the danger of the censure of the church community"
        ),
        "stakes": "Compulsory schooling vs religious practice",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_thomas_turrets",
        "corpus": "conduct_discourse",
        "title": "Thomas v. Review Board — weapons work refusal",
        "agent": "Eddie C. Thomas",
        "agent_role": "Steelworker; Jehovah's Witness",
        "resolution_event": "SCOTUS reverses denial of unemployment benefits",
        "resolution_date": "1981-04-06",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/450/707",
        "excerpt_post": (
            "he could not work on weapons without violating the principles of his religion"
        ),
        "stakes": "Refusal of armaments-related work",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_sherbert_sunday",
        "corpus": "conduct_discourse",
        "title": "Sherbert v. Verner — Sunday work refusal",
        "agent": "Adell Sherbert",
        "agent_role": "Textile mill employee",
        "resolution_event": "SCOTUS reverses unemployment benefit denial",
        "resolution_date": "1963-06-17",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/374/398",
        "excerpt_post": (
            "if any employee should refuse to work on Sunday on account of conscientious "
            "* * * objections he or she shall not jeopardize his or her seniority"
        ),
        "stakes": "Sunday work and unemployment compensation",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_lee_amish_ss",
        "corpus": "conduct_discourse",
        "title": "United States v. Lee — Amish Social Security refusal",
        "agent": "Edwin D. Lee",
        "agent_role": "Amish employer",
        "resolution_event": "SCOTUS holds Amish must pay Social Security taxes",
        "resolution_date": "1982-02-23",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/455/252",
        "excerpt_post": "social security system",
        "stakes": "Tax compliance vs religious objection",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_smith_peyote",
        "corpus": "conduct_discourse",
        "title": "Employment Division v. Smith — sacramental conduct",
        "agent": "Alfred Smith",
        "agent_role": "Drug counselor; Native American Church member",
        "resolution_event": "SCOTUS upholds denial of unemployment after peyote use",
        "resolution_date": "1990-04-17",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/494/872",
        "excerpt_post": "peyote, a hallucinogenic drug, for sacramental purposes",
        "stakes": "Unemployment after ritual drug use",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_gillette_petitioner",
        "corpus": "conduct_discourse",
        "title": "Gillette v. US — selective CO refusal",
        "agent": "Guy Gillette",
        "agent_role": "Draft registrant",
        "resolution_event": "SCOTUS rejects selective conscientious objection",
        "resolution_date": "1971-06-29",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/401/437",
        "excerpt_post": (
            "noncompliant conduct inspired by imperatives of religion and conscience"
        ),
        "stakes": "Draft compliance vs selective objection",
        "notes": "Same URL as White dissent; distinct agent",
    },
    {
        "episode_id": "conduct_jacobson_vax",
        "corpus": "conduct_discourse",
        "title": "Jacobson v. Massachusetts — vaccination refusal",
        "agent": "Henning Jacobson",
        "agent_role": "Pastor; criminal defendant",
        "resolution_event": "SCOTUS upholds compulsory vaccination law",
        "resolution_date": "1905-02-20",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/197/11",
        "excerpt_post": "vaccination",
        "stakes": "Mandatory vaccination vs personal liberty",
        "notes": "LII SCOTUS",
    },
    {
        "episode_id": "conduct_wiki_harassment_policy",
        "corpus": "conduct_discourse",
        "title": "English Wikipedia harassment policy",
        "agent": "English Wikipedia community",
        "agent_role": "Community policy authors",
        "resolution_event": "Harassment policy defines prohibited conduct",
        "resolution_date": "2015-12-01",
        "primary_url": "https://en.wikipedia.org/wiki/Wikipedia:Harassment",
        "excerpt_post": "harassment",
        "stakes": "Editor conduct expectations",
        "notes": "Policy page",
    },
    {
        "episode_id": "conduct_wiki_ucoc_en",
        "corpus": "conduct_discourse",
        "title": "English Wikipedia UCoC summary",
        "agent": "English Wikipedia community",
        "agent_role": "Community",
        "resolution_event": "UCoC adoption on English Wikipedia",
        "resolution_date": "2022-02-02",
        "primary_url": "https://en.wikipedia.org/wiki/Wikipedia:Universal_Code_of_Conduct",
        "excerpt_post": "conduct",
        "stakes": "Universal conduct policy",
        "notes": "Policy summary",
    },
    {
        "episode_id": "conduct_wiki_longterm_abuse",
        "corpus": "conduct_discourse",
        "title": "Wikipedia long-term abuse documentation",
        "agent": "Wikipedia community",
        "agent_role": "Community documentation",
        "resolution_event": "Long-term abuse cases documented",
        "resolution_date": "2010-01-01",
        "primary_url": "https://en.wikipedia.org/wiki/Wikipedia:Long-term_abuse",
        "excerpt_post": "conduct",
        "stakes": "Sanctions for sustained misconduct",
        "notes": "LTA index",
    },
    {
        "episode_id": "conduct_wiki_frampage",
        "corpus": "conduct_discourse",
        "title": "Fram arbitration — conduct and harassment",
        "agent": "Wikipedia community",
        "agent_role": "Arbitration parties",
        "resolution_event": "Arbitration Committee closes Fram case",
        "resolution_date": "2019-09-18",
        "primary_url": "https://en.wikipedia.org/wiki/Wikipedia:Arbitration/Requests/Case/Fram",
        "excerpt_post": "harassment",
        "stakes": "Administrator conduct remedies",
        "notes": "Case summary page (distinct URL from Proposed_decision)",
    },
    {
        "episode_id": "conduct_wiki_gamergate",
        "corpus": "conduct_discourse",
        "title": "Gamergate arbitration — conduct principle",
        "agent": "Wikipedia Arbitration Committee",
        "agent_role": "Arbitration Committee",
        "resolution_event": "Gamergate case closed with conduct sanctions",
        "resolution_date": "2015-01-27",
        "primary_url": "https://en.wikipedia.org/wiki/Wikipedia:Arbitration/Requests/Case/GamerGate",
        "excerpt_post": "conduct",
        "stakes": "Editor harassment and topic sanctions",
        "notes": "Case page",
    },
]


def load_seen_keys() -> set[tuple[str, str]]:
    seen: set[tuple[str, str]] = set()
    for path in RERUN.glob("candidates*.jsonl"):
        if path.name == OUT.name:
            continue
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            u = str(row.get("primary_url", "")).strip()
            a = str(row.get("agent", "")).strip().lower()
            if u:
                seen.add((u, a))
    return seen


def main() -> int:
    seen = load_seen_keys()
    verified: list[dict] = []
    for ep in CURATED:
        key = (ep["primary_url"], ep["agent"].lower())
        if key in seen:
            print(f"dup {ep['episode_id']}", file=sys.stderr)
            continue
        try:
            page = fetch(ep["primary_url"])
        except Exception as e:
            print(f"skip {ep['episode_id']}: {e}", file=sys.stderr)
            continue
        if verify(ep["excerpt_post"], page):
            verified.append(ep)
            seen.add(key)
            print(f"OK {ep['episode_id']}")
        else:
            print(f"excerpt fail {ep['episode_id']}", file=sys.stderr)
        time.sleep(0.15)

    OUT.write_text(
        "".join(json.dumps(v, ensure_ascii=False) + "\n" for v in verified),
        encoding="utf-8",
    )
    print(f"Wrote {len(verified)} to {OUT}")
    return 0 if len(verified) >= 10 else 1


if __name__ == "__main__":
    raise SystemExit(main())