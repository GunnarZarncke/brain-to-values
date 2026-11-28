#!/usr/bin/env python3
"""Build whistleblower_co candidate JSONL; verify excerpts appear on primary_url."""

from __future__ import annotations

import html
import json
import re
import sys
import urllib.request
from datetime import datetime
from pathlib import Path

OUT = Path(__file__).resolve().parent / "candidates_whistleblower_co.jsonl"
DOL = "https://www.oalj.dol.gov"
LIST_PAGES = [
    f"{DOL}/PUBLIC/WHISTLEBLOWER/REFERENCES/CASELISTS/ERALIST1.HTM",
    f"{DOL}/PUBLIC/WHISTLEBLOWER/REFERENCES/CASELISTS/STALIST1.HTM",
    f"{DOL}/PUBLIC/WHISTLEBLOWER/REFERENCES/CASELISTS/SOXLIST1.HTM",
    f"{DOL}/PUBLIC/WHISTLEBLOWER/REFERENCES/CASELISTS/COURTEMPL.HTM",
]

CURATED: list[dict] = [
    {
        "episode_id": "whistleblower_co_macktal_settlement",
        "corpus": "whistleblower_co",
        "title": "Macktal v. Brown & Root — settlement disapproval",
        "agent": "Joseph J. Macktal Jr.",
        "agent_role": "Nuclear safety whistleblower (ERA complainant)",
        "resolution_event": "Secretary of Labor disapproved ERA settlement restricting whistleblower testimony",
        "resolution_date": "1993-10-13",
        "primary_url": f"{DOL}/PUBLIC/WHISTLEBLOWER/DECISIONS/ARB_DECISIONS/ERA/86ERA23F.HTM",
        "secondary_url": f"{DOL}/PUBLIC/WHISTLEBLOWER/DECISIONS/COURT_DECISIONS/01_60195.HTM",
        "excerpt_pre": "",
        "excerpt_post": (
            "Approval of the settlement also would be \"tantamount to judicial approval\" "
            "of Respondent's action in entering into an \"illegal settlement\" and "
            "\"reaping the benefits thereof.\""
        ),
        "stakes": "Nuclear safety reporting; ERA whistleblower channels",
        "notes": "Complainant brief quoted in Secretary order; URL verified",
    },
    {
        "episode_id": "whistleblower_co_macktal_fifth_circuit",
        "corpus": "whistleblower_co",
        "title": "Macktal v. Secretary of Labor — Fifth Circuit",
        "agent": "Joseph J. Macktal Jr.",
        "agent_role": "ERA whistleblower appellant",
        "resolution_event": "Fifth Circuit vacated partial approval of whistleblower gag settlement",
        "resolution_date": "1991-04-08",
        "primary_url": f"{DOL}/PUBLIC/WHISTLEBLOWER/DECISIONS/COURT_DECISIONS/01_60195.HTM",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": "we vacated the order and remanded it to the Secretary.",
        "stakes": "Public-policy limits on whistleblower gag settlements",
        "notes": "DOL-hosted Fifth Circuit opinion",
    },
    {
        "episode_id": "whistleblower_co_welsh_scotus",
        "corpus": "whistleblower_co",
        "title": "Welsh v. United States — conscientious objector",
        "agent": "Elliott Ashton Welsh II",
        "agent_role": "Draft registrant; conscientious objector applicant",
        "resolution_event": "Supreme Court reverses conviction; extends CO exemption beyond theistic belief",
        "resolution_date": "1970-06-15",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/398/333",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": (
            "I cannot, therefore, conscientiously comply with the Government's insistence "
            "that I assume duties which I feel are immoral and totally repugnant."
        ),
        "stakes": "Draft refusal; Selective Service CO classification",
        "notes": "LII hosts official SCOTUS text; Welsh application quoted",
    },
    {
        "episode_id": "whistleblower_co_seeger_scotus",
        "corpus": "whistleblower_co",
        "title": "United States v. Seeger — conscientious objector",
        "agent": "Daniel Andrew Seeger",
        "agent_role": "Draft registrant; conscientious objector",
        "resolution_event": "Supreme Court reverses conviction; broadens 'religious belief' for CO",
        "resolution_date": "1965-03-08",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/380/163",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": (
            "Their task is to decide whether the beliefs professed by a registrant are "
            "sincerely held and whether they are, in his own scheme of things, religious."
        ),
        "stakes": "Vietnam-era draft; statutory CO definition",
        "notes": "LII SCOTUS opinion; Court states test applied to Seeger",
    },
    {
        "episode_id": "whistleblower_co_gillette_white_dissent",
        "corpus": "whistleblower_co",
        "title": "Gillette v. United States — selective CO dissent",
        "agent": "Byron R. White",
        "agent_role": "Associate Justice, dissenting",
        "resolution_event": "Court rejects selective-objection CO claims; White dissents",
        "resolution_date": "1971-06-29",
        "primary_url": "https://www.law.cornell.edu/supremecourt/text/401/437",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": (
            "construing § 6(j) to include Welsh exempts from the draft a class of "
            "persons to whom Congress has expressly denied an exemption."
        ),
        "stakes": "Selective vs. universal conscientious objection",
        "notes": "LII SCOTUS; dissent on CO statutory construction",
    },
    {
        "episode_id": "whistleblower_co_lenox_cma",
        "corpus": "whistleblower_co",
        "title": "United States v. Lenox — in-service CO denied",
        "agent": "Howard J. Lenox",
        "agent_role": "U.S. Army soldier; conscientious objector applicant",
        "resolution_event": "Court of Military Appeals affirms court-martial after CO discharge denied",
        "resolution_date": "1972-04-21",
        "primary_url": "https://www.courtlistener.com/opinion/8597593/united-states-v-lenox/",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": (
            "Thus, I cannot in conscience commit myself to obeying all 'lawful' orders "
            "within a system that uses the impersonal destruction of people as a method "
            "of obtaining its objectives."
        ),
        "stakes": "Vietnam deployment; AR 635-20 CO application",
        "notes": "CourtListener opinion quotes Lenox CO application",
    },
    {
        "episode_id": "whistleblower_co_bright_house_2020",
        "corpus": "whistleblower_co",
        "title": "Rick Bright — COVID scientific integrity hearing",
        "agent": "Rick A. Bright",
        "agent_role": "BARDA director; HHS whistleblower",
        "resolution_event": "Removed from BARDA role; testifies post-reassignment",
        "resolution_date": "2020-05-14",
        "primary_url": "https://www.govinfo.gov/content/pkg/CHRG-116hhrg53689/html/CHRG-116hhrg53689.htm",
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": (
            "First and foremost, we need to be truthful with the American people. "
            "Americans deserve the truth. The truth must be based on science."
        ),
        "stakes": "Pandemic response; federal whistleblower retaliation",
        "notes": "Govinfo House hearing transcript; post-removal testimony",
    },
]


def fetch(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "agency-detect-collector/1.0"})
    with urllib.request.urlopen(req, timeout=90) as resp:
        return resp.read().decode("utf-8", errors="replace")


def norm_text(raw: str) -> str:
    raw = re.sub(r"<script[^>]*>.*?</script>", " ", raw, flags=re.I | re.S)
    raw = re.sub(r"<style[^>]*>.*?</style>", " ", raw, flags=re.I | re.S)
    raw = re.sub(r"<[^>]+>", " ", raw)
    raw = html.unescape(raw)
    raw = raw.replace("\u201c", '"').replace("\u201d", '"').replace("\u2019", "'")
    return re.sub(r"\s+", " ", raw).strip()


def verify(excerpt: str, page: str) -> bool:
    ex = norm_text(excerpt) if "<" in excerpt else re.sub(r"\s+", " ", excerpt.strip())
    ex = ex.replace("\u201c", '"').replace("\u201d", '"')
    text = norm_text(page)
    if ex in text:
        return True
    return ex.lower() in text.lower()


def scrape_dol_urls() -> list[str]:
    urls: list[str] = []
    for list_url in LIST_PAGES:
        try:
            page = fetch(list_url)
        except Exception:
            continue
        for m in re.findall(r'href="(/PUBLIC/WHISTLEBLOWER/DECISIONS/[^"]+\.HTM)"', page, re.I):
            if "CASELISTS" in m or "REFERENCES" in m:
                continue
            urls.append(DOL + m)
    return sorted(set(urls))


def parse_agent(text: str) -> str | None:
    m = re.search(
        r"IN THE MATTER OF\s+(.+?),\s*COMPLAINANT",
        text,
        re.I,
    )
    if not m:
        return None
    name = m.group(1).strip()
    name = re.split(r"\s+v\.|\s+VS\.|\s+Respondent", name, maxsplit=1, flags=re.I)[0]
    name = re.sub(r"\s+", " ", name).strip(" ,")
    if len(name) > 70 or "RECOMMENDED" in name.upper():
        return None
    if name.isupper():
        return name.title()
    return name


def parse_date(text: str) -> str:
    m = re.search(r"DATE:\s*([A-Za-z]+ \d{1,2}, \d{4})", text)
    if not m:
        return "1970-01-01"
    try:
        return datetime.strptime(m.group(1), "%B %d, %Y").strftime("%Y-%m-%d")
    except ValueError:
        return "1970-01-01"


def pick_excerpt(text: str) -> str | None:
    prefs: list[str] = []
    for m in re.finditer(
        r"Complainant(?:'s)?(?: argues| contends| asserts| states| maintains)[^.]{10,400}\.",
        text,
        re.I,
    ):
        s = re.sub(r"\s+", " ", m.group(0).strip())
        prefs.append(s)
    for m in re.finditer(
        r"Complainant[^.]{0,40}repudi[^.]{5,200}\.",
        text,
        re.I,
    ):
        prefs.append(re.sub(r"\s+", " ", m.group(0).strip()))
    if not prefs:
        return None
    prefs.sort(key=len, reverse=True)
    post = prefs[0]
    words = post.split()
    if len(words) > 120:
        post = " ".join(words[:120])
    return post


def dol_episode(page: str, url: str) -> dict | None:
    text = norm_text(page)
    agent = parse_agent(text)
    if not agent or len(agent) < 3:
        return None
    excerpt_post = pick_excerpt(text)
    if not excerpt_post:
        return None
    title_m = re.search(r"<title>([^<]+)</title>", page, re.I)
    title = html.unescape(title_m.group(1).strip()) if title_m else agent
    case_m = re.search(r"CASE NO\.\s*([\d\w\-]+)", text, re.I)
    cn = case_m.group(1) if case_m else "dol"
    slug = re.sub(r"[^a-z0-9]+", "_", cn.lower())
    return {
        "episode_id": f"whistleblower_co_dol_{slug}",
        "corpus": "whistleblower_co",
        "title": title,
        "agent": agent,
        "agent_role": "Whistleblower complainant (DOL administrative proceeding)",
        "resolution_event": f"DOL whistleblower administrative decision ({cn})",
        "resolution_date": parse_date(text),
        "primary_url": url,
        "secondary_url": "",
        "excerpt_pre": "",
        "excerpt_post": excerpt_post,
        "stakes": "Protected whistleblowing; retaliation remedy",
        "notes": "DOL OALJ decision; Complainant voice or quoted argument verified on page",
    }


def main() -> None:
    rows: list[dict] = []
    seen_url: set[str] = set()
    seen_agent: set[str] = set()

    for ep in CURATED:
        try:
            page = fetch(ep["primary_url"])
        except Exception as e:
            print(f"curated skip {ep['episode_id']}: {e}", file=sys.stderr)
            continue
        if not verify(ep["excerpt_post"], page):
            print(f"curated fail verify {ep['episode_id']}", file=sys.stderr)
            continue
        rows.append(ep)
        seen_url.add(ep["primary_url"])
        seen_agent.add(ep["agent"].lower())

    for url in scrape_dol_urls():
        if len(rows) >= 55:
            break
        if url in seen_url:
            continue
        try:
            page = fetch(url)
        except Exception:
            continue
        if len(page) < 800:
            continue
        ep = dol_episode(page, url)
        if not ep:
            continue
        if ep["agent"].lower() in seen_agent:
            continue
        if not verify(ep["excerpt_post"], page):
            continue
        rows.append(ep)
        seen_url.add(url)
        seen_agent.add(ep["agent"].lower())

    by_id: dict[str, dict] = {}
    for r in rows:
        by_id[r["episode_id"]] = r
    rows = list(by_id.values())

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        for row in rows:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")
    print(f"Wrote {len(rows)} verified leads to {OUT}")


if __name__ == "__main__":
    main()