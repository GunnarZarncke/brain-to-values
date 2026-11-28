#!/usr/bin/env python3
"""LLM-suggested episodes with URL+excerpt verification (reduces hallucination)."""

from __future__ import annotations

import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import yaml

RERUN_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(RERUN_DIR))
from run_pipeline import get_client, jsonl_read, jsonl_write  # noqa: E402

from openai import OpenAI

QUERIES = {
    "oss_governance": [
        "Python discuss.python.org steering council decision developer dissent after vote",
        "Debian developer blog disagreement after general resolution result",
        "Rust RFC decision controversy contributor statement after merge",
        "Wikipedia arbitration committee party statement after case closed",
        "Open source fork announcement after license change Elasticsearch OpenSearch",
        "HashiCorp BSL fork community statement after license",
        "Node.js io.js fork governance dispute resolution",
        "FreeBSD core team dispute public statement",
        "Mozilla governance controversy resignation statement",
        "Kubernetes steering committee dispute public comment",
    ],
    "exit_documents": [
        "open source maintainer resignation letter governance disagreement github",
        "CEO resignation letter ethical disagreement primary text",
        "academic department chair resignation protest letter pdf",
        "nonprofit board member resignation statement injustice",
        "journal editor resignation ethical grounds letter",
        "church leader resignation conscience letter",
        "government official resignation moral grounds statement",
        "tech employee resignation public blog post values",
        "scientific journal editorial board mass resignation",
        "union leader resignation statement compromise rejected",
    ],
    "whistleblower_co": [
        "whistleblower rejected SEC award statement Financial Times",
        "conscientious objector military court transcript remedy insufficient",
        "FDA whistleblower testimony settlement rejected",
        "Edward Snowden interview continued advocacy after charges",
        "Franz Gayl whistleblower remedy statement",
        "religious conscientious objection Supreme Court after ruling dissent",
        "prison whistleblower retaliation statement after investigation",
        "IRS whistleblower rejected offer interview",
        "NHS whistleblower settlement rejected statement",
        "corporate whistleblower continued campaign after financial settlement",
    ],
}

PROMPT = """You are a research assistant. For the topic below, return a JSON array of up to 3 episodes.
Each episode MUST be real with a working public primary URL (not Wikipedia summary only).
Fields: title, agent, agent_role, resolution_event, resolution_date (ISO), primary_url,
excerpt_post (verbatim substring from source, <=120 words), stakes, corpus.

Topic ({corpus}): {query}

Return {{"episodes": [...]}} only. If unsure, return fewer episodes rather than inventing."""


def fetch(url: str, timeout: int = 25) -> str:
    req = urllib.request.Request(
        url, headers={"User-Agent": "normics-rerun/1.0"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def normalize(s: str) -> str:
    s = s.lower()
    s = re.sub(r"\s+", " ", s)
    return s.strip()


def verify_excerpt(text: str, excerpt: str) -> bool:
    if not excerpt or len(excerpt) < 20:
        return False
    core = normalize(excerpt)[:80]
    return core in normalize(text[:500_000])


def slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.lower())[:40].strip("_")


def discover_corpus(client: OpenAI, corpus: str, model: str = "gpt-4o-mini") -> list[dict]:
    found: list[dict] = []
    for q in QUERIES[corpus]:
        print(f"discover {corpus}: {q[:60]}...")
        resp = client.chat.completions.create(
            model=model,
            messages=[{"role": "user", "content": PROMPT.format(corpus=corpus, query=q)}],
            response_format={"type": "json_object"},
            temperature=0.3,
        )
        data = json.loads(resp.choices[0].message.content or "{}")
        for ep in data.get("episodes") or []:
            url = ep.get("primary_url", "")
            excerpt = ep.get("excerpt_post", "")
            if not url.startswith("http"):
                continue
            try:
                time.sleep(0.8)
                body = fetch(url)
            except (urllib.error.URLError, TimeoutError, ValueError) as e:
                print(f"  skip {url}: {e}")
                continue
            if not verify_excerpt(body, excerpt):
                print(f"  excerpt not verified: {url}")
                continue
            row = {
                "episode_id": f"{corpus}_{slug(ep.get('title', 'ep'))}",
                "corpus": corpus,
                "title": ep.get("title", ""),
                "agent": ep.get("agent", ""),
                "agent_role": ep.get("agent_role", ""),
                "resolution_event": ep.get("resolution_event", ""),
                "resolution_date": ep.get("resolution_date", ""),
                "primary_url": url,
                "excerpt_post": excerpt,
                "stakes": ep.get("stakes", ""),
                "notes": f"discover_and_verify query={q[:80]}",
            }
            found.append(row)
            print(f"  + {row['episode_id']}")
    return found


def main() -> None:
    client = get_client()
    for corpus in QUERIES:
        out_path = RERUN_DIR / f"candidates_{corpus}.jsonl"
        existing = jsonl_read(out_path)
        urls = {r.get("primary_url") for r in existing}
        new = discover_corpus(client, corpus)
        for row in new:
            if row["primary_url"] not in urls:
                existing.append(row)
                urls.add(row["primary_url"])
        jsonl_write(out_path, existing)
        print(f"{corpus}: {len(existing)} total candidates")


if __name__ == "__main__":
    main()