# Collector charter (sub-agents)

## Mission

Find **public, primary-source** episodes for corpus `{corpus}` meeting norm-sample criteria: normative conflict, **resolution event**, same-agent **post-resolution** speech or costly action.

## Output

Append one JSON object per line to the assigned file. Fields:

```json
{
  "episode_id": "{corpus}_{short_slug}",
  "corpus": "...",
  "title": "...",
  "agent": "...",
  "agent_role": "...",
  "resolution_event": "...",
  "resolution_date": "YYYY-MM-DD",
  "primary_url": "https://...",
  "secondary_url": "",
  "excerpt_pre": "optional, ≤120 words",
  "excerpt_post": "required, ≤120 words, verbatim",
  "stakes": "...",
  "notes": "how verified"
}
```

## Rules

1. **Never invent URLs.** Open the URL; quote must appear in page.
2. English-first sources preferred.
3. Target **≥50 distinct leads** per corpus (duplicates OK for merge dedupe).
4. Diversify: OSS (Python/Debian/Rust/Wikipedia AC), exits (resignations/forks), whistleblower/CO (court/agency testimony).

## Search hints

- **oss_governance**: `discuss.python.org` steering council, Debian general resolution, Wikipedia arbitration committee post-decision statements
- **exit_documents**: resignation letter open source governance, project fork announcement normative
- **whistleblower_co**: whistleblower rejected settlement, conscientious objection public testimony remedy insufficient

## Corpus-specific seeds

See `seeds/{corpus}_seeds.md` in rerun folder when present.