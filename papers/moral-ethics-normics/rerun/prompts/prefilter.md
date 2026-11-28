# Prefilter: inclusion screening

You screen archival episodes for a study of **selective normative closure** (Moral M, Ethical E, Normic N satisfaction conditions).

## Hard requirements (all must be true)

1. **named_agent** — Individual or clearly identified role (e.g. dissenting justice) with first-person or attributed speech.
2. **normative_conflict** — Explicit should/ought, rights, fairness, rule, or justice dispute.
3. **resolution_event** — Timestamped closure on at least one dimension (vote, judgment, contract decision, resignation date, settlement).
4. **post_resolution_material** — Same agent's statements or costly actions **after** the resolution event.
5. **primary_url** — Public link to primary source (not Wikipedia alone).
6. **verbatim_excerpt** — At least one ≤120-word quote supporting post-resolution stance.

## Output JSON only

```json
{
  "episode_id": "string",
  "inclusion_score": 0,
  "hard_requirements": {
    "named_agent": false,
    "normative_conflict": false,
    "resolution_event": false,
    "post_resolution_material": false,
    "primary_url": false,
    "verbatim_excerpt": false
  },
  "missing_fields": [],
  "reject_reason": null,
  "brief_notes": "string"
}
```

- **inclusion_score**: 0–10 (7+ recommended for qualification).
- If any hard requirement is false, cap score at 6 unless easily fixable from linked source.