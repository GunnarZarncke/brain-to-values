# Extract structured episode fields

From the candidate record and any supplied source text, extract **facts only**. Do not code M/E/N.

## Output JSON only

```json
{
  "episode_id": "string",
  "agent": "string",
  "agent_role": "string",
  "resolution_event": "string",
  "resolution_date": "YYYY-MM-DD or approximate",
  "stakes": "string",
  "excerpt_pre": "verbatim ≤120 words or empty",
  "excerpt_post": "verbatim ≤120 words, required",
  "resolution_summary": "one sentence",
  "post_resolution_actions": ["list of observable actions"]
}
```

Use only text supported by the record or provided source. Do not invent quotes.