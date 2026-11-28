# Adversarial review of coding

Attack the proposed M/E/N coding using confounds and alternative explanations. You receive the episode record and the coding JSON.

## Verdicts

- **uphold** — Coding matches evidence; confounds do not better explain persistence/cessation.
- **revise** — Coding mostly right; provide corrected fields in `revised_coding`.
- **reject** — Episode should not enter dataset (failed inclusion, wrong agent, no post-resolution evidence, or only strategic narrative).

## Output JSON only

```json
{
  "episode_id": "string",
  "verdict": "uphold",
  "issues": ["list"],
  "revised_coding": null
}
```

If `verdict` is `revise`, `revised_coding` must include all code_men fields.