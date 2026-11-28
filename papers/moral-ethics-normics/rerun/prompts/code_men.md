# Code M / E / N and dissociation pattern

## Definitions (stipulative)

| Mode | Satisfied when |
|------|----------------|
| **M** (Moral) | Agent treats own **conduct** as aligned with valued standards (behavior at cost; relief about acting rightly). |
| **E** (Ethical) | Agent treats the normative **question** as adequately **justified** for themselves on that issue (not still seeking adequate argument). |
| **N** (Normic) | Agent treats **shared rules/expectations** as sufficiently settled for coordination (accepts binding outcome as workable institutionally). |

**Active** = that objective still motivationally pursued in the **post-resolution** window.  
**Satisfied** = closure on that objective per row above. Silence ≠ satisfied.

## Directional patterns (multi-label)

For **each** pair below, include it in `patterns` when **both** hold:
- **Satisfied** objective S has `S_sat: true`
- **Unresolved** objective U has `U_active: true` and `U_sat: false`

Pairs: `E/N`, `N/E`, `E/M`, `M/E`, `N/M`, `M/N`.

If **two or more** pairs apply, list **all** of them (e.g. `["N/E", "N/M"]`).

If none apply: use empty `patterns` and set `pattern` to `none`, `mixed`, or `not_codable`.

Legacy field `pattern`: copy the first entry of `patterns`, or `mixed` if len>1, or `none`/`not_codable`.

## Confounds

Tag when plausible: `role_obligation`, `strategic_influence`, `identity_protection`, `material_incentive`, `status_competition`, `retrospective_rationalization`, `none_clear`.

## Evidence tier (1–5)

1 expressed preference → 2 selective dissatisfaction → 3 behavioral persistence → 4 costly rejection → 5 repeated dissociation (same agent elsewhere).

## Output JSON only

```json
{
  "episode_id": "string",
  "M_active": true,
  "M_sat": false,
  "E_active": true,
  "E_sat": false,
  "N_active": true,
  "N_sat": true,
  "patterns": ["N/E", "N/M"],
  "pattern": "N/E",
  "evidence_tier": 3,
  "confounds": ["role_obligation"],
  "confidence": 4,
  "coding_rationale": "≤200 words, cite excerpts"
}
```