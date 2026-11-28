# Calibration targets (human judgment)

Use `seeds/calibration.jsonl` to tune `prompts/code_men.md` before bulk coding.

| episode_id | Expected pattern | Notes |
|------------|------------------|-------|
| `calib_dobbs_kagan` | `N/E` | Role obligation confound possible; E persists post institutional closure |
| `calib_miller_prorogue` | `none` | Full satisfaction; no post-resolution persistence |
| `calib_github_ice` | `none` or `not_codable` | Collective agent; no resolution of demand — may code `mixed` |
| `calib_python_peters` | `N/E` | Classic acceptance vs justification split |

Run: `python run_pipeline.py calibrate`

After prompt changes, re-run until high-confidence codings align on Peters and Kagan at minimum.