# Archival dataset pipeline (M/E/N episodes)

Reproducible pipeline for the empirical section of [moral-ethics-normics.tex](../moral-ethics-normics.tex).

## Setup

```bash
python3 -m venv .venv && .venv/bin/pip install openai python-dotenv pyyaml
# OPENAI_API_KEY in repo-root .env
```

## Commands

```bash
cd papers/moral-ethics-normics/rerun
.venv/bin/python _build_whistleblower_co.py  # optional: refresh DOL corpus
.venv/bin/python _build_exit_candidates.py
.venv/bin/python run_pipeline.py merge-candidates
python run_pipeline.py prefilter
python run_pipeline.py code
python run_pipeline.py adversarial
python aggregate.py
```

## Artifacts

| File | Stage |
|------|-------|
| `candidates_*.jsonl` | Collection |
| `candidates.jsonl` | Merged |
| `qualified.jsonl` | Prefilter |
| `coded_episodes.jsonl` | Coding |
| `coding_audit.jsonl` | Adversarial |
| `cache/*.json` | LLM audit trail |