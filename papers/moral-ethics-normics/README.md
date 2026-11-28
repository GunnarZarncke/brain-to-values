# Moral, ethics, and normics (M/E/N) — paper and dataset

Part of the [brain-to-values](../../) research program (see [papers/README.md](../README.md)).

LaTeX: [moral-ethics-normics.tex](moral-ethics-normics.tex) · PDF: [moral-ethics-normics.pdf](moral-ethics-normics.pdf) · Build: `./build.sh`

## Archival dataset

Episode-level records for the empirical section of the paper.

## Contents

| Path | Description |
|------|-------------|
| [rerun/cases.csv](rerun/cases.csv) | Accepted episodes (147): corpora, M/E/N flags, multi-label `patterns`, URLs |
| [rerun/coded_episodes.jsonl](rerun/coded_episodes.jsonl) | Full coding records and prefilter metadata |
| [rerun/coding_audit.jsonl](rerun/coding_audit.jsonl) | Adversarial re-review log |
| [rerun/criteria.yaml](rerun/criteria.yaml) | Inclusion thresholds and model choices |
| [rerun/prompts/](rerun/prompts/) | Prefilter, coding, adversarial prompts |
| [rerun/run_pipeline.py](rerun/run_pipeline.py) | Merge → prefilter → code → adversarial → pattern derivation |
| [rerun/aggregate.py](rerun/aggregate.py) | Summary tables and `archival-rerun-report.md` |

Corpora (`candidates_*.jsonl` in `rerun/`) are built with URL-verified collector scripts documented in that directory.

## Rebuild (optional)

Requires `OPENAI_API_KEY` in the repository root `.env` and a venv under `rerun/.venv` (`openai`, `python-dotenv`, `pyyaml`). See [rerun/README.md](rerun/README.md) for command sequence and LLM response cache under `rerun/cache/`.

## Citation

Cite this folder (this README) as the dataset reference for the archival sample described in the paper appendix.