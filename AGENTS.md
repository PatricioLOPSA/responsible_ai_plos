# AGENTS.md

## Source of truth

- `spec/spec.md` defines intended behaviour. Follow it.
- Code in `code/` and tests in `tests/` are implementations. They are not the source of truth. If they disagree with the spec, the spec wins, and you should report the disagreement rather than change the spec to match the code.
- If a requirement is unclear, contradictory, or missing, raise it with the user. Do not invent behaviour to fill the gap. Examples of current gaps are the handling of variants that move to another standard chromosome, the unmapped-BED row identifier, and the "largest position per chromosome" definition.

## Working rules

- Prefer minimal changes. Change only what the task requires, and keep unrelated files and formatting untouched.
- Do not commit input or derived data. `OBiWoW-2026-responsible-ai/` is a separate repository and is git-ignored. Derived outputs such as `task3/CAS_GRCh38.tsv.gz` and `task3/CAS_unmapped.bed` are git-ignored; regenerate them with `code/liftover_gwas.sh`. Do not add new generated images or tables to Git unless asked.
- Tests must use fictional fixtures with hand-worked expected values. Do not read the full GWAS or annotation files in tests.
- Do not change files under `OBiWoW-2026-responsible-ai/`.

## Running things

- Run commands from the repository root. `liftover_gwas.sh` and the plotting scripts use root-relative paths.
- Tests: `python3 -m pytest tests`.
- Pipeline: `code/liftover_gwas.sh` (Step 1), then `code/make_miami_grch38.py` (Step 2).
