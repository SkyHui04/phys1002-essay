# Regression anchor

Frozen copies of the outputs used to prove that a code change did not alter any
number. They were the contents of `temp/backup/`, which is not a durable
location; they are moved here so the check survives the rest of the project.

| file | produced by | lives in |
|---|---|---|
| `pit_summary.csv` | `coding/gate2/pit_test.py` | `results/gate2/` |
| `pit_robustness.csv` | `coding/gate2/pit_test.py` | `results/gate2/` |
| `pit_weidner2013.csv` | `coding/gate2/pit_test.py` | `results/gate2/` |
| `selection_trends.csv` | `coding/gate3/gate3_diagnostics.py` | `results/gate3/` |
| `selection_evidence_threshold.csv` | `coding/gate3/gate3_evidence_threshold.py` | `results/gate3/` |

**`results/` itself is canonical.** This folder is a snapshot, not an output
directory: nothing here is read by the code. Use it only to diff against when
refactoring, and refresh it deliberately when the analysis is intentionally
changed.

## Verify

After a refactor, regenerate the outputs and compare:

```bash
.venv/bin/python coding/gate2/pit_test.py
.venv/bin/python coding/gate3/gate3_diagnostics.py
.venv/bin/python coding/gate3/gate3_evidence_threshold.py

for f in pit_summary pit_robustness pit_weidner2013 selection_trends \
         selection_evidence_threshold; do
  case $f in
    pit_*) dir=gate2 ;;
    *)     dir=gate3 ;;
  esac
  cmp -s "results/$dir/$f.csv" "results/regression_anchor/$f.csv" \
    && echo "$f ok" || echo "$f CHANGED"
done
```

The hashes in `SHA256SUMS` are a second, independent check
(`cd results/regression_anchor && shasum -a 256 -c SHA256SUMS`).

## Provenance

- Created 2026-11-20, after the `coding/` reorganisation by gate.
- Contents verified byte-identical to `results/` at creation time.
- `selection_trends.csv` and `selection_evidence_threshold.csv` additionally
  verified byte-identical across the move, from copies taken immediately before
  the files were relocated.
