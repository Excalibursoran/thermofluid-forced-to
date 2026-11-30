# Version history

This repository publishes two tagged states on `main`: `v1.8.0-dev-backoff` (the frozen thesis v2.9 baseline) and `v1.8.1-dev-review` (the post-submission code-review patch that does not change any stored thesis results). The earlier frozen copies were working snapshots of the same project; they are recorded here for provenance, but they are not published as separate tags. Their file sets are subsets of this tree (checked file by file on 2026-11-04), and their large binary results (about 2.6 GB) are not in git.

| # | Frozen copy | `VERSION` bytes | Files | Freeze manifests in that copy's `docs/` |
|---|---|---|---:|---|
| 1 | `thermofluid-forced-v1.1.0-codex` | `1.4.1-dev` + LF (10 B) | 525 | none (earliest snapshot; `results/manifest.csv` only) |
| 2 | `thermofluid-forced-v1.1.0-noml` | `1.4.1-dev` + LF (10 B) | 447 | `MANIFEST_from_Codex_2026-09-19.sha256` |
| 3 | `thermofluid-forced-v1.5.0-ml` | `1.5.0-dev-ml` + LF (13 B) | 602 | the 09-19 manifest, plus `MANIFEST_freeze_source_2026-09-20.sha256` |
| 4 | `thermofluid-forced-v1.6.0-ns` | `1.6.0-dev-ns` + LF (13 B) | 643 | the above, plus `MANIFEST_freeze_ml_2026-10-08.sha256` |
| 5 | `thermofluid-forced-v1.7.0-r3` | `1.7.0-dev-r3` + LF (13 B) | 2,083 | the above, plus `MANIFEST_freeze_ns_2026-10-10.sha256` and `MANIFEST_freeze_r3_2026-10-17.sha256` |
| 6 | `thermofluid-forced-v1.8.0-backoff` | `1.8.0-dev-backoff` (17 B, no trailing newline) | 2,189 | all five manifests above |
| 7 | `thermofluid-forced-v1.8.1-review` | `1.8.1-dev-review` (16 B, no trailing newline) | 2,192 | all five manifests above (code-review patch on top of #6; adds `testThermalConsistency`) |

Notes:

- Copies 1 and 2 both carry `VERSION` `1.4.1-dev`; copy 1 is the earlier Codex
  snapshot (it has `findings.md`, `progress.md`, `task_plan.md` and
  `run_minimal.m` at its root, and no `ml/` directory). It is the reason the tag
  is named after the `VERSION` string and the copy, not after the directory name.
- The published tree differs from copies 1–5 in 9 source files (`skipRun.m`,
  `runAllTests.m`, `crispSolve.m`, `physThermofluid.m`, `fullOrderRun.m` across
  the copies). Each difference extends the earlier version; no earlier call
  signature or field was removed.
- `docs/credibility/P6_preregistration_2026-10-08.md` is the P6 section of copy
  1's `docs/preregistration.md` (lines 548–651) behind an 8-line header. Its
  body is line-for-line identical to the source, with line endings normalised to
  LF; the header is 402 B, so the file is 16,703 B and hashes to the value
  recorded in the scrub manifest.
- The five freeze manifests above were computed against the original frozen
  trees, before the scrubbing and GBK-to-UTF-8 conversion applied to this
  repository. They are kept as evidence of each snapshot, not as checksums of
  this tree. Integrity of this repository is recorded in
  `docs/MANIFEST_repo_v1.8.0.sha256` (at tag `v1.8.0-dev-backoff`) and
  `docs/MANIFEST_repo_v1.8.1.sha256` (at tag `v1.8.1-dev-review`).
