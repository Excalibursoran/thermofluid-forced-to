# Machine Learning in Topology Optimisation for Forced-Convection Cooling: A Full-Cost Comparison with Conventional Methods

[中文说明 (Chinese Overview)](README.zh-CN.md)

Code, registered protocols and text results for the thesis experiments. The short version: a
mechanistic negative result about *when* machine learning pays off in topology optimisation, not a
success story.

## Three-pillar navigation

| Pillar | What is inside | Entry point |
|---|---|---|
| **1. Solver & exact adjoint** | MATLAB coupled Stokes–Brinkman & convection–diffusion FEM, exact discrete adjoints, Navier–Stokes–Brinkman extension, self-written MMA | [`src/physics/README.md`](src/physics/README.md) |
| **2. ML surrogates & bridge** | In-loop conditional U-Net, NS InitCNN, R3 layout prediction (POD+GP vs 8-fold U-Net), `pyenv` PyTorch CPU bridge | [`ml/README.md`](ml/README.md) |
| **3. Full-cost audit & tests** | Equivalent-solve & paired wall-clock accounting ($N^*$), skip-step scheduling, 14-test verification suite, pre-registration logs | [`src/loop/README.md`](src/loop/README.md) |

## Architecture & full-cost workflow

```mermaid
flowchart LR
    subgraph P1["1. Physics & Optimisation Core (src/physics · src/opt · src/loop)"]
        D["Design field ρ (filter + projection)"] --> E{"Full solve or skip step?"}
        E -- "fullOrderRun / true step" --> FEM["evalDesign.m\nStokes-Brinkman + Thermal FEM\nExact discrete adjoint"]
        FEM --> MMA["mmaStep.m\nSvanberg MMA update"]
    end

    subgraph P2["2. ML Surrogates & Warm-Start (ml/ · src/r3)"]
        E -- "skipRun (skip step)" --> INLOOP["evalPredicted.m + bridge.py\nConditional U-Net via pyenv CPU"]
        INLOOP -->|"Stale Δp prediction\n(0.5–1.8% vs 0.1% tol)\nbuys constraint violation"| MMA
        R3["Outside-the-loop R3\nPOD+GP / 64-design DB vs 8-fold U-Net"] -->|"Warm start ρ₀\n(223 to 52.5 vs 44 solves)"| D
    end

    subgraph P3["3. Full-Cost Audit & Verification (src/loop · src/tests · docs/)"]
        MMA --> CRISP["crispReanalysis.m + Fluent check\n-28.3% vs straight, -12.5% vs hand-drawn"]
        INLOOP -. "N / B / B' protocols:\n0/4, 0/48, 0/12 converge" .-> AUDIT
        R3 --> AUDIT["Full-cost break-even N*\nIn-loop: never breaks even\nR3 CNN vs DB: 2,300–22,000 queries"]
        CRISP --> AUDIT
        AUDIT --> VER["docs/preregistration.md\n14-test runAllTests (R2024b)"]
    end
```

## What this is

A full-cost evaluation (under registered protocols in `docs/preregistration.md`) of **when machine learning pays off** in topology
optimisation, carried out on one problem: two-dimensional, constant-property forced-convection
cooling of a heated block under a volume limit and a pressure-drop budget. The objective is the mean
temperature rise over the heat-source region; the state is Stokes–Brinkman flow (solid modelled as a
highly resistive fluid) with a conserved-form convection–diffusion equation, one-way coupled; the
design is a filtered and projected density field optimised by MMA.

The three uses of ML that the thesis examines are: (i) accelerating the optimisation loop with a
learned surrogate, (ii) obtaining more feasible designs, and (iii) predicting the layout of an
optimised design from earlier designs, across design conditions. The main result is a **mechanistic
negative result**, not a success story: inside the loop no surrogate paid for itself once the
comparator was strong and the cost of data and training was counted; outside the loop a non-ML
database of optimised designs was cheaper than the network, although the network improved the first
design.

**Scope and what is not claimed.** The model is constant-property, steady, two-dimensional
Stokes–Brinkman flow with a conserved energy equation; SUPG is switched off, and the project contains
no Navier–Stokes, buoyancy or variable-property solver. Nothing here is a claim of mathematical
global optimality, nor of validity at untested source positions, parameters or real flow physics.

## Headline results

| Question | Result | Where the number comes from |
|---|---|---|
| Baseline (full-order, four starts) | All four converge in **174–375** full solves to almost the same channel: **12.5 %** below the best registered hand-drawn channel and **28.3 %** below a straight channel (both reproduced in Fluent) | `docs/baseline_P3.md`; `docs/cost_P4.md` §1 (240 / 375 / 174 / 316) |
| Six cheap skip-step variants | **0/4** starts converge within the 600-step cap (C1–C3 never hold jointly on real steps); the same verdict held when the registered stopping thresholds were relaxed | `docs/cost_P4.md` §1, §6 (H1) |
| Experiment B / B′ (constraint margin on skipped steps) | B: **0/48** runs converge (24 network + 24 hold control, six margins × four starts); B′: network **0/12** while its fair full-order control converges **12/12** | `docs/backoff_B.md` §4–§6 |
| Layout prediction (outside the loop) | A 64-design non-ML database cuts median solves **223 → 52.5**; the CNN warm start needs **44** solves (registered gate 47.25) and improves **13/16** conditions to **0.078 %** from the optimised design — but training costs ≈12× the data and breaks even only after **2 300–22 000** queries against the database, while the study reports totals for 10–200 design conditions | `docs/r3_layout_prediction.md` |

Two numbers that decide the interpretation:

- The pressure-drop value is the binding error, not the gradient: holding the last value is off by a
  median **19.8 %** on skipped steps against a **0.1 %** feasibility tolerance; the learned surrogate
  is off by **0.5–1.8 %** on its own path, 5–18× the tolerance (`docs/cost_P4.md` §7).
- For contrast, an ideal initial guess that recovers 90 % of the change between steps still saves only
  **+1.2 %** of summed step time after inference — an upper bound on what any in-loop predictor could
  buy (recorded value, thesis Ch. 5).

`0/48` is 24 network runs plus 24 hold-control runs, not 48 different methods.

![Channel temperature fields and ANSYS Fluent comparison](docs/figures/thermofluid_channels.png)
*Figure 1. Channel topologies, temperature-rise fields, and ANSYS Fluent conjugate heat transfer check (`S1` straight, `S2` best hand-drawn, `I1` optimised).*

![Cross-condition layout prediction learning curves and break-even cost](docs/figures/thermofluid_learning_cost.png)
*Figure 2. R3 warm-start learning curves (`a` solves to convergence, `b` gap after repair) and full-cost break-even comparison `N*` (`c`) across `Q = 10–200` new design conditions.*

## Why they fail

Three mechanisms, each measured rather than argued:

- **The constraint value, not its gradient, is what goes stale.** Holding the pressure-drop value from
  the last real solve is off by a median 19.8 % on skipped steps, against a 0.1 % feasibility
  tolerance, so real steps keep overshooting; the learned surrogate repeats the failure at 0.5–1.8 %
  on its own trajectory.
- **MMA prices both constraints together.** A mispredicted pressure drop lets the subproblem buy
  volume violation even though the volume constraint is computed exactly — up to 43 % overshoot on
  real steps in the hold variant. An exact constraint does not protect itself from an inexact one.
- **A margin hides the error instead of removing it.** Tightening the bound on skipped steps restores
  feasibility but not convergence: the optimiser alternates between the tightened problem and the
  original one, which have no common stationary point (ε_KKT stays 0.3–0.75 in Experiment B and
  0.10–0.44 in B′). Tightening everywhere instead turns the violation into a falsely active
  constraint.

## Method

- **Pre-registration.** Every criterion is written into `docs/preregistration.md` before the run,
  append-only and time-stamped; failed checks are kept, and a criterion that fails is not re-run with
  a lower threshold.
- **Freeze and hash.** Each stage is copied from the previous one, hashed file by file and frozen;
  the manifests are in `docs/MANIFEST_*.sha256`.
- **Bitwise reproduction checks.** Each experiment has registered checks that replay a stored result
  before the experiment starts (for example K-B1 for Experiment B, K-B′1 for B′). A run that fails its
  check is not used.
- **Cost counted in true solves.** Cost is `nTrue + r · nSkip` with `r = 0.335` at the 96×48 mesh and
  `0.209` at 192×96, where one true solve is one full flow, temperature and adjoint solve. Quality is
  judged on crisp (thresholded, manufacturable) geometries.
- **Wall-clock only in paired runs.** The machine throttles after about ten minutes of full load and
  back-to-back runs of the same deterministic job differ by up to 30 %, so wall-clock claims are made
  only from adjacent, alternating, paired runs on an idle machine.

## Repository layout

This repository contains two tagged releases on `main`:

1. **`v1.8.0-dev-backoff`** — the frozen baseline cited by the submitted thesis (2026-11-06; commit 1, scrubbed for release with root `LICENSE` and `CITATION.cff`). The six earlier working snapshots described in the thesis are recorded in `docs/HISTORY.md` rather than separate tags.
2. **`v1.8.1-dev-review`** (`main` HEAD) — a post-submission code-review patch that **does not change any stored thesis results**, adding `testThermalConsistency` (14/14 tests in MATLAB R2024b), tightening `skipRun` fixed-budget polishing in Experiment B′ to use `(1 − m) · dpMax`, asserting `FE.stabMode == 'const'` in `physStokes`, passing `S.rhoF` to `nsCellRe` in `nsThermo`, and documenting SUPG source-term and outlet end-node behaviour.

The five `.sha256` manifests of the frozen trees (`docs/MANIFEST_freeze_*.sha256`,
`docs/MANIFEST_from_Codex_2026-09-19.sha256`) are kept as records of those frozen trees; they do not
verify files in this repository. The published trees are verified by
`docs/MANIFEST_repo_v1.8.0.sha256` (at `v1.8.0-dev-backoff`) and `docs/MANIFEST_repo_v1.8.1.sha256` (at `v1.8.1-dev-review`).

```
init_project.m   path setup + banner
src/core         filters, projection, passive set, predictors, hashing, NN bridge
src/physics      Stokes–Brinkman and convection–diffusion assembly, state, adjoint
src/opt          evalDesign (the only evaluation chain), evalPredicted, mmaStep, polishToFeasible
src/loop         fullOrderRun (P3), skipRun (P4/P5), KKT residual, crisp re-analysis
src/experiments  p0_*–p6_*, n1_*–n9_*, ns_*, r3_*, b1_*, r1r2_*
src/ns, src/r3   NS solver; layout-prediction problem, starts, database, repair
src/tests        runAllTests
configs          the frozen problem definition
docs             pre-registration, run records, manifests, HISTORY.md, result tables
docs/credibility the credibility evidence: multistart, mesh-refinement and scenario records
                 (14 text files, 131,475 B; raw data and driver scripts: Zenodo, DOI pending)
examples         run_minimal.m — minimal end-to-end run (not executed in MATLAB for this release)
ml               Python side (PyTorch bridge, training, analysis)
results          text results only (md/json/csv/log)
```

## Requirements

- **MATLAB R2024b** (Update 9) with the Statistics and Machine Learning Toolbox (`sobolset`,
  `lhsdesign`, `fitrgp`). Newer releases without that toolbox (or with a different MKL version, such as
  R2026b / MKL 2025.3) fail `testR3` (`sobolset`) and differ at round-off (`~2e-12`) on bitwise
  snapshot comparisons (`testPortRegression`, `testP5Triggers`). No Optimization Toolbox is needed:
  the method of moving asymptotes is implemented in `mmaStep.m` following Svanberg (1987), not his code.
- **Python 3.11** with PyTorch 2.12.0+cpu, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib. CPU only; no
  CUDA. MATLAB calls the interpreter in-process through `pyenv`, so the Python environment must be
  the one `pyenv` points at.
- The network weights and the raw result binaries are **not** in the repository (see Data). The test
  suite runs without them; reproducing the network results needs the archive.
- Git with Git LFS is not used.

## Run

```matlab
init_project;
runAllTests;     % 14 tests in v1.8.1-dev-review (13 in v1.8.0-dev-backoff), about one minute
```

`runAllTests` replays stored snapshots and checks the port, the Stokes solve, the full chain, the
pressure-drop boundary, thermal operator consistency (`v1.8.1`), MMA, constraint pricing, the
predictors, P3/P4/P5, the NN bridge, the NS solver and R3; **14/14** is the expected result in MATLAB
R2024b at `v1.8.1-dev-review` (**13/13** at `v1.8.0-dev-backoff`).

**Outlet end-node sensitivity note (`v1.8.1`).** `abSetupStokes` and `crispSolve` intentionally leave
the two outlet corner nodes unconstrained (matching `"the outlet end nodes are released"` in
`testStokes`). Re-running in R2024b with no-slip enforced at those two nodes shifts `dp` by `−0.12%`
(`96×48`) / `−0.18%` (`192×96`) on the filtered straight channel (`J` `+0.004%`) and `+0.33%` `dp` /
`+0.02%` `J` on P3 `I1`; all comparisons use the same discretisation and calibrated `dpMax`, so thesis
conclusions are unchanged.

Each registered experiment has an entry function under `src/experiments` — for example `p3_*`,
`p4_perf` / `p4_diag` / `p4_report`, `b1_backoff`, `r3_dataset` / `r3_gate`. They re-run the full
registered protocols, some across four MATLAB processes and several hours. The tables in `docs/` and
`results/` are the recorded outputs, and the numbers quoted above and in the thesis come from those
files, not from re-running the experiments.

`python -I ml/analyze.py` regenerates the analysis tables from the stored runs; if the k10 (H-N6)
data are absent it prints them as not ready and continues.

## Data

The text results are in `results/` (227 files, about 2.8 MB). The raw binaries — about 2.8 GB across
the six stages (1.8 GB of `.f32`, 0.6 GB of `.pt`, 0.3 GB of `.mat`) — are not in the repository.
They will be archived on Zenodo with a DOI once the thesis has been examined, and the DOI will be
added here. The raw data and driver scripts behind `docs/credibility/` are archived there too (DOI
pending).

## Known style debt

The coding-rule check performed on 2026-10-30 found three violations. None of them is fixed in this
release: the first two would require re-running every verification that depends on them, and the
third is a rearrangement that cannot change any existing output.

- **Rule 2 — field probing.** Downstream code re-detects finite-element fields with `isfield` instead
  of receiving a complete struct: `passiveSolid` in `src/core/abFilter.m:37`, `abFilterGrad.m:18` and
  `setPassive.m:12`; `beta` in `abFilter.m:30` and `abFilterGrad.m:22`, although
  `abSetupThermofluid.m:55` already defaults it to 0; `rhoF`, `A` and `cp` in `src/ns/nsSolve.m:57,66,163`.
  The cause is two constructor entry points (`abSetupStokes` and `abSetupThermofluid`).
- **Rule 4 — long main functions with inline defaults.** `skipRun.m` has a 366-line main function out
  of 410, of which lines 58–110 are defaults and assertions; `mmaStep.m` has 223 of 237 lines inline;
  `abSetupThermofluid.m` has 215 of 240, with assertions scattered at 55, 131, 158 and 185. Same
  reason: not worth re-running the checks.
- **Rule 3 — duplicated helpers (left as is).** `tern` is copied verbatim into more than 40 files and
  `vd` into more than 20, with inconsistent output strings. Consolidation into shared helpers under
  `src/core/` was planned but not carried out before submission, so the local copies remain. They are
  left in place because a MATLAB local function shadows a path function, so removing them cannot
  change any existing output.

## AI assistance

The author directed the problem formulation, numerical implementation, registered experiments, and
analysis. Claude (Anthropic) was used to assist with code review, test-suite auditing, methodology
verification, documentation structuring, and cross-checking reported metrics against the stored
result files and CrossRef DOIs.

Initial prototyping of the baseline thermofluid and thermoelastic models used OpenAI Codex for early
scaffolding, which was then verified, refactored, and extended. The convolutional architecture is
reused from the author's earlier thesis work, and the method of moving asymptotes follows
Svanberg (1987).

## License

MIT — see [`LICENSE`](LICENSE).

**Provenance.** `mmaStep.m` is an own implementation of the method of moving asymptotes following
Svanberg (1987), not his code. `abSetupStokes.m` and `physStokes.m` were ported from the author's
earlier project in the same line of work; `docs/port_manifest.tsv` records the source SHA-256 of every
ported file, and their headers carry only the method description (Brezzi–Pitkainen element,
Borrvall–Petersson interpolation). A search over all three generations of that port found no copyright
line, author name or third-party project reference. Of the two kernels named here, only
`abSetupStokes.m` differs from its source: it has two changes, each recorded in a CHANGELOG, and
`physStokes.m` is byte-identical across all three generations. No third-party provenance was found;
this is a documented search result, not a claim of independent authorship. The search itself — what
was looked for, where, and the hash comparison that backs it — is recorded in
[`docs/provenance.md`](docs/provenance.md).

## Citation

See [`CITATION.cff`](CITATION.cff).
