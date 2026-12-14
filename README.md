# Machine Learning in Topology Optimisation for Forced-Convection Cooling

[中文说明 (Chinese Overview)](README.zh-CN.md)

Full-cost evaluation of **when machine learning pays off** in 2D steady Stokes–Brinkman forced-convection topology optimisation under volume and pressure-drop constraints (`docs/preregistration.md`; USYD M.Eng thesis). Counting data generation and training cost alongside solve time yields a mechanistic negative result: in-loop surrogates fail strict feasibility because constraint-value drift misprices MMA subproblems, while outside-the-loop CNN warm starts break even against a 64-design database only after **2,300–22,000** new design queries.

## Three-pillar navigation

| Pillar | What is inside | Entry point |
|---|---|---|
| **1. Solver & exact adjoint** | MATLAB coupled Stokes–Brinkman & convection–diffusion FEM, exact discrete adjoints, NS–Brinkman extension, self-written MMA | [`src/physics/README.md`](src/physics/README.md) |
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

## Headline results

| Experiment | Result | Source |
|---|---|---|
| **Baseline** (4 starts, crisp re-analysis) | Converges in **174–375** solves; **-28.3 %** vs straight channel, **-12.5 %** vs best hand-drawn channel (Fluent-verified) | `docs/baseline_P3.md` · `docs/cost_P4.md` |
| **In-loop skip steps** (6 cheap variants) | **0/4** converge within 600 steps (including relaxed stopping thresholds) | `docs/cost_P4.md` §1, §6 |
| **Margin backoff** (Exp B / B′) | B: **0/48** converge (24 net + 24 hold); B′: net **0/12** vs full-order **12/12** | `docs/backoff_B.md` §4–§6 |
| **Layout prediction** (outside loop, R3) | 64-design database cuts median solves **223 → 52.5**; 8-fold CNN reaches **44** (**0.078 %** gap on 13/16 conditions) at ≈12× data training cost, breaking even at **2,300–22,000** queries vs `Q = 10–200` | `docs/r3_layout_prediction.md` |

> **Step-time upper bound:** An oracle recovering 90 % of step-to-step change saves **+1.2 %** summed step time after inference (thesis Ch. 5).

<table>
  <tr>
    <td width="50%" align="center" valign="top">
      <img src="docs/figures/thermofluid_channels.png" width="100%" alt="Channel temperature fields and ANSYS Fluent comparison" /><br/>
      <sub><b>Figure 1.</b> Channel topologies, temperature-rise fields, and ANSYS Fluent CHT check (<code>S1</code> straight, <code>S2</code> best hand-drawn, <code>I1</code> optimised).</sub>
    </td>
    <td width="50%" align="center" valign="top">
      <img src="docs/figures/thermofluid_learning_cost.png" width="100%" alt="Cross-condition layout prediction learning curves and break-even cost" /><br/>
      <sub><b>Figure 2.</b> R3 warm-start learning curves (<code>a</code> solves to convergence, <code>b</code> gap after repair) and break-even <code>N*</code> (<code>c</code>) over <code>Q = 10–200</code>.</sub>
    </td>
  </tr>
</table>

## Failure mechanisms (in-loop surrogates)

- **Pressure-drop drift:** Holding last $\Delta p$ errs by median **19.8 %** (learned U-Net: **0.5–1.8 %**) against the **0.1 %** feasibility tolerance (`docs/cost_P4.md` §7).
- **MMA cross-pricing:** Mispredicted $\Delta p$ trades into **43 %** overshoot on the exact volume constraint.
- **Backoff cycling:** Tightening skipped steps alternates between two incompatible subproblems ($\varepsilon_{\text{KKT}}$ remains `0.3–0.75` in B, `0.10–0.44` in B′).

## Method, scope & run

- **Model scope:** Steady 2D constant-property Stokes–Brinkman flow coupled one-way to conserved convection–diffusion heat transfer (`SUPG` disabled); density-filtered and projected field optimised by MMA (`mmaStep.m`, Svanberg 1987).
- **Accounting:** Pre-registered criteria (`docs/preregistration.md`), SHA-256 manifests (`docs/MANIFEST_*.sha256`), equivalent-solve cost `nTrue + r · nSkip` (`r = 0.335` on 96×48; `0.209` on 192×96), and paired idle wall-clock runs.
- **Environment:** **MATLAB R2024b (Update 9)** + Statistics and Machine Learning Toolbox + **Python 3.11** (PyTorch 2.12.0+cpu, NumPy 2.4.4, SciPy 1.17.1 via `pyenv`).
- **Data:** `results/` contains 227 text files (~2.8 MB); raw binaries (~2.8 GB `.f32`/`.pt`/`.mat`) and `docs/credibility/` drivers will be archived on Zenodo (DOI pending). Tests run standalone using `ml/ref/` parity fixtures.

```matlab
init_project;
runAllTests;     % 14/14 in v1.8.1-dev-review (13/13 in v1.8.0-dev-backoff), ~1 min
```

- Analysis tables: `python -I ml/analyze.py` · Experiment drivers: `src/experiments/` (`p3_*`, `p4_*`, `b1_backoff`, `r3_*`) · Minimal script: `examples/run_minimal.m`.

<details>
<summary>Repository layout, release tags &amp; audit record (v1.8.0-dev-backoff / v1.8.1-dev-review)</summary>

- **Tags:** `v1.8.0-dev-backoff` (submitted thesis baseline, `MANIFEST_repo_v1.8.0.sha256`); `v1.8.1-dev-review` (code-review patch adding `testThermalConsistency` for 14/14 checks, `(1 − m) · dpMax` polishing in B′, `FE.stabMode == 'const'` assertion, `S.rhoF` in `nsThermo`, and `MANIFEST_repo_v1.8.1.sha256`, preserving all stored thesis metrics).
- **Layout:** `init_project.m` · `configs/` · `src/{core,physics,opt,loop,ns,r3,experiments,tests}/` · `ml/` · `results/` · `docs/{credibility/,MANIFEST_*.sha256,HISTORY.md}`.
- **Outlet corners (`v1.8.1`):** `abSetupStokes` and `crispSolve` leave the two outlet corner nodes unconstrained (`testStokes`); enforcing no-slip shifts `dp` by `−0.12%` (`96×48`) / `−0.18%` (`192×96`) on the straight channel and `+0.33%` `dp` / `+0.02%` `J` on P3 `I1` (all comparisons use matching discretisation and calibrated `dpMax`).
- **Style lint record (2026-10-30, retained for bitwise snapshot parity):** `isfield` checks (`abFilter.m`, `abFilterGrad.m`, `setPassive.m`, `nsSolve.m`), inline defaults (`skipRun.m`, `mmaStep.m`, `abSetupThermofluid.m`), local `tern`/`vd` helpers.
- **Provenance:** Own `mmaStep.m` following Svanberg (1987); SHA-256 history and source scan for `abSetupStokes.m` and `physStokes.m` in [`docs/provenance.md`](docs/provenance.md) & `docs/port_manifest.tsv`.

</details>

## AI assistance, License & Citation

The author directed problem formulation, implementation, registered experiments, and analysis; Claude (Anthropic) assisted with code review, test auditing, methodology verification, documentation structuring, and CrossRef/result-file cross-checks; early solver scaffolding used OpenAI Codex prototypes, and the CNN reuses the author's earlier thesis architecture.  
**MIT License** ([`LICENSE`](LICENSE)) · **Citation** ([`CITATION.cff`](CITATION.cff)) · **Changelog** ([`CHANGELOG.md`](CHANGELOG.md)).
