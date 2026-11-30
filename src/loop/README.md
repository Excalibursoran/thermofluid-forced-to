# 3. Full-Cost Audit, Scheduling & Verification Suite

This pillar implements the registered evaluation protocols, full-cost accounting, and automated verification suite:

| Directory | Contents | Key entry points |
|---|---|---|
| [`src/loop/`](.) | Full-order MMA baseline (`fullOrderRun.m`), skip-step & margin-backoff loop (`skipRun.m`), exact KKT residual (`kktResidual.m`), hand-drawn channel baselines (`simpleChannel.m`), and crisp thresholding (`crispReanalysis.m`) | `fullOrderRun`, `skipRun`, `kktResidual` |
| [`src/experiments/`](../experiments) | Registered experiment drivers for P0–P6, in-loop surrogates (N1–N9), NS Gate 0 (`ns_*`), Experiment B/B′ (`b1_backoff.m`, `b3_backoff_prime.m`), and R3 (`r3_*`) | `p3_run`, `p4_perf`, `b1_backoff`, `r3_gate` |
| [`src/tests/`](../tests) | 14-test verification suite (`13` tests at `v1.8.0-dev-backoff`, `14` at `v1.8.1-dev-review`) | [`../tests/runAllTests.m`](../tests/runAllTests.m) |
| [`docs/`](../../docs) | Append-only pre-registration log (`preregistration.md`), experiment logs, credibility records, and SHA-256 manifests | [`../../docs/preregistration.md`](../../docs/preregistration.md) |

## Cost-Accounting Model

In-loop and warm-start comparisons account for both evaluation cost and upfront data + training overhead:

$$N^{*} = \frac{C_{\text{data}} + C_{\text{train}}}{\bar{C}_{\text{base}} - \bar{C}_{\text{ML}}}$$

- Equivalent solve cost in the loop: $n_{\text{true}} + r \cdot n_{\text{skip}}$, with calibrated cost ratio $r = 0.335$ ($96 \times 48$ mesh) and $r = 0.209$ ($192 \times 96$ mesh).
- When per-run savings are non-positive ($\bar{C}_{\text{base}} - \bar{C}_{\text{ML}} \le 0$, as observed for all tested in-loop surrogates under strict feasibility), no reuse count breaks even.
- For outside-the-loop layout prediction (R3), the 8-fold U-Net reduces median solves (`223 -> 44` vs `52.5` for a 64-design non-ML database), but breaks even against the database only after **$2{,}300\text{–}22{,}000$** new design queries.
