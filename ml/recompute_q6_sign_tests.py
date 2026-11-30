"""Q6 (registered 2026-10-21 21:51:03): paired sign tests for the per-point comparisons of Chapter 7.

(a) warm-start U2 solves, L2 against min(C2, C3) at each test point;
(b) U1 repaired gap in the representation, L2 against C3;
(c) Q3 crisp volume-preserving gap on the 192 x 96 mesh, L2 against C3.
Exact two-sided binomial sign test with ties dropped (p = 0.5); the median paired difference and a two-sided
Wilcoxon signed-rank test are reported as supplements. K-Q6: wins / losses / ties must be 9/6/1, 13/3/0, 13/3/0.
Reads results/recompute/q3_q4_layouts.json (per-point values from the frozen v1.7.0-r3 records);
writes results/recompute/q6_sign_tests.json.
Run:  python ml/recompute_q6_sign_tests.py   (from the v1.8.0-backoff folder)
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, wilcoxon

HERE = Path(__file__).resolve().parents[1]
REC = HERE / "results" / "recompute"
EXPECTED = {"a_warm_start_steps": (9, 6, 1), "b_U1_gap_repr": (13, 3, 0), "c_crisp192_gap": (13, 3, 0)}

d = json.loads((REC / "q3_q4_layouts.json").read_text(encoding="utf-8"))
points = [f"E{i:02d}" for i in range(1, 17)]


def by_point(method, field):
    rows = {row["point"]: row[field] for row in d["q3_rows"][method]}
    return np.array([rows[p] for p in points], dtype=float)


k = {m: np.asarray(d["q4_rows"][m]["k"], dtype=float) for m in ("C2", "C3", "L2")}   # q4 rows are in point order E01..E16
pairs = {
    "a_warm_start_steps": (k["L2"], np.minimum(k["C2"], k["C3"]), "U2 solves, L2 vs min(C2, C3)"),
    "b_U1_gap_repr": (by_point("L2", "gap_repr"), by_point("C3", "gap_repr"), "U1 gap (representation), L2 vs C3"),
    "c_crisp192_gap": (by_point("L2", "gap192"), by_point("C3", "gap192"), "crisp 192 gap, L2 vs C3"),
}
res, mismatches = {"registered": "2026-10-21 21:51:03", "points": points, "tests": {}}, []
for name, (a, b, label) in pairs.items():
    diff = a - b                                              # negative = L2 better (fewer solves / smaller gap)
    wins, losses, ties = int((diff < 0).sum()), int((diff > 0).sum()), int((diff == 0).sum())
    p_sign = binomtest(wins, wins + losses, 0.5, alternative="two-sided").pvalue
    nz = diff[diff != 0]
    p_wil = float(wilcoxon(nz, alternative="two-sided").pvalue) if len(nz) else None
    if (wins, losses, ties) != EXPECTED[name]:
        mismatches.append(name)
    res["tests"][name] = {"label": label, "wins": wins, "losses": losses, "ties": ties,
                          "p_sign_two_sided": float(p_sign), "median_diff": float(np.median(diff)),
                          "p_wilcoxon_two_sided": p_wil, "diff": diff.tolist(),
                          "reading": "consistent per point" if p_sign < 0.05 else "median only"}
    print(f"{label:38s} W/L/T {wins}/{losses}/{ties}  sign p = {p_sign:.4f}  median diff = {np.median(diff):+.5g}"
          f"  Wilcoxon p = {p_wil:.4f}")
res["K_Q6_mismatches"] = mismatches
(REC / "q6_sign_tests.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
print("K-Q6 mismatches:", mismatches)
