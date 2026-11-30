"""Q3 and Q4 (registered 2026-10-21 17:39:53) on the 16 R3 test points, 64-point models.

Q3  crisp volume-preserving re-analysis on the 192x96 mesh of the repaired U1 designs of C1, C2, C3, L1, L1a, L2,
    against the reference design of each point (the converged, own-feasible U2 run with the lowest objective).
    The crisp values were computed at run time by r3Feasibility -> crispReanalysis(...,'vol') (frozen v1.7.0-r3)
    and stored in rec.feas.crispVol; this script reads them, it does not re-solve.
Q4  Spearman rank correlation between prediction error and warm-start (U2) steps, per method (n = 16) and pooled (n = 96).
    Errors: pre-repair objective gap and max violation (U1 first solve J1, g1), and design distance
    ||x0 - x_ref|| / sqrt(n_active) between the predicted start and the reference design.
Writes results/recompute/q3_q4_layouts.json.
"""
import glob
import json
from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parents[1]
R3 = HERE.parent / "thermofluid-forced-v1.7.0-r3" / "results" / "r3"
OUT = HERE / "results" / "recompute"
METHODS = ["C1", "C2", "C3", "L1", "L1a", "L2"]
ev = json.loads((R3 / "eval.json").read_text(encoding="utf-8"))
jref_eval = dict(zip(ev["ids"], ev["Jref"]))


def load(f):
    return sio.loadmat(str(f), squeeze_me=True, struct_as_record=False)["rec"]


def own_feasible(rec):
    return bool(rec.feas.own.feasible)


def active_mask(k, nelx=96, nely=48):
    """Active elements of family member k: element index (col-1)*nely + row, row 1 at the top.
    Passive: heat block = columns k+1..k+32, rows 1..6 (depth H/8); fluid buffers = 4 columns at each
    side over the opening rows 17..32 (middle third). 4608 - 192 - 128 = 4288 active, as in P3."""
    m = np.ones((nely, nelx), dtype=bool)                   # [row, col], 0-based
    m[0:6, k:k + 32] = False
    m[16:32, 0:4] = False
    m[16:32, nelx - 4:nelx] = False
    assert m.sum() == 4288
    return m.flatten(order="F")                             # column-major = (col-1)*nely + row


points = [f"E{i:02d}" for i in range(1, 17)]
q3 = {m: [] for m in METHODS}
q3_win_L2_vs_C3 = [0, 0, 0]
q4 = {m: {"gap1": [], "viol1": [], "dist": [], "k": []} for m in METHODS}
ref_info = {}
for pid in points:
    cands = [load(f) for f in glob.glob(str(R3 / "eval" / f"{pid}_*_U2.mat"))] + [load(R3 / "data" / f"{pid}_C0.mat")]
    ok = [r for r in cands if bool(r.converged) and own_feasible(r)]
    ref = min(ok, key=lambda r: float(r.final.J))
    jref = float(ref.final.J)
    ref_info[pid] = {"label": str(ref.label), "J": jref, "J_eval": jref_eval[pid],
                     "J192": float(ref.feas.crispVol.J192), "gp192": float(ref.feas.crispVol.gp192)}
    x_ref = np.asarray(ref.x, dtype=float)
    act = active_mask(int(ref.p.k))
    j192_ref = float(ref.feas.crispVol.J192)
    per = {}
    for m in METHODS:
        u1 = load(R3 / "eval" / f"{pid}_{m}_U1.mat")
        u2 = load(R3 / "eval" / f"{pid}_{m}_U2.mat")
        cv = u1.feas.crispVol
        gap192 = float(cv.J192) / j192_ref - 1
        q3[m].append({"point": pid, "gap192": gap192, "gp192": float(cv.gp192), "gV": float(cv.gV),
                      "gap_repr": float(u1.J) / jref - 1})
        per[m] = gap192
        x0 = np.asarray(u2.x0, dtype=float)
        q4[m]["gap1"].append(float(u1.J1) / jref - 1)
        q4[m]["viol1"].append(float(np.max(u1.g1)))
        q4[m]["dist"].append(float(np.linalg.norm(x0[act] - x_ref[act]) / np.sqrt(act.sum())))
        q4[m]["k"].append(int(u2.kEnd))
    d = per["L2"] - per["C3"]
    q3_win_L2_vs_C3[0 if d < 0 else (1 if d > 0 else 2)] += 1

summary3 = {}
for m in METHODS:
    g = np.array([r["gap192"] for r in q3[m]])
    gr = np.array([r["gap_repr"] for r in q3[m]])
    summary3[m] = {"median_gap192_pct": float(np.median(g) * 100), "min_pct": float(g.min() * 100),
                   "max_pct": float(g.max() * 100), "median_gap_repr_pct": float(np.median(gr) * 100),
                   "crisp_dp_feasible": int(sum(r["gp192"] <= 1e-3 for r in q3[m]))}
summary4 = {}
pool = {"gap1": [], "viol1": [], "dist": [], "k": []}
for m in METHODS:
    s = {}
    for e in ("gap1", "viol1", "dist"):
        rho, p = spearmanr(q4[m][e], q4[m]["k"])
        s[e] = {"rho": float(rho), "p": float(p)}
        pool[e] += q4[m][e]
    pool["k"] += q4[m]["k"]
    summary4[m] = s
summary4["pooled"] = {e: dict(zip(("rho", "p"), map(float, spearmanr(pool[e], pool["k"])))) for e in ("gap1", "viol1", "dist")}

res = {"registered": "2026-10-21 17:39:53", "reference_designs": ref_info, "q3_summary": summary3,
       "q3_L2_vs_C3_crisp192_better_worse_tie": q3_win_L2_vs_C3, "q3_rows": q3, "q4_summary": summary4,
       "q4_rows": q4}
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "q3_q4_layouts.json").write_text(json.dumps(res, indent=1), encoding="utf-8")

print("reference J vs eval.json J_ref max |diff|:", max(abs(v["J"] - v["J_eval"]) for v in ref_info.values()))
print("Q3 crisp 192 (volume-preserving) gap to the reference design, median [min, max] %; represented median %; crisp dp-feasible")
for m, s in summary3.items():
    print(f'  {m:4s} {s["median_gap192_pct"]:7.3f} [{s["min_pct"]:.3f}, {s["max_pct"]:.3f}]  repr {s["median_gap_repr_pct"]:.3f}  dp-feas {s["crisp_dp_feasible"]}/16')
print("  L2 vs C3 per point (better/worse/tie):", q3_win_L2_vs_C3)
print("Q4 Spearman rho (p) with warm-start steps")
for m, s in summary4.items():
    print(f'  {m:6s} ' + "  ".join(f'{e} {s[e]["rho"]:+.2f} ({s[e]["p"]:.2f})' for e in ("gap1", "viol1", "dist")))
