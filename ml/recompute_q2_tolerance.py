"""Q2 (registered 2026-10-21 17:39:53): sensitivity of the convergence verdicts to the feasibility tolerance.

Re-applies the registered stopping rule C1-C3 to stored run histories with only the C1 tolerance changed.
C1: max(g_V, g_p) <= tau at a true step; C2: rms step <= 1e-3 on each of the last 10 steps; C3: eps_KKT <= 1e-2.
Relaxing tau can only stop a run earlier, and the trajectory before the stop is the stored one, so stored
histories answer the question. K-Q2: at tau = 1e-3 the recomputed verdict must equal the stored R.converged/kEnd.

Reads only stored results (frozen copies v1.1.0-noml, v1.5.0-ml and this copy); writes results/recompute/q2_tolerance.json.
Run:  python ml/recompute_q2_tolerance.py   (from the v1.8.0-backoff folder)
"""
import glob
import json
import os
from pathlib import Path

import numpy as np
import scipy.io as sio

BASE = Path(__file__).resolve().parents[2]          # <repo-root>
HERE = Path(__file__).resolve().parents[1]          # ...\thermofluid-forced-v1.8.0-backoff
OUT = HERE / "results" / "recompute"
TAUS = [1e-3, 5e-3, 1e-2, 2e-2, 5e-2]
STEP_TOL, STEP_WIN, KKT_TOL = 1e-3, 10, 1e-2
J_STAR = 5.0632078693941844

SETS = [
    ("P4", BASE / "thermofluid-forced-v1.1.0-noml/results/P4", "perf_I*_*.mat"),
    ("N", BASE / "thermofluid-forced-v1.5.0-ml/results/nn", "cl_*_I*.mat"),
    ("B", HERE / "results/backoff", "B_*_I*.mat"),
    ("Bp", HERE / "results/backoff", "Bp_*_I*.mat"),
]


def arr(h, name):
    return np.atleast_1d(np.asarray(getattr(h, name), dtype=float))


def stop_step(h, tau):
    is_true = np.atleast_1d(np.asarray(h.isTrue)).astype(bool)
    gV, gp, step, kkt = arr(h, "gV"), arr(h, "gp"), arr(h, "stepRms"), arr(h, "kkt")
    K = len(is_true)
    for k in range(K):                                   # k is 0-based; iteration number k+1
        if not is_true[k] or np.isnan(gV[k]):
            continue
        c1 = max(gV[k], gp[k]) <= tau
        c2 = (k + 1) >= STEP_WIN and np.all(step[k - STEP_WIN + 1:k + 1] <= STEP_TOL)
        c3 = kkt[k] <= KKT_TOL
        if c1 and c2 and c3:
            return k + 1
    return None


def main():
    rows, mismatches = [], []
    for tag, folder, pattern in SETS:
        for f in sorted(glob.glob(str(folder / pattern))):
            name = os.path.basename(f)[:-4]
            m = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
            if "R" not in m or not hasattr(m["R"], "hist"):
                print("skipped (no run struct):", name, [k for k in m if not k.startswith("__")])
                continue
            R = m["R"]
            h = R.hist
            J = arr(h, "J")
            stored_conv, stored_k = bool(R.converged), int(R.kEnd)
            rec = {"set": tag, "run": name, "method": str(R.method), "stored_converged": stored_conv,
                   "stored_kEnd": stored_k, "tau": {}}
            for tau in TAUS:
                k = stop_step(h, tau)
                rec["tau"][f"{tau:g}"] = None if k is None else {
                    "k": k, "J": float(J[k - 1]), "dJ_vs_Jstar": float(J[k - 1] / J_STAR - 1)}
            k0 = rec["tau"]["0.001"]
            ok = (k0 is not None) == stored_conv and (k0 is None or k0["k"] == stored_k)
            if not ok:
                mismatches.append(name)
            rows.append(rec)
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}
    for r in rows:
        key = f'P4:{r["method"]}' if r["set"] == "P4" else f'{r["set"]}:{r["run"].rsplit("_I", 1)[0]}'
        s = summary.setdefault(key, {f"{t:g}": 0 for t in TAUS} | {"n": 0})
        s["n"] += 1
        for t in TAUS:
            if r["tau"][f"{t:g}"] is not None:
                s[f"{t:g}"] += 1
    res = {"registered": "2026-10-21 17:39:53", "taus": TAUS, "K_Q2_mismatches": mismatches,
           "summary_converged": summary, "runs": rows}
    (OUT / "q2_tolerance.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print("runs", len(rows), "K-Q2 mismatches:", mismatches)
    print(f'{"group":28s}' + "".join(f"{t:>8g}" for t in TAUS) + "     n")
    for key, s in summary.items():
        print(f"{key:28s}" + "".join(f'{s[f"{t:g}"]:>8d}' for t in TAUS) + f'{s["n"]:>6d}')


if __name__ == "__main__":
    main()
