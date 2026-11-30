"""Q5 (registered 2026-10-21 21:51:03): sensitivity of the convergence verdicts to the C2 / C3 thresholds.

Re-applies the registered stopping rule to stored run histories with the C2 step threshold s and the C3 KKT
threshold kappa relaxed (window of 10 steps and C1 tau = 1e-3 unchanged), plus one loosest corner with tau = 5e-2.
Relaxing a stopping condition can only stop a run earlier, and the trajectory before the stop is the stored one,
so stored histories answer the question. K-Q5: at the registered thresholds the recomputed verdict must equal the
stored converged/kEnd of every run.

Cost at the stop: n_true + r * n_skip, r = 0.335 for skips of the whole physics (H, L, P, NN; B and B' runs),
r = 0.85 for skips of the thermal and adjoint part only (AH, AL, AP, ANN); M-A / M-B (cl_NN-A / cl_NN-B) are
diagnostic and get no cost. Comparator: the P4 F run of the same start (P4, N and B runs); the F_m run of the same
level and start (B' runs), both recomputed under the same thresholds.
Reading rule: a non-diagnostic method makes the thesis verdict depend on C2/C3 if, under some relaxed thresholds,
on >= 3 of 4 starts it converges with J <= 1.001 * J_comparator and cost <= 0.90 * cost_comparator.

Reads only stored results (frozen copies v1.1.0-noml, v1.5.0-ml and this copy); writes results/recompute/q5_stopping_rule.json.
Run:  python ml/recompute_q5_stopping_rule.py   (from the v1.8.0-backoff folder)
"""
import glob
import json
import os
import re
from pathlib import Path

import numpy as np
import scipy.io as sio

BASE = Path(__file__).resolve().parents[2]          # <repo-root>
HERE = Path(__file__).resolve().parents[1]          # ...\thermofluid-forced-v1.8.0-backoff
OUT = HERE / "results" / "recompute"
STEP_WIN = 10
REGISTERED = (1e-3, 1e-3, 1e-2)                     # (tau, s, kappa)
COMBOS = [(1e-3, s, kap) for s in (1e-3, 2e-3, 5e-3) for kap in (1e-2, 3e-2, 1e-1, 3e-1)] + [(5e-2, 5e-3, 3e-1)]
J_STAR = 5.0632078693941844
Q_FACTOR, COST_FACTOR, MIN_STARTS = 1.001, 0.90, 3

SETS = [
    ("P4", BASE / "thermofluid-forced-v1.1.0-noml/results/P4", "perf_I*_*.mat"),
    ("N", BASE / "thermofluid-forced-v1.5.0-ml/results/nn", "cl_*_I*.mat"),
    ("B", HERE / "results/backoff", "B_*_I*.mat"),
    ("Bp", HERE / "results/backoff", "Bp_NN_*_I*.mat"),
    ("BpF", HERE / "results/backoff", "Bp_F_*_I*.mat"),
]


def arr(h, name):
    return np.atleast_1d(np.asarray(getattr(h, name), dtype=float))


def ckey(c):
    return "tau{:g}_s{:g}_k{:g}".format(*c)


def stop_step(is_true, gV, gp, step, kkt, combo):
    tau, s, kap = combo
    for k in range(len(is_true)):                        # k is 0-based; iteration number k+1
        if not is_true[k] or np.isnan(gV[k]):
            continue
        if (max(gV[k], gp[k]) <= tau and (k + 1) >= STEP_WIN
                and np.all(step[k - STEP_WIN + 1:k + 1] <= s) and kkt[k] <= kap):
            return k + 1
    return None


def group_of(tag, name, method):
    if tag == "P4":
        return f"P4:{method}"
    return f"{tag}:{name.rsplit('_I', 1)[0]}"


def r_of(group):
    g = group.split(":", 1)[1]
    if g in ("F",) or g.startswith("Bp_F"):
        return 0.0                                       # no skipped steps
    if g in ("AH", "AL", "AP", "cl_ANN"):
        return 0.85
    if g in ("cl_NN-A", "cl_NN-B"):
        return None                                      # diagnostic controls
    return 0.335


def load_runs():
    runs = []
    for tag, folder, pattern in SETS:
        for f in sorted(glob.glob(str(folder / pattern))):
            name = os.path.basename(f)[:-4]
            m = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
            R = m.get("R", m.get("Rf"))
            if R is None or not hasattr(R, "hist"):
                print("skipped (no run struct):", name, [k for k in m if not k.startswith("__")])
                continue
            h = R.hist
            J = arr(h, "J")
            is_true = (np.atleast_1d(np.asarray(h.isTrue)).astype(bool) if hasattr(h, "isTrue")
                       else np.ones(len(J), dtype=bool))
            method = str(R.method) if hasattr(R, "method") else "F_m"
            start = re.search(r"_I(\d)", name).group(1)
            runs.append({"set": tag, "run": name, "method": method, "start": "I" + start,
                         "group": group_of(tag, name, method), "level": name.rsplit("_I", 1)[0].split("_")[-1],
                         "stored": (bool(R.converged), int(R.kEnd)), "is_true": is_true, "J": J,
                         "gV": arr(h, "gV"), "gp": arr(h, "gp"), "step": arr(h, "stepRms"), "kkt": arr(h, "kkt")})
    return runs


def main():
    runs = load_runs()
    mismatches = []
    for r in runs:
        r["stop"] = {}
        for c in [REGISTERED] + COMBOS:
            k = stop_step(r["is_true"], r["gV"], r["gp"], r["step"], r["kkt"], c)
            if k is None:
                r["stop"][ckey(c)] = None
                continue
            n_true = int(r["is_true"][:k].sum())
            rr = r_of(r["group"])
            r["stop"][ckey(c)] = {"k": k, "J": float(r["J"][k - 1]), "n_true": n_true, "n_skip": k - n_true,
                                  "cost": None if rr is None else n_true + rr * (k - n_true)}
        k0 = r["stop"][ckey(REGISTERED)]
        stored_conv, stored_k = r["stored"]
        if (k0 is not None) != stored_conv or (k0 is not None and k0["k"] != stored_k):
            mismatches.append(r["run"])

    def comparator(r):
        if r["set"] == "Bp":                             # the adaptive F_m files are named Bp_F_madapt_I*
            want = f"Bp_F_{'madapt' if r['level'] == 'adapt' else r['level']}_{r['start']}"
        elif r["set"] == "BpF" or r["group"] == "P4:F":
            return None
        else:
            want = f"perf_{r['start']}_F"
        return next((q for q in runs if q["run"] == want), None)

    # J*_m per level and start for B' (stop J of F_m under the registered rule)
    rows, groups = [], {}
    for r in runs:
        comp = comparator(r)
        rec = {"set": r["set"], "run": r["run"], "group": r["group"], "start": r["start"],
               "stored_converged": r["stored"][0], "stored_kEnd": r["stored"][1], "combos": {}}
        for c in COMBOS:
            key, st = ckey(c), r["stop"][ckey(c)]
            out = None
            if st is not None:
                out = dict(st)
                if r["set"] in ("Bp", "BpF"):
                    ref = r if r["set"] == "BpF" else comp
                    jm = ref["stop"][ckey(REGISTERED)]["J"] if ref and ref["stop"][ckey(REGISTERED)] else None
                    out["dJ_ref"] = None if jm is None else st["J"] / jm - 1
                    out["ref"] = "J*_m (F_m, registered rule)"
                else:
                    out["dJ_ref"] = st["J"] / J_STAR - 1
                    out["ref"] = "J*"
                cs = comp["stop"][key] if comp else None
                if cs is not None:
                    out["J_vs_comp"] = st["J"] / cs["J"] - 1
                    out["cost_vs_comp"] = None if st["cost"] is None or cs["cost"] in (None, 0) else st["cost"] / cs["cost"]
                    out["effective"] = bool(st["cost"] is not None and st["J"] <= Q_FACTOR * cs["J"]
                                            and st["cost"] <= COST_FACTOR * cs["cost"])
            rec["combos"][key] = out
            g = groups.setdefault(r["group"], {ckey(cc): {"n": 0, "converged": 0, "effective": 0} for cc in COMBOS})
            g[key]["n"] += 1
            g[key]["converged"] += int(out is not None)
            g[key]["effective"] += int(bool(out and out.get("effective")))
        rows.append(rec)

    dependent = sorted({(gname, key) for gname, g in groups.items() for key, v in g.items()
                        if key != ckey(REGISTERED) and v["effective"] >= MIN_STARTS
                        and r_of(gname) not in (None, 0.0)})
    res = {"registered": "2026-10-21 21:51:03", "registered_rule": ckey(REGISTERED),
           "combos": [ckey(c) for c in COMBOS], "K_Q5_mismatches": mismatches, "n_runs": len(runs),
           "reading": "depends on C2/C3" if dependent else "does not depend within the range examined",
           "dependent_cases": dependent, "groups": groups, "runs": rows}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "q5_stopping_rule.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")

    print("runs", len(runs), "| K-Q5 mismatches:", mismatches)
    short = [f"{c[1]:g}/{c[2]:g}" + ("*" if c[0] != 1e-3 else "") for c in COMBOS]
    print(f'{"group (converged / effective)":30s}' + "".join(f"{s:>11s}" for s in short))
    for gname, g in groups.items():
        print(f"{gname:30s}" + "".join(f'{g[ckey(c)]["converged"]:>7d}/{g[ckey(c)]["effective"]:<3d}' for c in COMBOS))
    print("reading:", res["reading"], dependent)


if __name__ == "__main__":
    main()
