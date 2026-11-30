"""Q1 (registered 2026-10-21 17:39:53): training cost and payback of the layout network under deployment accountings.

a  registered procedure: all three widths trained for width selection (as in eval.json)
b  single width, no selection: only the chosen width
c  width 8 only, ASSUMING the chosen width's warm-start steps (width 8 was never evaluated on U1/U2: optimistic bound)

Conversion identical to r3EvalReport/trainEq: sum over folds of epochs x calibrated seconds per epoch / t_solve.
Payback as in eval.json: Q0* = D / (q_C0 - q), Q* = (D - D_db) / (q_db - q), with q the median warm-start steps.
Reads only the frozen v1.7.0-r3 results; writes results/recompute/q1_deploy_cost.json.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
R3 = HERE.parent / "thermofluid-forced-v1.7.0-r3" / "results" / "r3"
OUT = HERE / "results" / "recompute"

cal = json.loads((R3 / "ml" / "L2_calibration.json").read_text(encoding="utf-8"))["rows"]
t_solve = json.loads((R3 / "ml" / "t_solve.json").read_text(encoding="utf-8"))["t_solve_s"]
ev = json.loads((R3 / "eval.json").read_text(encoding="utf-8"))
q_c0 = ev["paybackC0"]["q2"]
pay = {(r["n"], r["method"]): r for r in ev["payback"]}


def per_epoch(n, width):
    return [r for r in cal if r["n"] == n and r["width"] == width][0]["per_epoch_s"]


res = {"registered": "2026-10-21 17:39:53", "t_solve_s": t_solve, "q_C0": q_c0, "rows": []}
for n in (16, 32, 64):
    rec = json.loads((R3 / "ml" / f"L2_n{n}_record.json").read_text(encoding="utf-8"))
    eq = {}
    for wkey, folds in rec["folds"].items():
        w = int(wkey.strip("x"))
        epochs = sum(f["epochs"] for f in folds)
        eq[w] = epochs * per_epoch(n, w) / t_solve
    data = pay[(n, "C2")]["D"]                     # data cost of n optima (database D)
    db = min((pay[(n, m)] for m in ("C1", "C2", "C3")), key=lambda r: r["q2"])
    q = pay[(n, "L2")]["q2"]
    chosen = int(rec["chosen_width"])
    for acc, train in (("a_registered", sum(eq.values())), ("b_single_width", eq[chosen]), ("c_width8_only", eq[8])):
        D = data + train
        Q0 = D / (q_c0 - q)
        Q = (D - db["D"]) / (db["q2"] - q) if db["q2"] > q else None
        res["rows"].append({"n": n, "accounting": acc, "chosen_width": chosen, "train_eq": train, "D": D,
                            "q_L2": q, "best_db": db["method"], "q_db": db["q2"], "Q0star": Q0, "Qstar": Q})
    res["rows"].append({"n": n, "per_width_train_eq": eq})

OUT.mkdir(parents=True, exist_ok=True)
(OUT / "q1_deploy_cost.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
for r in res["rows"]:
    if "accounting" in r:
        print(f'n={r["n"]:>2} {r["accounting"]:15s} width {r["chosen_width"]:>2}  train {r["train_eq"]:>9.0f}  D {r["D"]:>9.0f}'
              f'  q {r["q_L2"]:>5} vs {r["best_db"]} {r["q_db"]:>5}  Q0* {r["Q0star"]:>7.0f}  Q* {r["Qstar"] if r["Qstar"] is None else round(r["Qstar"])}')
    else:
        print("   per-width eq:", {k: round(v) for k, v in r["per_width_train_eq"].items()})
