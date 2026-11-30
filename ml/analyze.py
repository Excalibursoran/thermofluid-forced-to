"""N track, final offline analyses (after training and n6_cell).

  1  accuracy by optimisation PHASE (non-registered): is the held-out accuracy
     inflated because all four starts end in the same basin?  If so the early
     phase, where the starts still differ, should be markedly worse.
  2  H-N6 (registered): the same weights on the k_s/k_f = 10 cell.  Each start
     I_k is scored with the model trained WITHOUT I_k, as in the closed loop.
     Registered: generalisation fails if the pooled dJ relative error is >= 2x
     the in-distribution value.
  3  size vs benefit (non-registered): base 8 against the selected base 32 --
     accuracy, inference time, and how both move the cost of a skipped step.

All metrics exactly as train.evaluate (rho space, full NEL vectors, skipped steps).
"""
import json
import os

import numpy as np
import torch

import data
import train
from model import make

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
torch.set_num_threads(4)


def net_for(test, base):
    p = os.path.join(RUNS, f"fold_{test}_b{base}.pt")
    if not os.path.exists(p):
        return None
    n = make(base=base)
    n.load_state_dict(torch.load(p, map_location="cpu"))
    return n.eval()


def score(net, part):
    r = train.evaluate(net, part)
    hold_rel = np.linalg.norm(part["gJtrue"] - part["gJlast"], axis=1) / np.linalg.norm(part["gJtrue"], axis=1)
    hold_dp = np.abs(part["dplast"] - part["dptrue"]) / np.abs(part["dptrue"])
    r.update(k=part["k"], hold_rel=hold_rel, hold_dp=hold_dp)
    return r


def pool(rs):
    return {key: np.concatenate([r[key] for r in rs]) for key in rs[0]}


def med(x):
    return float(np.median(x)) if x.size else float("nan")


def main():
    out = {}
    meta, runs = data.load("on")
    S = train.build(meta, runs, data.masks(meta))
    labels = list(S)

    # ---- 1. phase ----
    P = pool([score(net_for(t, 32), S[t]) for t in labels])
    bins = [(21, 100, "早期 21–100"), (101, 300, "中期 101–300"), (301, 600, "后期 301–600")]
    print("\n===== 1. 按迭代阶段（base 32，留出起点，四折合并）=====")
    print(f"{'阶段':<14}{'n':>5}{'网络相对误差':>12}{'保持式':>9}{'网络压降误差':>12}{'保持式':>9}")
    out["phase"] = []
    for lo, hi, nm in bins:
        m = (P["k"] >= lo) & (P["k"] <= hi)
        row = dict(phase=nm, n=int(m.sum()), rel=med(P["rel"][m]), hold_rel=med(P["hold_rel"][m]),
                   rdp=med(P["rdp"][m]), hold_rdp=med(P["hold_dp"][m]))
        out["phase"].append(row)
        print(f"{nm:<14}{row['n']:>5}{row['rel']:>12.4f}{row['hold_rel']:>9.3f}{row['rdp']:>12.4f}{row['hold_rdp']:>9.3f}")

    # ---- 2. H-N6 ----
    in_rel = med(P["rel"])
    print(f"\n===== 2. H-N6：导热比 10（同分布合并相对误差 {in_rel:.4f}，门槛 ≥ {2 * in_rel:.4f}）=====")
    try:
        m10, r10 = data.load("on", sub="k10")
        meta10 = dict(m10)
        mk10 = np.fromfile(os.path.join(data.NN, "k10", "masks.f32"), dtype=np.float32).reshape(meta10["NEL"], 3).T
        S10 = train.build(meta10, r10, {"active": mk10[0] > 0.5, "solid": mk10[1] > 0.5, "fluid": mk10[2] > 0.5})
        out["H_N6"] = {}
        for base in (32, 8):
            rs = [score(net_for(t, base), S10[t]) for t in labels if net_for(t, base) is not None]
            if not rs:
                continue
            Q = pool(rs)
            res = dict(rel=med(Q["rel"]), rdp=med(Q["rdp"]), cos=med(Q["cos"]),
                       hold_rel=med(Q["hold_rel"]), hold_rdp=med(Q["hold_dp"]),
                       per_start={t: med(r["rel"]) for t, r in zip(labels, rs)})
            out["H_N6"][f"b{base}"] = res
            print(f"  base {base}：dJ 相对误差 {res['rel']:.4f}（{res['rel'] / in_rel:.1f} 倍同分布值），余弦 {res['cos']:.4f}，"
                  f"压降值误差 {res['rdp']:.4f}｜保持式 {res['hold_rel']:.3f} / {res['hold_rdp']:.3f}｜逐起点 "
                  + "，".join(f"{k} {v:.3f}" for k, v in res["per_start"].items()))
        v = out["H_N6"]["b32"]["rel"] >= 2 * in_rel
        out["H_N6"]["verdict"] = bool(v)
        print(f"  H-N6（登记：base 32 的相对误差 ≥ 2 倍同分布值）：{'成立' if v else '不成立'}")
    except FileNotFoundError as e:
        print("  k10 数据尚未就绪：", e)

    # ---- 3. size ----
    print("\n===== 3. 规模—收益（留出起点，四折合并）=====")
    s32 = json.load(open(os.path.join(RUNS, "summary.json"), encoding="utf-8"))
    inf = {b: [s32["folds"][t]["cand"][str(b)]["infer_ms"] for t in labels] for b in (8, 16, 32)}
    trn = {b: [s32["folds"][t]["cand"][str(b)]["t_train"] for t in labels] for b in (8, 16, 32)}
    out["size"] = []
    for base in (8, 32):
        nets = [net_for(t, base) for t in labels]
        if any(n is None for n in nets):
            print(f"  base {base}：权重不全，跳过")
            continue
        Q = pool([score(n, S[t]) for n, t in zip(nets, labels)])
        row = dict(base=base, rel=med(Q["rel"]), rdp=med(Q["rdp"]), cos=med(Q["cos"]),
                   infer_ms_median=float(np.median(inf[base])), infer_ms_range=[min(inf[base]), max(inf[base])],
                   train_s_per_fold=[round(x) for x in trn[base]])
        out["size"].append(row)
        print(f"  base {base}：相对误差 {row['rel']:.4f}，压降值误差 {row['rdp']:.4f}，余弦 {row['cos']:.4f}｜"
              f"推理中位 {row['infer_ms_median']:.1f} ms（{row['infer_ms_range'][0]:.1f}–{row['infer_ms_range'][1]:.1f}）｜"
              f"训练每折 {row['train_s_per_fold']} s")
    json.dump(out, open(os.path.join(RUNS, "analysis.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n写出 runs/analysis.json")


if __name__ == "__main__":
    main()
