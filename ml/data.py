"""N-track data access.

Reads what n1_dataset.m (D-off, full-order trajectories) and n1b_onpolicy.m
(D-on, the states a skipping run creates) wrote to results/nn/.

LAYOUT CONVENTIONS -- the two places a MATLAB/numpy port goes wrong silently:
  * MATLAB wrote each field as an NEL x nF matrix, column-major, so frame f is
    row f of  np.fromfile(...).reshape(nF, NEL).
  * An element vector is MATLAB  reshape(v, nely, nelx)  (column-major), i.e.
    in numpy  v.reshape(nelx, nely).T  -> image [row = y, col = x].
  * masks.f32 is a 3 x NEL MATLAB matrix -> np.fromfile(...).reshape(NEL, 3).T.

`python data.py` runs the health check and re-computes the hold baseline in
numpy; it must agree with the MATLAB print-out, which checks the pipeline.
"""
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NN = os.path.join(ROOT, "results", "nn")


def _runs(meta):
    r = meta["runs"]
    return r if isinstance(r, list) else [r]


def load(kind="on", sub=""):
    """kind = 'on' (skipping-run states) or 'off' (full-order trajectories);
    sub = sub-folder of results/nn for another cell (e.g. 'k10')."""
    base = os.path.join(NN, sub)
    fn = "dataset_on.json" if kind == "on" else "dataset.json"
    meta = json.load(open(os.path.join(base, fn), encoding="utf-8"))
    NEL = meta["NEL"]
    out = []
    for r in _runs(meta):
        nF = r["nFrames"]

        def rd(key):
            return np.fromfile(os.path.join(base, r["files"][key]), dtype=np.float32).reshape(nF, NEL)

        fr = r["frames"] if isinstance(r["frames"], list) else [r["frames"]]
        out.append({"label": r["label"], "rho": rd("rho"), "gJ": rd("gJ"), "gd": rd("gd"),
                    "frames": fr, "meta": r})
    return meta, out


def masks(meta):
    NEL = meta["NEL"]
    m = np.fromfile(os.path.join(NN, "masks.f32"), dtype=np.float32).reshape(NEL, 3).T
    return {"active": m[0] > 0.5, "solid": m[1] > 0.5, "fluid": m[2] > 0.5}


def to_image(v, meta):
    """Element vector (NEL,) -> image (nely, nelx), row = y, col = x."""
    return v.reshape(meta["nelx"], meta["nely"]).T


def _cos(a, b):
    return np.sum(a * b, axis=1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))


def _rel(a, b):
    return np.linalg.norm(a - b, axis=1) / np.linalg.norm(a, axis=1)


def health():
    for kind in ("off", "on"):
        path = os.path.join(NN, "dataset_on.json" if kind == "on" else "dataset.json")
        if not os.path.exists(path):
            print(f"[{kind}] 尚无数据")
            continue
        meta, runs = load(kind)
        mk = masks(meta)
        print(f"\n===== D-{kind}：{len(runs)} 个起点，NEL {meta['NEL']}，活跃单元 {int(mk['active'].sum())} =====")
        for r in runs:
            gJ, gd, rho = r["gJ"], r["gd"], r["rho"]
            nan = int(np.isnan(gJ).sum() + np.isnan(gd).sum() + np.isnan(rho).sum())
            nJ = np.linalg.norm(gJ, axis=1)
            line = (f"  {r['label']}: {gJ.shape[0]:4d} 帧 | NaN {nan} | ρ∈[{rho.min():.3f},{rho.max():.3f}] "
                    f"| ‖dJ/dρ‖ 中位 {np.median(nJ):.3e}（跨 {nJ.max() / max(nJ.min(), 1e-30):.1e} 倍）")
            print(line)
            if kind == "on":
                fr = r["frames"]
                isT = np.array([f["isTrue"] for f in fr], bool)
                st = np.array([f["stale"] for f in fr])
                lt = np.array([f["lastTrue"] for f in fr]) - 1      # MATLAB 1-based -> 0-based
                dp = np.array([f["dptrue"] for f in fr])
                print(f"      真实步 {isT.sum()}，跳过步 {(~isT).sum()}；滞后分布 "
                      + "，".join(f"{s}:{int((st == s).sum())}" for s in (1, 2, 3)))
                for s in (1, 2, 3):
                    idx = np.where((st == s) & (lt >= 0))[0]
                    if idx.size == 0:
                        continue
                    a, b = gJ[idx], gJ[lt[idx]]
                    rdp = np.abs(dp[lt[idx]] - dp[idx]) / np.abs(dp[idx])
                    print(f"      保持式 滞后 {s}（numpy 复算）：余弦 {np.median(_cos(a, b)):.4f}，"
                          f"相对误差 {np.median(_rel(a, b)):.3f}，压降值误差 {np.median(rdp):.4f}")
            else:
                for s in (1, 2, 3):
                    a, b = gJ[s:], gJ[:-s]
                    print(f"      保持式 滞后 {s}（numpy 复算）：余弦 {np.median(_cos(a, b)):.4f}，"
                          f"相对误差 {np.median(_rel(a, b)):.3f}")


if __name__ == "__main__":
    health()
