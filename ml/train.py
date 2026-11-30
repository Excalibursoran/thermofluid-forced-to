"""N2: train the learned predictor, leave-one-start-out, and score it (L1).

    python train.py --smoke        # 1 fold, base 16, 1 epoch: timing only
    python train.py                # 4 folds x base {8,16,32}, the registered run

Registered design (docs/preregistration.md, N section, 2026-09-24 11:23:19):
  * data = D-on (the states a skipping run creates); D-off is not used;
  * leave-one-START-out, four folds; hyper-parameters and early stopping use a
    validation block INSIDE the training starts only;
  * target = rho-space dJ/drho residual relative to the last true step;
  * base in {8,16,32}, chosen per fold by validation loss;
  * H-N1 is judged on the pooled held-out predictions, per staleness.

INPUTS -- only what a skipped step can actually know.  Diagnostic mode also
recorded the TRUE J, dp and g_p at skipped steps; using any of those as an input
would leak the target.  Inputs are: the current design rho_k (exact), the design
change since the last true step, the last true dJ/drho and d(dp)/drho, the fixed
masks, the staleness, the iteration, the last TRUE g_p, the current (exact) g_V,
and the first-order Taylor dp increment built from last-true quantities.

METRICS -- computed exactly as n1c_baselines did (rho space, full NEL vectors,
skipped steps only, pooled medians), so the numbers sit in the same table.
"""
import argparse
import hashlib
import json
import os
import time

import numpy as np
import torch

import data
from model import make

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "runs")
DRHO_SCALE = 10.0
SEED = 0


def build(meta, runs, mk):
    """One sample per skipped step whose last true step exists."""
    NEL, nelx, nely = meta["NEL"], meta["nelx"], meta["nely"]
    act = mk["active"].astype(np.float32)
    img = lambda v: v.reshape(nelx, nely).T
    S = {}
    for R in runs:
        fr = R["frames"]
        isT = np.array([f["isTrue"] for f in fr], bool)
        st = np.array([f["stale"] for f in fr])
        lt = np.array([f["lastTrue"] for f in fr]) - 1
        k = np.array([f["k"] for f in fr], float)
        dp = np.array([f["dptrue"] for f in fr])
        gp = np.array([f["gptrue"] for f in fr])
        gV = np.array([f["gV"] for f in fr])
        rho, gJ, gd = R["rho"].astype(np.float64), R["gJ"].astype(np.float64), R["gd"].astype(np.float64)
        idx = np.where((~isT) & (lt >= 0))[0]
        n = idx.size
        X = np.zeros((n, 5, nely, nelx), np.float32)
        C = np.zeros((n, 5), np.float32)
        Y = np.zeros((n, 1, nely, nelx), np.float32)
        Ydp = np.zeros(n, np.float32)
        sJ = np.zeros(n)
        for a, i in enumerate(idx):
            j = lt[i]
            s_J = np.sqrt(NEL) / np.linalg.norm(gJ[j])
            s_D = np.sqrt(NEL) / np.linalg.norm(gd[j])
            drho = rho[i] - rho[j]
            X[a, 0] = img(rho[i]); X[a, 1] = img(drho * DRHO_SCALE)
            X[a, 2] = img(gJ[j] * s_J); X[a, 3] = img(gd[j] * s_D); X[a, 4] = img(act)
            # g_p at the LAST TRUE step only; g_V is exact at every step
            C[a] = [st[i] / 3.0, k[i] / 600.0, gp[j], gV[i], (gd[j] @ drho) / dp[j]]
            Y[a, 0] = img((gJ[i] - gJ[j]) * s_J)
            Ydp[a] = (dp[i] - dp[j]) / dp[j]
            sJ[a] = s_J
        S[R["label"]] = dict(X=X, C=C, Y=Y, Ydp=Ydp, k=k[idx], stale=st[idx],
                             gJlast=gJ[lt[idx]], gJtrue=gJ[idx], dplast=dp[lt[idx]], dptrue=dp[idx], sJ=sJ,
                             nelx=nelx, nely=nely)
    return S


def cat(parts, key):
    return np.concatenate([p[key] for p in parts], 0)


def split_val(S, train_labels, lo=0.45, hi=0.60):
    """Contiguous middle block of each training start -> validation (limits
    leakage between near-identical neighbouring steps)."""
    tr, va = [], []
    for lab in train_labels:
        d = S[lab]
        kmax = d["k"].max()
        m = (d["k"] >= lo * kmax) & (d["k"] <= hi * kmax)
        tr.append({key: (v[~m] if isinstance(v, np.ndarray) and v.shape[:1] == m.shape else v) for key, v in d.items()})
        va.append({key: (v[m] if isinstance(v, np.ndarray) and v.shape[:1] == m.shape else v) for key, v in d.items()})
    return tr, va


def tensors(parts):
    return (torch.from_numpy(cat(parts, "X")), torch.from_numpy(cat(parts, "C")),
            torch.from_numpy(cat(parts, "Y")), torch.from_numpy(cat(parts, "Ydp")))


def loss_fn(net, X, C, Y, Ydp, w_dp=1.0):
    f, d = net(X, C)
    return torch.mean((f - Y) ** 2) + w_dp * torch.mean((d - Ydp) ** 2)


def evaluate(net, part):
    """Metrics in the ORIGINAL rho space, full NEL vectors -- as n1c_baselines."""
    net.eval()
    with torch.no_grad():
        f, d = net(torch.from_numpy(part["X"]), torch.from_numpy(part["C"]))
    f = f.numpy()[:, 0]; d = d.numpy()
    n = f.shape[0]
    vec = f.transpose(0, 2, 1).reshape(n, -1)            # image -> element vector
    pred = part["gJlast"] + vec / part["sJ"][:, None]
    tru = part["gJtrue"]
    cos = np.sum(pred * tru, 1) / (np.linalg.norm(pred, axis=1) * np.linalg.norm(tru, axis=1))
    rel = np.linalg.norm(pred - tru, axis=1) / np.linalg.norm(tru, axis=1)
    dpp = part["dplast"] * (1.0 + d)
    rdp = np.abs(dpp - part["dptrue"]) / np.abs(part["dptrue"])
    return dict(stale=part["stale"], cos=cos, rel=rel, rdp=rdp)


def train_one(S, test, base, epochs, log, patience=12, bs=16, lr=1e-3):
    labels = [l for l in S if l != test]
    tr, va = split_val(S, labels)
    Xt, Ct, Yt, Dt = tensors(tr)
    Xv, Cv, Yv, Dv = tensors(va)
    net = make(base=base, seed=SEED)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(epochs, 1), eta_min=lr * 1e-2)
    g = torch.Generator().manual_seed(SEED)
    with torch.no_grad():
        v0 = loss_fn(net.eval(), Xv, Cv, Yv, Dv).item()
    best, best_state, bad, hist = v0, {k: v.clone() for k, v in net.state_dict().items()}, 0, []
    t0 = time.perf_counter()
    for ep in range(epochs):
        net.train()
        perm = torch.randperm(Xt.shape[0], generator=g)
        tl = 0.0
        for b0 in range(0, Xt.shape[0], bs):
            ii = perm[b0:b0 + bs]
            opt.zero_grad()
            l = loss_fn(net, Xt[ii], Ct[ii], Yt[ii], Dt[ii])
            l.backward(); opt.step(); tl += l.item() * ii.numel()
        sched.step()
        with torch.no_grad():
            vl = loss_fn(net.eval(), Xv, Cv, Yv, Dv).item()
        hist.append((ep + 1, tl / Xt.shape[0], vl))
        if vl < best - 1e-6:
            best, bad = vl, 0
            best_state = {k: v.clone() for k, v in net.state_dict().items()}
        else:
            bad += 1
        log(f"    [{test} b{base}] ep {ep + 1:3d}  train {tl / Xt.shape[0]:.4f}  val {vl:.4f}  best {best:.4f}")
        if bad >= patience:
            break
    t_train = time.perf_counter() - t0
    net.load_state_dict(best_state)
    return net, dict(val0=v0, val=best, epochs=len(hist), t_train=t_train, hist=hist,
                     n_train=int(Xt.shape[0]), n_val=int(Xv.shape[0]))


def infer_ms(net, part, reps=50):
    torch.set_num_threads(1)
    x = torch.from_numpy(part["X"][:1]); c = torch.from_numpy(part["C"][:1])
    net.eval()
    with torch.no_grad():
        for _ in range(5): net(x, c)
        ts = []
        for _ in range(reps):
            t = time.perf_counter(); net(x, c); ts.append((time.perf_counter() - t) * 1e3)
    torch.set_num_threads(4)
    return float(np.median(ts))


def summarize(res, log):
    rows = []
    for s in (1, 2, 3, 0):
        m = res["stale"] == s if s else np.ones_like(res["stale"], bool)
        rows.append(dict(stale=s, n=int(m.sum()), cos=float(np.median(res["cos"][m])),
                         rel=float(np.median(res["rel"][m])), rdp=float(np.median(res["rdp"][m]))))
        log(f"  滞后 {'全部' if s == 0 else s}（n={m.sum()}）：dJ 余弦 {rows[-1]['cos']:.4f}，"
            f"相对误差 {rows[-1]['rel']:.3f}，压降值误差 {rows[-1]['rdp']:.3f}")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--epochs", type=int, default=60)
    ap.add_argument("--bases", default="8,16,32", help="comma list; e.g. 8 for the size study")
    ap.add_argument("--tag", default="", help="suffix of log/summary files, e.g. _b8")
    args = ap.parse_args()
    torch.set_num_threads(4)
    np.random.seed(SEED)
    os.makedirs(OUT, exist_ok=True)
    logf = open(os.path.join(OUT, "smoke.log" if args.smoke else f"train{args.tag}.log"), "w", encoding="utf-8")

    def log(s):
        print(s, flush=True); logf.write(s + "\n"); logf.flush()

    meta, runs = data.load("on")
    mk = data.masks(meta)
    S = build(meta, runs, mk)
    log(f"torch {torch.__version__}，线程 4（训练）/ 1（推理计时）；样本：" +
        "，".join(f"{k} {v['X'].shape[0]}" for k, v in S.items()))

    folds = ["I1"] if args.smoke else list(S)
    bases = [16] if args.smoke else [int(b) for b in args.bases.split(",")]
    epochs = 1 if args.smoke else args.epochs
    summary = dict(torch=torch.__version__, seed=SEED, epochs=epochs, folds={}, bases=bases)
    pooled = dict(stale=[], cos=[], rel=[], rdp=[])
    for test in folds:
        log(f"\n===== 折：测 {test}，训练 {[l for l in S if l != test]} =====")
        cand = {}
        for b in bases:
            net, info = train_one(S, test, b, epochs, log)
            info["infer_ms"] = infer_ms(net, S[test])
            info["n_param"] = int(sum(p.numel() for p in net.parameters()))
            cand[b] = (net, info)
            log(f"  base {b}：参数 {info['n_param']}，验证 {info['val0']:.4f} -> {info['val']:.4f}，"
                f"{info['epochs']} 轮，训练 {info['t_train']:.0f} s，推理 {info['infer_ms']:.2f} ms")
        pick = min(cand, key=lambda b: cand[b][1]["val"])
        net, info = cand[pick]
        log(f"  按验证损失选 base {pick}；在 {test} 上：")
        res = evaluate(net, S[test])
        rows = summarize(res, log)
        for key in pooled:
            pooled[key].append(res[key])
        wpath = os.path.join(OUT, f"fold_{test}_b{pick}.pt")
        torch.save(net.state_dict(), wpath)
        sha = hashlib.sha256(open(wpath, "rb").read()).hexdigest()
        summary["folds"][test] = dict(pick=pick, rows=rows, weights=os.path.basename(wpath), sha256=sha,
                                      cand={str(b): {k: v for k, v in cand[b][1].items() if k != "hist"}
                                            for b in cand})
    if not args.smoke:
        P = {k: np.concatenate(v) for k, v in pooled.items()}
        log("\n===== 四折合并（留出起点，与零成本基准同口径）=====")
        summary["pooled"] = summarize(P, log)
        thr = dict(cos=0.9928, rel=0.147, rdp=0.103)
        ok = all(r["cos"] >= thr["cos"] and r["rel"] <= thr["rel"] and r["rdp"] <= thr["rdp"]
                 for r in summary["pooled"] if r["stale"] in (1, 2, 3))
        summary["H_N1"] = bool(ok)
        log(f"\nH-N1（每个滞后都达到 余弦 ≥ 0.9928、相对误差 ≤ 0.147、压降值误差 ≤ 0.103）：{'成立' if ok else '不成立'}")
    json.dump(summary, open(os.path.join(OUT, "smoke.json" if args.smoke else f"summary{args.tag}.json"), "w",
                           encoding="utf-8"), ensure_ascii=False, indent=1)
    logf.close()


if __name__ == "__main__":
    main()
