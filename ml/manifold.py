"""G track: data geometry ("manifold") of what the surrogate sees -- descriptive.

    python manifold.py            # A stage: K2-K4, K6, Q1-Q4
    python manifold.py --q5       # also Q5, from the snapshots n9_snap.m wrote

Registered: docs/preregistration.md, "G 线" (2026-10-08 22:10:11), before any of
this was computed.  Nothing here trains a model or runs an optimisation; every
input is a stored file whose SHA-256 is in results/manifold/data_sha256.json.

DEFINITIONS (exactly as registered)
  * vectors are restricted to the 4288 ACTIVE design elements;
  * quantities: rho, gJ = dJ/drho, gd = d(dp)/drho (true, rho space); drho
    (consecutive frames of one start) is reported only;
  * N0 = raw, N1 = each frame divided by its own 2-norm;
  * basis B(X;k): centre X by its mean mu, SVD, first k right singular vectors W;
  * residual  e(v) = ||(I - W'W)(v - mu)|| / ||v||;
  * nearest neighbour  d(v) = min_w ||v - w|| / ||v||  (auxiliary only);
  * d_q(X) = smallest i with cumulative energy >= q, q = 0.99, 0.999;
  * k: Q2 uses d_0.999(pooled D-off), Q3-Q5 use d_0.999(pooled D-on), per
    quantity and normalisation.

The hold and network errors are the registered ones (full NEL vectors, skipped
steps, as n1c_baselines / train.evaluate), so K3 and K4 reproduce the N-track
numbers before any geometry is read.
"""
import argparse
import json
import os
import time

import numpy as np

import data

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "manifold")
QTY = ("rho", "gJ", "gd")
NORMS = ("N0", "N1")
BLOCKS = ((21, 100, "A"), (101, 300, "B"), (301, 600, "C"))


# ---------------------------------------------------------------- linear algebra
def prep(M, norm):
    M = np.asarray(M, np.float64)
    return M / np.linalg.norm(M, axis=1, keepdims=True) if norm == "N1" else M


def spectrum(X):
    s = np.linalg.svd(X - X.mean(0), compute_uv=False)
    return s


def dims(s):
    e = np.cumsum(s ** 2) / np.sum(s ** 2)
    return int(np.searchsorted(e, 0.99) + 1), int(np.searchsorted(e, 0.999) + 1)


def basis(X, k):
    mu = X.mean(0)
    _, _, Vt = np.linalg.svd(X - mu, full_matrices=False)
    k = min(k, X.shape[0] - 1)
    return mu, Vt[:k]


def resid(V, B):
    mu, W = B
    D = V - mu
    R = D - (D @ W.T) @ W
    return np.linalg.norm(R, axis=1) / np.linalg.norm(V, axis=1)


def nn_dist(V, X, chunk=512):
    x2 = np.sum(X ** 2, 1)
    out = np.empty(V.shape[0])
    for a in range(0, V.shape[0], chunk):
        v = V[a:a + chunk]
        d2 = np.sum(v ** 2, 1)[:, None] + x2[None, :] - 2 * v @ X.T
        out[a:a + chunk] = np.sqrt(np.maximum(d2.min(1), 0)) / np.linalg.norm(v, axis=1)
    return out


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def med(x):
    return float(np.median(x))


# ---------------------------------------------------------------- data
def frames_info(R):
    fr = R["frames"]
    return dict(isT=np.array([f["isTrue"] for f in fr], bool), stale=np.array([f["stale"] for f in fr]),
                lt=np.array([f["lastTrue"] for f in fr]) - 1, k=np.array([f["k"] for f in fr]),
                dp=np.array([f["dptrue"] for f in fr]))


def skipped(fi):
    return np.where((~fi["isT"]) & (fi["lt"] >= 0))[0]


def get(R, q, act):
    return R[q][:, act].astype(np.float64)


# ---------------------------------------------------------------- checks
def k6_selftest():
    rng = np.random.default_rng(0)
    W = np.linalg.qr(rng.standard_normal((50, 5)))[0].T          # 5 x 50 orthonormal
    X = rng.standard_normal((40, 5)) @ W + 3.0
    B = basis(X, 5)
    inside = (rng.standard_normal((7, 5)) @ W) + X.mean(0)
    e_in = resid(inside, B).max()
    Y = rng.standard_normal((30, 20))
    e_full = resid(Y, basis(Y, 29)).max()
    s = spectrum(Y)
    s_ref = np.linalg.svd(Y - Y.mean(0), compute_uv=False)
    ok = e_in <= 1e-12 and e_full <= 1e-12 and np.allclose(s, s_ref)
    return dict(e_inside=float(e_in), e_fullrank=float(e_full), ok=bool(ok))


def k3_hold(on):
    cos, rel, rdp = [], [], []
    for R in on:
        fi = frames_info(R)
        i = skipped(fi); j = fi["lt"][i]
        a, b = R["gJ"][i].astype(np.float64), R["gJ"][j].astype(np.float64)
        cos.append(np.sum(a * b, 1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)))
        rel.append(np.linalg.norm(a - b, axis=1) / np.linalg.norm(a, axis=1))
        rdp.append(np.abs(fi["dp"][j] - fi["dp"][i]) / np.abs(fi["dp"][i]))
    c, r, d = (med(np.concatenate(x)) for x in (cos, rel, rdp))
    ok = round(c, 4) == 0.9789 and round(r, 3) == 0.289 and round(d, 3) == 0.198
    return dict(cos=c, rel=r, rdp=d, ok=bool(ok)), [np.concatenate([x]) for x in rel], rdp


def k4_net(meta, on):
    import torch
    import train
    import analyze
    torch.set_num_threads(4)
    S = train.build(meta, on, data.masks(meta))
    per = {t: analyze.score(analyze.net_for(t, 32), S[t]) for t in S}
    r = med(np.concatenate([per[t]["rel"] for t in per]))
    return dict(rel=r, ok=bool(round(r, 3) == 0.011)), per


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q5", action="store_true")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.perf_counter()
    logf = open(os.path.join(OUT, "manifold_q5.log" if args.q5 else "manifold.log"), "w", encoding="utf-8")

    def log(s):
        print(s, flush=True); logf.write(s + "\n"); logf.flush()

    res = dict(registered="docs/preregistration.md, G 线, 2026-10-08 22:10:11", checks={})
    arrays = {}

    # ---- K6, K2 ----
    res["checks"]["K6"] = k6_selftest()
    log(f"K6 自检：子空间内 e = {res['checks']['K6']['e_inside']:.1e}，满秩 e = {res['checks']['K6']['e_fullrank']:.1e} -> "
        f"{'通过' if res['checks']['K6']['ok'] else '不通过'}")
    meta_off, off = data.load("off")
    meta_on, on = data.load("on")
    meta10, on10 = data.load("on", sub="k10")
    act = data.masks(meta_on)["active"]
    nF_off = [R["rho"].shape[0] for R in off]
    nF_on = [R["rho"].shape[0] for R in on]
    nF_10 = [R["rho"].shape[0] for R in on10]
    nSk = [skipped(frames_info(R)).size for R in on]
    k2ok = nF_off == [240, 375, 174, 316] and nF_on == [600] * 4 and nF_10 == [600] * 4 and nSk == [435] * 4 \
        and int(act.sum()) == 4288
    res["checks"]["K2"] = dict(off=nF_off, on=nF_on, k10=nF_10, skipped=nSk, active=int(act.sum()), ok=bool(k2ok))
    log(f"K2 帧数：D-off {nF_off}，D-on {nF_on}，k10 {nF_10}，跳过帧 {nSk}，活跃单元 {int(act.sum())} -> "
        f"{'通过' if k2ok else '不通过'}")

    # ---- K3 ----
    k3, hold_rel, hold_rdp = k3_hold(on)
    res["checks"]["K3"] = k3
    log(f"K3 保持复算：余弦 {k3['cos']:.4f}、相对误差 {k3['rel']:.3f}、压降值误差 {k3['rdp']:.3f} -> "
        f"{'通过' if k3['ok'] else '不通过'}")

    # ---- K4 ----
    k4, net = k4_net(meta_on, on)
    res["checks"]["K4"] = k4
    log(f"K4 网络复算（四折 base 32，留出起点）：合并相对误差 {k4['rel']:.4f} -> {'通过' if k4['ok'] else '不通过'}")
    if not all(res["checks"][c]["ok"] for c in ("K2", "K3", "K4", "K6")):
        log("内置核对未全部通过，按登记停止。")
        json.dump(res, open(os.path.join(OUT, "manifold.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        return

    labels = [R["label"] for R in on]
    fi_on = {R["label"]: frames_info(R) for R in on}
    fi_10 = {R["label"]: frames_info(R) for R in on10}

    # ---- Q1 ----
    log("\n===== Q1 维数（d_0.99 / d_0.999）=====")
    Q1 = {}
    for name, runs in (("off", off), ("on", on)):
        Q1[name] = {}
        for R in runs:
            row = {}
            for q in QTY + ("drho",):
                M = np.diff(get(R, "rho", act), axis=0) if q == "drho" else get(R, q, act)
                for nm in NORMS:
                    if q == "drho" and nm == "N1":
                        M2 = M[np.linalg.norm(M, axis=1) > 0]
                    else:
                        M2 = M
                    row[f"{q}_{nm}"] = dims(spectrum(prep(M2, nm)))
            Q1[name][R["label"]] = row
            log(f"  D-{name} {R['label']}：" + "；".join(f"{key} {v[0]}/{v[1]}" for key, v in row.items()))
    # pooled k
    kk = {"off": {}, "on": {}}
    spec_pool = {}
    for name, runs in (("off", off), ("on", on)):
        for q in QTY:
            for nm in NORMS:
                X = prep(np.concatenate([get(R, q, act) for R in runs]), nm)
                s = spectrum(X)
                kk[name][f"{q}_{nm}"] = dims(s)[1]
                spec_pool[f"{name}_{q}_{nm}"] = s
    log("  合并 d_0.999（作为模态数 k）：D-off " + str(kk["off"]) + "；D-on " + str(kk["on"]))
    Q1["k"] = kk
    q1_hold = all(Q1["off"][lab][f"{q}_{nm}"][1] <= 20 for lab in Q1["off"] for q in QTY for nm in NORMS)
    Q1["reading_holds"] = bool(q1_hold)
    res["Q1"] = Q1
    for key, s in spec_pool.items():
        arrays[f"spec_{key}"] = s

    # ---- Q2 ----
    log("\n===== Q2 跳步离开全求解轨迹多远 =====")
    Q2 = {}
    for q in QTY:
        for nm in NORMS:
            k = kk["off"][f"{q}_{nm}"]
            e_off, e_on, d_off, d_on = [], [], [], []
            for s_idx, lab in enumerate(labels):
                others = [R for R in off if R["label"] != lab]
                X = prep(np.concatenate([get(R, q, act) for R in others]), nm)
                B = basis(X, k)
                Voff = prep(get(off[s_idx], q, act), nm)
                i = skipped(fi_on[lab])
                Von = prep(get(on[s_idx], q, act)[i], nm)
                e_off.append(resid(Voff, B)); e_on.append(resid(Von, B))
                d_off.append(nn_dist(Voff, X)); d_on.append(nn_dist(Von, X))
            key = f"{q}_{nm}"
            eo, en = np.concatenate(e_off), np.concatenate(e_on)
            row = dict(k=k, e_off=med(eo), e_on=med(en), R2=med(en) / med(eo),
                       nn_off=med(np.concatenate(d_off)), nn_on=med(np.concatenate(d_on)),
                       R2_per_start={lab: med(b) / med(a) for lab, a, b in zip(labels, e_off, e_on)})
            if q == "rho":
                hr, hd = np.concatenate(hold_rel), np.concatenate(hold_rdp)
                st = np.concatenate([fi_on[lab]["stale"][skipped(fi_on[lab])] for lab in labels])
                row["spearman_holdRel"] = spearman(en, hr)
                row["spearman_holdDp"] = spearman(en, hd)
                row["spearman_by_stale"] = {int(s): dict(holdRel=spearman(en[st == s], hr[st == s]),
                                                         holdDp=spearman(en[st == s], hd[st == s]))
                                            for s in (1, 2, 3)}
                row["spearman_per_start"] = {lab: dict(holdRel=spearman(b, hold_rel[i_]), holdDp=spearman(b, hold_rdp[i_]))
                                             for i_, (lab, b) in enumerate(zip(labels, e_on))}
                row["e_on_by_stale"] = {int(s): med(en[st == s]) for s in (1, 2, 3)}
                arrays[f"q2_e_on_{nm}"] = en; arrays["q2_holdRel"] = hr; arrays["q2_holdDp"] = hd; arrays["q2_stale"] = st
                arrays[f"q2_e_off_{nm}"] = eo
            Q2[key] = row
            extra = (f"｜Spearman(e, 保持 dJ 相对误差) {row['spearman_holdRel']:.2f}，(e, 保持压降误差) {row['spearman_holdDp']:.2f}；"
                     "组内 " + "，".join(f"滞后{s} {v['holdRel']:.2f}/{v['holdDp']:.2f}" for s, v in row["spearman_by_stale"].items())
                     ) if q == "rho" else ""
            log(f"  {key}（k={k}）：e 中位 D-off {row['e_off']:.3e}，D-on 跳过帧 {row['e_on']:.3e}，R2 = {row['R2']:.2f}；"
                f"最近邻 {row['nn_off']:.3e} / {row['nn_on']:.3e}{extra}")
    r2ok = all(Q2[f"rho_{nm}"]["R2"] >= 2 for nm in NORMS)
    corrok = all(Q2[f"rho_{nm}"]["spearman_holdRel"] >= 0.5 and Q2[f"rho_{nm}"]["spearman_holdDp"] >= 0.5 for nm in NORMS)
    Q2["reading"] = dict(R2_ge_2=bool(r2ok), spearman_ge_05=bool(corrok))
    res["Q2"] = Q2

    # ---- Q3 (+ cross bases reused by Q4, Q5) ----
    log("\n===== Q3 起点之间 =====")
    Q3 = {}
    cross = {}
    for q in QTY:
        for nm in NORMS:
            key = f"{q}_{nm}"
            k = kk["on"][key]
            V = {R["label"]: prep(get(R, q, act), nm) for R in on}
            e_in, e_x, blk_tag = [], [], []
            e_x_skip = {}
            for lab in labels:
                Xc = np.concatenate([V[l] for l in labels if l != lab])
                Bx = basis(Xc, k)
                cross[(key, lab)] = Bx
                kf = fi_on[lab]["k"]
                ex_all = resid(V[lab], Bx)
                e_x_skip[lab] = ex_all[skipped(fi_on[lab])]
                for lo, hi, tag in BLOCKS:
                    m = (kf >= lo) & (kf <= hi)
                    Xi = np.concatenate([V[l] if l != lab else V[l][~m] for l in labels])
                    e_in.append(resid(V[lab][m], basis(Xi, k)))
                    e_x.append(ex_all[m])
                    blk_tag.append(np.full(m.sum(), tag))
            ei, ex, bt = np.concatenate(e_in), np.concatenate(e_x), np.concatenate(blk_tag)
            row = dict(k=k, e_within=med(ei), e_cross=med(ex), R3=med(ex) / med(ei),
                       R3_by_block={tag: med(ex[bt == tag]) / med(ei[bt == tag]) for _, _, tag in BLOCKS})
            # subspace overlap between starts (per-start k_s = d_0.999 of that start)
            Ws = {}
            for lab in labels:
                ks = dims(spectrum(V[lab]))[1]
                Ws[lab] = basis(V[lab], ks)[1]
            row["overlap"] = {f"{a}-{b}": float(np.linalg.norm(Ws[a] @ Ws[b].T) ** 2 / min(Ws[a].shape[0], Ws[b].shape[0]))
                              for ia, a in enumerate(labels) for b in labels[ia + 1:]}
            if q == "rho":
                exs = np.concatenate([e_x_skip[l] for l in labels])
                nr = np.concatenate([net[l]["rel"] for l in labels])
                nd = np.concatenate([net[l]["rdp"] for l in labels])
                row["spearman_net_rel"] = spearman(exs, nr)
                row["spearman_net_dp"] = spearman(exs, nd)
                row["e_cross_skipped_per_start"] = {l: med(e_x_skip[l]) for l in labels}
                arrays[f"q3_e_cross_skip_{nm}"] = exs; arrays["q3_net_rel"] = nr; arrays["q3_net_dp"] = nd
            Q3[key] = row
            log(f"  {key}（k={k}）：e 中位 内插 {row['e_within']:.3e}，跨起点 {row['e_cross']:.3e}，R3 = {row['R3']:.2f}"
                f"（分块 " + "，".join(f"{t} {v:.2f}" for t, v in row["R3_by_block"].items()) + "）；重叠度 "
                + "，".join(f"{p} {v:.3f}" for p, v in row["overlap"].items())
                + (f"｜Spearman(e_跨, 网络 dJ 相对误差) {row['spearman_net_rel']:.2f}，(e_跨, 网络压降误差) {row['spearman_net_dp']:.2f}"
                   if q == "rho" else ""))
    q3ok = all(Q3[f"{q}_{nm}"]["R3"] <= 1.5 for q in ("rho", "gJ") for nm in NORMS)
    Q3["reading_holds"] = bool(q3ok)
    res["Q3"] = Q3

    # ---- Q4 ----
    log("\n===== Q4 换工况（导热比 10 投影到导热比 3 的跨起点基）=====")
    Q4 = {}
    for q in QTY:
        for nm in NORMS:
            key = f"{q}_{nm}"
            e10, e3 = [], []
            for s_idx, lab in enumerate(labels):
                Bx = cross[(key, lab)]
                m10 = fi_10[lab]["k"] >= 21
                m3 = fi_on[lab]["k"] >= 21
                e10.append(resid(prep(get(on10[s_idx], q, act)[m10], nm), Bx))
                e3.append(resid(prep(get(on[s_idx], q, act)[m3], nm), Bx))
            a, b = np.concatenate(e10), np.concatenate(e3)
            Q4[key] = dict(e_k10=med(a), e_k3_cross=med(b), R4=med(a) / med(b),
                           R4_per_start={lab: med(x) / med(y) for lab, x, y in zip(labels, e10, e3)})
            log(f"  {key}：e 中位 k10 {med(a):.3e}，k3 留出起点 {med(b):.3e}，R4 = {med(a) / med(b):.2f}")
    Q4["reading_holds_gJ"] = bool(all(Q4[f"gJ_{nm}"]["R4"] >= 3 for nm in NORMS))
    Q4["rho_R4_ge_3"] = bool(all(Q4[f"rho_{nm}"]["R4"] >= 3 for nm in NORMS))
    res["Q4"] = Q4

    # ---- Q5 ----
    if args.q5:
        log("\n===== Q5 网络自身轨迹 =====")
        Q5 = {}
        snapdir = os.path.join(ROOT, "results", "nn", "snap")
        sm = json.load(open(os.path.join(snapdir, "snap_NN.json"), encoding="utf-8"))
        res["checks"]["K5"] = dict(same={r["label"]: bool(r["xsumSame"]) for r in sm["runs"]})
        k5 = all(r["xsumSame"] for r in sm["runs"])
        res["checks"]["K5"]["ok"] = bool(k5)
        log(f"K5 重现：" + "，".join(f"{r['label']} {'相同' if r['xsumSame'] else '不同'}" for r in sm["runs"])
            + f" -> {'通过' if k5 else '不通过，Q5 作废'}")
        if k5:
            for q in ("rho", "gJ"):
                for nm in NORMS:
                    key = f"{q}_{nm}"
                    e_nn, e_ref, dpe, kk5 = [], [], [], []
                    for s_idx, r in enumerate(sm["runs"]):
                        lab = r["label"]
                        NEL = sm["NEL"]
                        M = np.fromfile(os.path.join(snapdir, r["files"][q]), dtype=np.float32).reshape(r["nFrames"], NEL)
                        kf = np.array(r["k"]); isT = np.array(r["isTrue"], bool)
                        m = (~isT) & (kf > 20)
                        Bx = cross[(key, lab)]
                        e_nn.append(resid(prep(M[m][:, act].astype(np.float64), nm), Bx))
                        e_ref.append(resid(prep(get(on[s_idx], q, act)[skipped(fi_on[lab])], nm), Bx))
                        dpe.append(np.abs(np.array([np.nan if v is None else v for v in r["dpRel"]], float))[m]); kk5.append(kf[m])
                    a, b, d = np.concatenate(e_nn), np.concatenate(e_ref), np.concatenate(dpe)
                    row = dict(e_nn=med(a), e_ref=med(b), R5=med(a) / med(b),
                               R5_per_start={r["label"]: med(x) / med(y) for r, x, y in zip(sm["runs"], e_nn, e_ref)})
                    if q == "rho":
                        row["spearman_absDpRel"] = spearman(a, d)
                        row["spearman_per_start"] = {r["label"]: spearman(x, y) for r, x, y in
                                                     zip(sm["runs"], e_nn, dpe)}
                        row["spearman_k_e"] = spearman(np.concatenate(kk5), a)
                        row["median_absDpRel"] = med(d)
                        row["median_absDpRel_per_start"] = {r["label"]: med(y) for r, y in zip(sm["runs"], dpe)}
                        arrays[f"q5_e_nn_{nm}"] = a; arrays["q5_absDpRel"] = d; arrays["q5_k"] = np.concatenate(kk5)
                        arrays[f"q5_e_ref_{nm}"] = b
                    Q5[key] = row
                    log(f"  {key}：e 中位 NN 轨迹 {row['e_nn']:.3e}，同折留出 D-on {row['e_ref']:.3e}，R5 = {row['R5']:.2f}"
                        + (f"｜Spearman(e, |压降值误差|) {row['spearman_absDpRel']:.2f}，Spearman(k, e) {row['spearman_k_e']:.2f}，"
                           f"|压降值误差| 中位 {row['median_absDpRel']:.4f}" if q == "rho" else ""))
            Q5["reading"] = dict(R5_ge_2=bool(all(Q5[f"rho_{nm}"]["R5"] >= 2 for nm in NORMS)),
                                 spearman_ge_05=bool(all(Q5[f"rho_{nm}"]["spearman_absDpRel"] >= 0.5 for nm in NORMS)))
            res["Q5"] = Q5

    res["elapsed_s"] = time.perf_counter() - t0
    fn = "manifold_q5.json" if args.q5 else "manifold.json"
    json.dump(res, open(os.path.join(OUT, fn), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    np.savez_compressed(os.path.join(OUT, fn.replace(".json", "_arrays.npz")), **arrays)
    log(f"\n写出 results/manifold/{fn}，用时 {res['elapsed_s']:.0f} s")


if __name__ == "__main__":
    main()
