"""S-6 of the R3 line: train L2 and predict every sample point.

    python ml/r3_train.py --check             # K-R3-3 / K-R3-4 only, no training
    python ml/r3_train.py --smoke --out DIR   # n 16, width 8, 2 epochs: pipeline + timing only
    python ml/r3_train.py --n 64              # the registered run for one subset, in one process
    python ml/r3_train.py --worker --n 64 32 16   # one of several parallel workers: claims
                                              # (n, width, fold) units by lock file, largest first
    python ml/r3_train.py --assemble --n 64   # after all 24 units of n: choose the width,
                                              # predict every sample point, write the record
    python ml/r3_train.py --calibrate         # isolated per-epoch timing (training-cost calibration)

A unit's result does not depend on how the units are spread over processes (fixed
seeds, 3 threads, deterministic algorithms); the wall clock of units trained side
by side is recorded but the training COST uses the isolated calibration.

Registered: docs/preregistration.md, R3 section (2026-10-10 10:49:00) and the
S-6/S-7 operational details (13:38:40):
  * data: the first n training optima in generation order (T001...), n in {16,32,64};
    inputs built in MATLAB (r3_ml_export / r3MlInputs) and rebuilt here from
    (v, beta, k) as a check (K-R3-4, max difference <= 1e-6);
  * 8-fold CV: numpy default_rng(1014).permutation(n), position j -> fold j mod 8;
    torch.manual_seed(1014) before each fold's model; batch order seeded 1014 + fold;
  * Adam lr 1e-3, weight decay 1e-4, batch 8, at most 3000 epochs, stop after 300
    epochs without a better validation loss and return to the best epoch;
  * loss per sample on ITS OWN active region: MSE + (mean x_hat - mean x*)^2;
  * width from {8,16,32}: smallest mean best-validation loss over the 8 folds
    (ties -> smaller width); prediction = mean of that width's 8 fold models;
  * CPU, 3 threads; wall clock recorded per fold.
The training file holds training optima only, so no test or slice target can enter
training or model selection (K-R3-3); the script also checks the ids.

Image layout: element e = (col-1)*nely + row (MATLAB order) <-> image [row, col],
exactly as ml/train.py (img = v.reshape(nelx, nely).T).
"""
import argparse
import copy
import hashlib
import json
import os
import platform
import time

import numpy as np
import scipy.io as sio
import torch

from r3_net import make, IN_CH

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MLDIR = os.path.join(ROOT, "results", "r3", "ml")
SEED = 1014
NFOLD = 8
WIDTHS = (8, 16, 32)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cellstr(a):
    return [str(c[0]) if np.size(c) else "" for c in np.asarray(a).ravel()]


def load():
    fi, ft = os.path.join(MLDIR, "r3_ml_inputs.mat"), os.path.join(MLDIR, "r3_ml_train.mat")
    I, T = sio.loadmat(fi), sio.loadmat(ft)
    D = dict(ids=cellstr(I["ids"]), sets=cellstr(I["sets"]), P=I["P"].astype(np.float64),
             Xin=I["Xin"].astype(np.float32), buf=I["bufferMask"].ravel().astype(np.float32),
             nelx=int(np.asarray(I["nelx"]).item()), nely=int(np.asarray(I["nely"]).item()),
             tids=cellstr(T["ids"]), tP=T["P"].astype(np.float64), tXin=T["Xin"].astype(np.float32),
             Y=T["Y"].astype(np.float64), sha_inputs=sha256(fi), sha_train=sha256(ft))
    return D


def build_inputs(P, buf, nelx, nely):
    """The seven channels rebuilt from (v, beta, k) alone (K-R3-4)."""
    NEL = nelx * nely
    e = np.arange(NEL)
    col, row = e // nely + 1, e % nely + 1
    X = np.zeros((len(P), IN_CH, NEL), np.float32)
    for i, (v, b, k) in enumerate(P):
        heat = ((col >= k + 1) & (col <= k + 32) & (row <= 6)).astype(np.float32)
        X[i, 0], X[i, 1], X[i, 2] = heat, buf, 1.0 - heat - buf
        X[i, 3], X[i, 4] = (v - 0.30) / 0.10, (b - 1.6) / 0.8
        X[i, 5], X[i, 6] = (col - 0.5) / nelx, (row - 0.5) / nely
    return X


def checks(D):
    """K-R3-3 (ids) and K-R3-4 (inputs) -- training is refused if either fails."""
    train_set = {i for i, s in zip(D["ids"], D["sets"]) if s == "train"}
    other = {i for i, s in zip(D["ids"], D["sets"]) if s != "train"}
    k3 = set(D["tids"]) == train_set and not (set(D["tids"]) & other) and len(D["tids"]) == 64
    Xpy = build_inputs(D["P"], D["buf"], D["nelx"], D["nely"])
    d_all = float(np.max(np.abs(Xpy - D["Xin"])))
    idx = [D["ids"].index(i) for i in D["tids"]]
    d_tr = float(np.max(np.abs(D["tXin"] - D["Xin"][idx])))
    k4 = d_all <= 1e-6 and d_tr == 0.0
    return dict(K_R3_3=bool(k3), K_R3_4=bool(k4), maxdiff_python_vs_matlab=d_all, maxdiff_train_vs_inputs=d_tr)


def to_img(X, nelx, nely):
    """(N, C, NEL) element order -> (N, C, nely, nelx)"""
    N, C, _ = X.shape
    return np.ascontiguousarray(X.reshape(N, C, nelx, nely).transpose(0, 1, 3, 2))


def from_img(Z):
    """(N, nely, nelx) -> (N, NEL) element order"""
    return np.ascontiguousarray(Z.transpose(0, 2, 1)).reshape(Z.shape[0], -1)


def lossfn(pred, y, m):
    p = pred[:, 0]
    s = m.sum(dim=(1, 2))
    mse = ((p - y) ** 2 * m).sum(dim=(1, 2)) / s
    vol = ((p * m).sum(dim=(1, 2)) / s - (y * m).sum(dim=(1, 2)) / s) ** 2
    return (mse + vol).mean()


def folds_of(n):
    perm = np.random.default_rng(SEED).permutation(n)
    fold = np.empty(n, int)
    fold[perm] = np.arange(n) % NFOLD
    return fold


def train_fold(X, Y, M, tr, va, base, fold, max_epochs, patience, timing_only=0):
    model = make(base=base, seed=SEED)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    g = torch.Generator().manual_seed(SEED + fold)
    tr_t, va_t = torch.as_tensor(tr), torch.as_tensor(va)
    best, best_ep, since, best_state, ep = float("inf"), 0, 0, None, 0
    t_ep = []
    t0 = time.perf_counter()
    for ep in range(1, max_epochs + 1):
        a = time.perf_counter()
        model.train()
        order = tr_t[torch.randperm(len(tr), generator=g)]
        for s in range(0, len(order), 8):
            b = order[s:s + 8]
            loss = lossfn(model(X[b]), Y[b], M[b])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
        model.eval()
        with torch.no_grad():
            vl = lossfn(model(X[va_t]), Y[va_t], M[va_t]).item()
        t_ep.append(time.perf_counter() - a)
        if timing_only:
            continue
        if vl < best:
            best, best_ep, since = vl, ep, 0
            best_state = copy.deepcopy(model.state_dict())
        else:
            since += 1
        if since >= patience:
            break
    wall = time.perf_counter() - t0
    if best_state is not None:
        model.load_state_dict(best_state)
    return model, dict(best_val=best, best_epoch=best_ep, epochs=ep, wall_s=wall), t_ep


def predict(models, Xall):
    with torch.no_grad():
        outs = [m.eval()(Xall)[:, 0].double().numpy() for m in models]
    return np.mean(outs, axis=0)


def tensors(D, n):
    nelx, nely = D["nelx"], D["nely"]
    X = torch.as_tensor(to_img(D["tXin"][:n], nelx, nely))
    Y = torch.as_tensor(to_img(D["Y"][:n, None, :].astype(np.float32), nelx, nely)[:, 0])
    M = X[:, 2].clone()
    return X, Y, M


def run(D, n, widths, max_epochs, patience, out, note):
    X, Y, M = tensors(D, n)
    fold = folds_of(n)
    rec = dict(n=n, train_ids=D["tids"][:n], fold_of=[int(f) for f in fold],
               val_ids=[[D["tids"][i] for i in np.where(fold == f)[0]] for f in range(NFOLD)],
               widths={}, seed=SEED, max_epochs=max_epochs, patience=patience,
               threads=torch.get_num_threads(), torch=torch.__version__, numpy=np.__version__,
               python=platform.python_version(), sha256_inputs=D["sha_inputs"], sha256_train=D["sha_train"],
               sha256_script=sha256(os.path.abspath(__file__)),
               sha256_net=sha256(os.path.join(HERE, "r3_net.py")), note=note,
               start=time.strftime("%Y-%m-%d %H:%M:%S"))
    rec.update(checks(D))
    if not (rec["K_R3_3"] and rec["K_R3_4"]):
        raise SystemExit("K-R3-3 / K-R3-4 不通过，拒绝训练：%s" % json.dumps(checks(D)))
    models_by_w = {}
    for w in widths:
        ms, rows = [], []
        for f in range(NFOLD):
            tr, va = np.where(fold != f)[0], np.where(fold == f)[0]
            m, r, _ = train_fold(X, Y, M, tr, va, w, f, max_epochs, patience)
            ms.append(m)
            rows.append(r)
            print("  n %d  宽度 %2d  折 %d：最好验证损失 %.3e（第 %d 轮，共 %d 轮），%.0f s"
                  % (n, w, f, r["best_val"], r["best_epoch"], r["epochs"], r["wall_s"]), flush=True)
        rec["widths"][str(w)] = dict(folds=rows, mean_val=float(np.mean([r["best_val"] for r in rows])),
                                     epochs=int(sum(r["epochs"] for r in rows)),
                                     wall_s=float(sum(r["wall_s"] for r in rows)))
        models_by_w[w] = ms
    chosen = min(widths, key=lambda w: (rec["widths"][str(w)]["mean_val"], w))
    rec["chosen_width"] = int(chosen)
    rec["train_wall_s"] = float(sum(v["wall_s"] for v in rec["widths"].values()))
    rec["train_epochs"] = {k: v["epochs"] for k, v in rec["widths"].items()}
    # save the chosen width's fold models, predict every sample point twice
    mdir = os.path.join(out, "L2_n%d" % n)
    os.makedirs(mdir, exist_ok=True)
    hashes = []
    for f, m in enumerate(models_by_w[chosen]):
        p = os.path.join(mdir, "fold%d.pt" % f)
        torch.save(m.state_dict(), p)
        hashes.append(sha256(p))
    rec["weights_sha256"] = hashes
    Xall = torch.as_tensor(to_img(D["Xin"], D["nelx"], D["nely"]))
    Z1 = predict(models_by_w[chosen], Xall)
    Z2 = predict(models_by_w[chosen], Xall)
    rec["inference_reproducible"] = bool(np.array_equal(Z1, Z2))
    Xhat = from_img(Z1)
    sio.savemat(os.path.join(out, "pred_L2_n%d.mat" % n),
                dict(ids=np.array(D["ids"], dtype=object), Xhat=Xhat, width=chosen, n=n))
    rec["end"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(os.path.join(out, "L2_n%d_record.json" % n), "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)
    print("n %d：选定宽度 %d（平均验证损失 %s），训练墙钟合计 %.0f s，推理可重复 %s"
          % (n, chosen, {w: "%.3e" % rec["widths"][str(w)]["mean_val"] for w in widths},
             rec["train_wall_s"], rec["inference_reproducible"]), flush=True)
    return rec


def unit_dir(out, n, w):
    return os.path.join(out, "L2_n%d" % n, "w%d" % w)


def train_unit(D, n, w, f, max_epochs, patience, out, tag):
    """One (n, width, fold): train, save the best-epoch weights and a JSON record."""
    d = unit_dir(out, n, w)
    os.makedirs(d, exist_ok=True)
    X, Y, M = tensors(D, n)
    fold = folds_of(n)
    tr, va = np.where(fold != f)[0], np.where(fold == f)[0]
    start = time.strftime("%Y-%m-%d %H:%M:%S")
    m, r, _ = train_fold(X, Y, M, tr, va, w, f, max_epochs, patience)
    pt = os.path.join(d, "fold%d.pt" % f)
    torch.save(m.state_dict(), pt)
    r.update(n=n, width=w, fold=f, train_ids=[D["tids"][i] for i in tr], val_ids=[D["tids"][i] for i in va],
             start=start, end=time.strftime("%Y-%m-%d %H:%M:%S"), worker=tag, pid=os.getpid(),
             threads=torch.get_num_threads(), torch=torch.__version__, sha256_weights=sha256(pt),
             sha256_script=sha256(os.path.abspath(__file__)), sha256_net=sha256(os.path.join(HERE, "r3_net.py")),
             sha256_train=D["sha_train"], max_epochs=max_epochs, patience=patience)
    with open(os.path.join(d, "fold%d.json" % f), "w", encoding="utf-8") as fh:
        json.dump(r, fh, ensure_ascii=False, indent=1)
    print("  [%s] n %d 宽度 %2d 折 %d：最好验证损失 %.3e（第 %d 轮，共 %d 轮），%.0f s"
          % (tag, n, w, f, r["best_val"], r["best_epoch"], r["epochs"], r["wall_s"]), flush=True)


def worker(D, ns, widths, max_epochs, patience, out, tag):
    """Claim units by lock file (O_EXCL), most expensive first (calibrated per-epoch time)."""
    cal = {}
    cp = os.path.join(out, "L2_calibration.json")
    if os.path.exists(cp):
        cal = {(r["n"], r["width"]): r["per_epoch_s"] for r in json.load(open(cp, encoding="utf-8"))["rows"]}
    units = [(n, w, f) for n in ns for w in widths for f in range(NFOLD)]
    units.sort(key=lambda u: -cal.get((u[0], u[1]), u[0] * u[1]))
    for n, w, f in units:
        d = unit_dir(out, n, w)
        os.makedirs(d, exist_ok=True)
        if os.path.exists(os.path.join(d, "fold%d.json" % f)):
            continue
        try:
            fd = os.open(os.path.join(d, "fold%d.lock" % f), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            continue
        os.write(fd, ("%s %d %s" % (tag, os.getpid(), time.strftime("%H:%M:%S"))).encode())
        os.close(fd)
        train_unit(D, n, w, f, max_epochs, patience, out, tag)


def assemble(D, n, widths, out):
    rows = {}
    for w in widths:
        rows[w] = []
        for f in range(NFOLD):
            p = os.path.join(unit_dir(out, n, w), "fold%d.json" % f)
            if not os.path.exists(p):
                raise SystemExit("n %d 宽度 %d 折 %d 尚未完成" % (n, w, f))
            rows[w].append(json.load(open(p, encoding="utf-8")))
    mean_val = {w: float(np.mean([r["best_val"] for r in rows[w]])) for w in widths}
    chosen = min(widths, key=lambda w: (mean_val[w], w))
    models = []
    for f in range(NFOLD):
        m = make(base=chosen, seed=SEED)
        m.load_state_dict(torch.load(os.path.join(unit_dir(out, n, chosen), "fold%d.pt" % f)))
        models.append(m)
    Xall = torch.as_tensor(to_img(D["Xin"], D["nelx"], D["nely"]))
    Z1, Z2 = predict(models, Xall), predict(models, Xall)
    t_inf = []                                     # per-query inference time, one point at a time
    for i in range(Xall.shape[0]):
        a = time.perf_counter()
        predict(models, Xall[i:i + 1])
        t_inf.append(time.perf_counter() - a)
    Xhat = from_img(Z1)
    sio.savemat(os.path.join(out, "pred_L2_n%d.mat" % n),
                dict(ids=np.array(D["ids"], dtype=object), Xhat=Xhat, width=chosen, n=n))
    rec = dict(n=n, chosen_width=int(chosen), mean_val={str(w): v for w, v in mean_val.items()},
               train_ids=D["tids"][:n], fold_of=[int(x) for x in folds_of(n)],
               epochs={str(w): int(sum(r["epochs"] for r in rows[w])) for w in widths},
               wall_s={str(w): float(sum(r["wall_s"] for r in rows[w])) for w in widths},
               folds={str(w): rows[w] for w in widths}, inference_reproducible=bool(np.array_equal(Z1, Z2)),
               inference_s_per_query=float(np.median(t_inf)), threads=torch.get_num_threads(),
               sha256_pred=sha256(os.path.join(out, "pred_L2_n%d.mat" % n)), sha256_inputs=D["sha_inputs"],
               sha256_train=D["sha_train"], torch=torch.__version__, assembled=time.strftime("%Y-%m-%d %H:%M:%S"))
    rec.update(checks(D))
    with open(os.path.join(out, "L2_n%d_record.json" % n), "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)
    print("n %d：选定宽度 %d（平均验证损失 %s），推理可重复 %s"
          % (n, chosen, {w: "%.3e" % v for w, v in mean_val.items()}, rec["inference_reproducible"]), flush=True)


def calibrate(D, out, warm=5, timed=30):
    """Per-epoch time of every (n, width) in isolation: fold 0, 5 warm-up + 30 timed epochs."""
    res = []
    for n in (16, 32, 64):
        X, Y, M = tensors(D, n)
        fold = folds_of(n)
        tr, va = np.where(fold != 0)[0], np.where(fold == 0)[0]
        for w in WIDTHS:
            _, _, t_ep = train_fold(X, Y, M, tr, va, w, 0, warm + timed, 10 ** 9, timing_only=1)
            per = float(np.median(t_ep[warm:]))
            res.append(dict(n=n, width=w, per_epoch_s=per, epochs_timed=timed))
            print("  n %d 宽度 %2d：每轮 %.3f s" % (n, w, per), flush=True)
    rec = dict(rows=res, threads=torch.get_num_threads(), torch=torch.__version__,
               date=time.strftime("%Y-%m-%d %H:%M:%S"))
    with open(os.path.join(out, "L2_calibration.json"), "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", default=[64, 32, 16])
    ap.add_argument("--widths", type=int, nargs="+", default=list(WIDTHS))
    ap.add_argument("--max-epochs", type=int, default=3000)
    ap.add_argument("--patience", type=int, default=300)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--out", default=MLDIR)
    ap.add_argument("--note", default="")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--calibrate", action="store_true")
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--assemble", action="store_true")
    ap.add_argument("--tag", default="w")
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    torch.use_deterministic_algorithms(True)
    D = load()
    c = checks(D)
    print("K-R3-3 %s；K-R3-4 %s（Python 与 MATLAB 输入最大差 %.1e）"
          % (c["K_R3_3"], c["K_R3_4"], c["maxdiff_python_vs_matlab"]), flush=True)
    if a.check:
        return
    os.makedirs(a.out, exist_ok=True)
    if a.calibrate:
        calibrate(D, a.out)
        return
    if a.smoke:
        if os.path.abspath(a.out) == os.path.abspath(MLDIR):
            raise SystemExit("smoke 须用 --out 指定结果目录以外的位置")
        run(D, 16, [8], 2, a.patience, a.out, "smoke test, not a registered run")
        return
    if not (c["K_R3_3"] and c["K_R3_4"]):
        raise SystemExit("K-R3-3 / K-R3-4 不通过，拒绝训练")
    if a.worker:
        worker(D, a.n, a.widths, a.max_epochs, a.patience, a.out, a.tag)
        return
    if a.assemble:
        for n in a.n:
            assemble(D, n, a.widths, a.out)
        return
    for n in a.n:
        run(D, n, a.widths, a.max_epochs, a.patience, a.out, a.note)


if __name__ == "__main__":
    main()
