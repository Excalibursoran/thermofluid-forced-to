"""Reference models and outputs for testNNBridge (independent of training).

Two fixed models, base 8:
  ref/parity_b8.pt  output layers RANDOM (seeded).  A zero-output model would
                    give the same answer whatever the input layout, so it could
                    never catch a transposed channel -- this one can.
  ref/zero_b8.pt    output layers ZERO, as make() builds them.  nnPredict must
                    then return the hold prediction exactly.

ref/parity.json holds, for five D-on skipped steps of start I1, the prediction
this Python pipeline (train.build + model + train.evaluate's reconstruction)
produces with parity_b8.  MATLAB's nnPredict must reproduce it.
"""
import json
import os

import numpy as np
import torch

import data
import train
from model import make

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "ref")


def main():
    os.makedirs(REF, exist_ok=True)
    torch.manual_seed(0)
    zero = make(base=8, seed=0)
    torch.save(zero.state_dict(), os.path.join(REF, "zero_b8.pt"))

    par = make(base=8, seed=0)
    g = torch.Generator().manual_seed(123)
    with torch.no_grad():
        for t in (par.head.weight, par.head.bias, par.dp[-1].weight, par.dp[-1].bias):
            t.copy_(0.05 * torch.randn(t.shape, generator=g))
    par.eval()
    torch.save(par.state_dict(), os.path.join(REF, "parity_b8.pt"))

    meta, runs = data.load("on")
    S = train.build(meta, runs, data.masks(meta))["I1"]
    fr = [R for R in runs if R["label"] == "I1"][0]["frames"]
    isT = np.array([f["isTrue"] for f in fr], bool)
    lt = np.array([f["lastTrue"] for f in fr]) - 1
    frames = np.where((~isT) & (lt >= 0))[0]
    pick = [0, 100, 200, 300, S["X"].shape[0] - 1]
    torch.set_num_threads(1)
    with torch.no_grad():
        f, d = par(torch.from_numpy(S["X"][pick]), torch.from_numpy(S["C"][pick]))
    f = f.numpy()[:, 0]; d = d.numpy()
    n = len(pick)
    vec = f.transpose(0, 2, 1).reshape(n, -1)
    gJ = S["gJlast"][pick] + vec / S["sJ"][pick][:, None]
    dp = S["dplast"][pick] * (1.0 + d)
    out = dict(start="I1", model="parity_b8.pt", base=8,
               frames=[int(frames[i]) + 1 for i in pick],          # 1-based, as MATLAB
               gJ=[v.tolist() for v in gJ], dp=dp.tolist(),
               note="gJ, dp: nnPredict output expected for these D-on frames")
    json.dump(out, open(os.path.join(REF, "parity.json"), "w"))
    print("写出 ref/zero_b8.pt、ref/parity_b8.pt、ref/parity.json；帧", out["frames"])
    print("非零性检查：残差场 RMS %.3e，dp 增量 %s" % (np.sqrt(np.mean(vec ** 2)), np.round(d, 4)))


if __name__ == "__main__":
    main()
