"""MATLAB <-> PyTorch bridge for the N track (in-process, via pyenv).

MATLAB side: src/core/nnBridge.m (load) and src/core/nnPredict.m (per step).
Measured 2026-09-20: 0.2 ms of the round trip is data transfer; the rest is the
forward pass.

Data crosses as raw float32 bytes, C-order:
    x : (5, nely, nelx)   the five input channels, built in MATLAB exactly as
                          train.build() builds them
    c : (5,)              the conditioning scalars
    -> (nely*nelx + 1,)   the residual field (C-order, x fastest) and the
                          relative dp increment

Inference is pinned to ONE thread, eval mode, no_grad -- deterministic on a fixed
machine and torch version, which testNNBridge checks bit for bit.
"""
import hashlib
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model import make  # noqa: E402

_nets = {}


def load(path, base):
    """Load one set of weights; returns 'key|sha256|torch version'."""
    torch.set_num_threads(1)
    net = make(base=int(base))
    net.load_state_dict(torch.load(str(path), map_location="cpu"))
    net.eval()
    key = os.path.basename(str(path))
    _nets[key] = net
    sha = hashlib.sha256(open(str(path), "rb").read()).hexdigest()
    return f"{key}|{sha}|{torch.__version__}"


def predict(key, xb, cb, nely, nelx):
    x = np.frombuffer(bytes(xb), dtype=np.float32).reshape(1, 5, int(nely), int(nelx))
    c = np.frombuffer(bytes(cb), dtype=np.float32).reshape(1, 5)
    with torch.no_grad():
        f, d = _nets[str(key)](torch.from_numpy(x.copy()), torch.from_numpy(c.copy()))
    return np.concatenate([f.numpy().ravel(), d.numpy().ravel()]).astype(np.float32).tobytes()
