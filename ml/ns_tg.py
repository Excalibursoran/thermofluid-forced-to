"""S line, gate 0: measured cost of one online-training gradient step, t_g.

Registered (docs/preregistration.md, S line, 2026-10-08 23:44:00):
  InitCNN, batch 8, torch.set_num_threads(1), one Adam step (forward + backward +
  update) on the 97 x 49 node grid; 5 warm-up steps, then the median of 50.
  Inference with batch 1 is measured as well and only reported (S4 needs <= 5 ms).
The 193 x 97 node grid (the 192 x 96 mesh) is measured too and reported next to it.

Run from the project root:
  python ml/ns_tg.py            -> results/ns/tg.json
Run it while MATLAB is idle: the number is a timing.
"""
import hashlib
import json
import os
import platform
import statistics
import sys
import time

import torch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ns_init_model import InitCNN, n_params  # noqa: E402

ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "results", "ns", "tg.json")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def time_grid(ny, nx, batch=8, warm=5, reps=50, seed=0):
    torch.manual_seed(seed)
    model = InitCNN()
    # zero-initialised head would make every gradient below it zero on the first
    # step; perturb it so the timed steps do the full backward work they would do
    # once the model has started learning
    with torch.no_grad():
        model.head.weight.normal_(0, 1e-3)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    x = torch.randn(batch, 8, ny, nx)
    y = torch.randn(batch, 3, ny, nx)
    model.train()
    ts = []
    for k in range(warm + reps):
        t0 = time.perf_counter()
        opt.zero_grad(set_to_none=True)
        loss = torch.mean((model(x) - y) ** 2)
        loss.backward()
        opt.step()
        dt = time.perf_counter() - t0
        if k >= warm:
            ts.append(dt)
    model.eval()
    xi = torch.randn(1, 8, ny, nx)
    ti = []
    with torch.no_grad():
        for k in range(5 + 100):
            t0 = time.perf_counter()
            model(xi)
            dt = time.perf_counter() - t0
            if k >= 5:
                ti.append(dt)
    return {
        "grid_nodes": [ny, nx],
        "batch": batch,
        "t_g_median_s": statistics.median(ts),
        "t_g_min_s": min(ts),
        "t_g_max_s": max(ts),
        "t_inf_median_s": statistics.median(ti),
        "t_inf_min_s": min(ti),
        "t_inf_max_s": max(ti),
    }


def main():
    torch.set_num_threads(1)
    res = {
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "torch": torch.__version__,
        "python": platform.python_version(),
        "threads": torch.get_num_threads(),
        "params": n_params(InitCNN()),
        "registered_grid": [49, 97],
        "grids": [time_grid(49, 97), time_grid(97, 193)],
        "sha256": {
            "ns_init_model.py": sha256(os.path.join(HERE, "ns_init_model.py")),
            "ns_tg.py": sha256(os.path.abspath(__file__)),
        },
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
