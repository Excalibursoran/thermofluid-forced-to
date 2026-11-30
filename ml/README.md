# 2. Physics–ML Hybrid Surrogate & Layout Prediction Pipeline

This pillar covers the Python/PyTorch models, MATLAB in-process inference bridge, and cross-condition layout prediction (R3):

| Module | Role | Key files |
|---|---|---|
| **In-loop conditional U-Net surrogate** | Predicts objective/constraint gradients and pressure drop inside skipped MMA steps | [`model.py`](model.py), [`train.py`](train.py), [`bridge.py`](bridge.py) |
| **In-process MATLAB–PyTorch bridge** | Runs CPU PyTorch inference directly from MATLAB via `pyenv` (`testNNBridge` verifies parity against Python pipeline to `<= 1e-6`) | [`bridge.py`](bridge.py), [`../src/core/predictors.m`](../src/core/predictors.m) |
| **NS initial-guess CNN (`InitCNN`)** | Predicts velocity initial guesses for Navier–Stokes–Brinkman solves at $Re_D$ up to 15.7 (Gate 0 evaluation) | [`ns_init_model.py`](ns_init_model.py), [`ns_tg.py`](ns_tg.py) |
| **Cross-condition layout prediction (R3)** | Compares non-ML 64-design POD+GP / database warm starts against an 8-fold ensemble 7-channel U-Net across 95 conditions (`64` train + `16` test + `15` slice) | [`r3_net.py`](r3_net.py), [`r3_train.py`](r3_train.py), [`../src/r3/`](../src/r3) |

> **Note on model weights & raw binaries:** The trained `.pt` checkpoints and 2.8 GB of raw `.f32`/`.mat` experiment binaries are excluded from git (`ml/ref/` retains lightweight parity snapshots so `runAllTests` runs standalone without external downloads).
