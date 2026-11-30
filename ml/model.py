"""Learned sensitivity predictor for the N track.

Architecture copied from the phase-1 conditional U-Net
(b\\01_surrogate-phase1_v1.19.0\\python\\model.py, read-only there): FiLM-conditioned blocks,
three 2x poolings (48x96 -> 6x12), replicate padding, nearest upsampling.
Changes for this problem, and why:

  * conditioning = this problem's scalars (staleness, iteration, last-true g_p,
    current g_V, the first-order Taylor dp increment) instead of a physics one-hot;
  * a second, scalar head predicts the pressure-drop VALUE -- the quantity whose
    staleness breaks feasibility (P4 H2);
  * BOTH output layers start at zero.  The field head predicts the residual
    relative to hold, so an untrained network IS the hold predictor: training can
    only move away from the zero-cost baseline, never start below it.

The MATLAB side calls this model directly through pyenv (measured 2026-09-20:
5.6 ms round trip in-process), so no MATLAB re-implementation is needed.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

PAD_MODE = "replicate"
NEG_SLOPE = 0.01


class FiLM(nn.Module):
    def __init__(self, n_cond, ch):
        super().__init__()
        self.to_gamma = nn.Linear(n_cond, ch)
        self.to_beta = nn.Linear(n_cond, ch)

    def forward(self, x, c):
        g = self.to_gamma(c).unsqueeze(-1).unsqueeze(-1)
        b = self.to_beta(c).unsqueeze(-1).unsqueeze(-1)
        return x * (1.0 + g) + b


class Block(nn.Module):
    """conv3 -> FiLM -> lrelu -> conv3 -> FiLM -> lrelu"""

    def __init__(self, cin, cout, n_cond):
        super().__init__()
        self.c1 = nn.Conv2d(cin, cout, 3, padding=1, padding_mode=PAD_MODE)
        self.c2 = nn.Conv2d(cout, cout, 3, padding=1, padding_mode=PAD_MODE)
        self.f1 = FiLM(n_cond, cout)
        self.f2 = FiLM(n_cond, cout)

    def forward(self, x, c):
        x = F.leaky_relu(self.f1(self.c1(x), c), NEG_SLOPE)
        return F.leaky_relu(self.f2(self.c2(x), c), NEG_SLOPE)


class SensNet(nn.Module):
    def __init__(self, in_ch=5, n_cond=5, base=16, cond_dim=16):
        super().__init__()
        self.cond = nn.Sequential(nn.Linear(n_cond, 32), nn.Tanh(), nn.Linear(32, cond_dim), nn.Tanh())
        b = base
        self.e1 = Block(in_ch, b, cond_dim)
        self.e2 = Block(b, 2 * b, cond_dim)
        self.e3 = Block(2 * b, 4 * b, cond_dim)
        self.bott = Block(4 * b, 8 * b, cond_dim)
        self.d3 = Block(8 * b + 4 * b, 4 * b, cond_dim)
        self.d2 = Block(4 * b + 2 * b, 2 * b, cond_dim)
        self.d1 = Block(2 * b + b, b, cond_dim)
        self.head = nn.Conv2d(b, 1, 1)
        self.dp = nn.Sequential(nn.Linear(8 * b + cond_dim + n_cond, 32), nn.Tanh(), nn.Linear(32, 1))
        # start AT the hold predictor
        nn.init.zeros_(self.head.weight); nn.init.zeros_(self.head.bias)
        nn.init.zeros_(self.dp[-1].weight); nn.init.zeros_(self.dp[-1].bias)

    def forward(self, x, cond):
        c = self.cond(cond)
        s1 = self.e1(x, c)
        s2 = self.e2(F.max_pool2d(s1, 2), c)
        s3 = self.e3(F.max_pool2d(s2, 2), c)
        y = self.bott(F.max_pool2d(s3, 2), c)
        g = torch.cat([y.mean(dim=(2, 3)), c, cond], dim=1)
        dp = self.dp(g).squeeze(1)
        y = self.d3(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s3], 1), c)
        y = self.d2(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s2], 1), c)
        y = self.d1(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s1], 1), c)
        return self.head(y), dp


def make(base=16, seed=0, **kw):
    torch.manual_seed(seed)
    return SensNet(base=base, **kw)
