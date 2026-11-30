"""Small online initial-guess network for the S line (registered 2026-10-08 23:44:00).

It predicts the CORRECTION (du, dv, dp) to the previous step's converged flow state,
from the current design, the design change, that previous state and the fixed masks
(8 channels in, 3 out, on the NODE grid of the mesh).  The output layer starts at
zero, so an untrained network returns exactly the previous solution -- baseline B3's
initial guess -- which is what K-S1 checks in S4.

Stage S2 (gate 0) uses this file only to MEASURE the cost of one gradient step, t_g,
which bounds the cost of online training from below.  Two poolings, widths 16/32/48,
about 9.4e4 parameters (registered bound 1e5); odd node grids (97 x 49) are handled
by pooling with floor and upsampling back to the skip connection's exact size.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

PAD_MODE = "replicate"
NEG_SLOPE = 0.01


class Block(nn.Module):
    """conv3 -> lrelu -> conv3 -> lrelu"""

    def __init__(self, cin, cout):
        super().__init__()
        self.c1 = nn.Conv2d(cin, cout, 3, padding=1, padding_mode=PAD_MODE)
        self.c2 = nn.Conv2d(cout, cout, 3, padding=1, padding_mode=PAD_MODE)

    def forward(self, x):
        x = F.leaky_relu(self.c1(x), NEG_SLOPE)
        return F.leaky_relu(self.c2(x), NEG_SLOPE)


class InitCNN(nn.Module):
    def __init__(self, in_ch=8, out_ch=3, widths=(16, 32, 48)):
        super().__init__()
        a, b, c = widths
        self.e1 = Block(in_ch, a)
        self.e2 = Block(a, b)
        self.mid = Block(b, c)
        self.d2 = Block(c + b, b)
        self.d1 = Block(b + a, a)
        self.head = nn.Conv2d(a, out_ch, 1)
        nn.init.zeros_(self.head.weight)
        nn.init.zeros_(self.head.bias)

    def forward(self, x):
        s1 = self.e1(x)
        s2 = self.e2(F.avg_pool2d(s1, 2))
        m = self.mid(F.avg_pool2d(s2, 2))
        u2 = F.interpolate(m, size=s2.shape[-2:], mode="nearest")
        d2 = self.d2(torch.cat([u2, s2], dim=1))
        u1 = F.interpolate(d2, size=s1.shape[-2:], mode="nearest")
        d1 = self.d1(torch.cat([u1, s1], dim=1))
        return self.head(d1)


def n_params(model):
    return sum(p.numel() for p in model.parameters())
