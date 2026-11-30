"""L2 of the R3 line: a spatial-input U-Net from the problem's masks and
parameters to a near-optimal layout x (registered 2026-10-10 10:49:00 and
13:38:40, docs/preregistration.md).

Skeleton = the N-track network (ml/model.py) WITHOUT FiLM: blocks of two 3x3
convolutions with leaky ReLU, three 2x max-poolings (48x96 -> 6x12), nearest
upsampling with skip connections, replicate padding.  The parameters enter as
constant image channels instead of FiLM conditioning, and the heat block enters
as a mask channel, so a block that moves is a pattern that moves -- which a
convolution handles by construction.  One output channel through a sigmoid
(x is in [0, 1]); the head starts at zero, i.e. an untrained network outputs 0.5
everywhere.
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

PAD_MODE = "replicate"
NEG_SLOPE = 0.01
IN_CH = 7


class Block(nn.Module):
    """conv3 -> lrelu -> conv3 -> lrelu"""

    def __init__(self, cin, cout):
        super().__init__()
        self.c1 = nn.Conv2d(cin, cout, 3, padding=1, padding_mode=PAD_MODE)
        self.c2 = nn.Conv2d(cout, cout, 3, padding=1, padding_mode=PAD_MODE)

    def forward(self, x):
        x = F.leaky_relu(self.c1(x), NEG_SLOPE)
        return F.leaky_relu(self.c2(x), NEG_SLOPE)


class R3Net(nn.Module):
    def __init__(self, in_ch=IN_CH, base=16):
        super().__init__()
        b = base
        self.e1 = Block(in_ch, b)
        self.e2 = Block(b, 2 * b)
        self.e3 = Block(2 * b, 4 * b)
        self.bott = Block(4 * b, 8 * b)
        self.d3 = Block(8 * b + 4 * b, 4 * b)
        self.d2 = Block(4 * b + 2 * b, 2 * b)
        self.d1 = Block(2 * b + b, b)
        self.head = nn.Conv2d(b, 1, 1)
        nn.init.zeros_(self.head.weight)
        nn.init.zeros_(self.head.bias)

    def forward(self, x):
        s1 = self.e1(x)
        s2 = self.e2(F.max_pool2d(s1, 2))
        s3 = self.e3(F.max_pool2d(s2, 2))
        y = self.bott(F.max_pool2d(s3, 2))
        y = self.d3(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s3], 1))
        y = self.d2(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s2], 1))
        y = self.d1(torch.cat([F.interpolate(y, scale_factor=2, mode="nearest"), s1], 1))
        return torch.sigmoid(self.head(y))


def make(base=16, seed=1014):
    torch.manual_seed(seed)
    return R3Net(base=base)
