function [epsKKT, r, l] = kktResidual(xa, df0, dg, lam, tolB)
% kktResidual  Relative KKT residual of   min f0(x)  s.t.  g(x) <= 0,  0 <= x <= 1.
%
%   [epsKKT, r, l] = kktResidual(xa, df0, dg, lam, tolB)
%
%   xa [n x 1] design, df0 [n x 1], dg [m x n], lam [m x 1] >= 0, tolB bound tolerance
%
%   l = df0 + dg' * lam is the gradient of the Lagrangian.  At a KKT point it
%   vanishes on free variables, is >= 0 at the lower bound and <= 0 at the upper
%   bound, so the residual keeps only the part that violates those conditions:
%       x_j <= tolB      r_j = min(l_j, 0)
%       x_j >= 1 - tolB  r_j = max(l_j, 0)
%       otherwise        r_j = l_j
%   epsKKT = |r| / (|df0| + sum_i lam_i |dg_i|)  lies in [0, 1] by the triangle
%   inequality and does not depend on how f0 or g are scaled.
%
%   Complementarity (lam_i * g_i) is NOT part of this number -- it is reported
%   separately by the caller.  The definition is the one registered for P3.

l = df0(:) + dg.' * lam(:);
r = l;
lo = xa(:) <= tolB;
hi = xa(:) >= 1 - tolB;
r(lo) = min(l(lo), 0);
r(hi) = max(l(hi), 0);
den = norm(df0) + sum(lam(:) .* sqrt(sum(dg.^2, 2)));
epsKKT = norm(r) / max(den, realmin);
end
