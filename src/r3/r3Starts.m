function [St, info] = r3Starts(p, DB, FE)
% r3Starts  The non-ML starting designs of the R3 line (registered 2026-10-10):
%
%   C0  uniform x = v
%   C1  the optimum of the nearest training point (normalised parameters)
%   C2  inverse-distance-squared average of the 4 nearest optima
%   C3  the same average after shifting each neighbour by (k - k_i) columns, so
%       that its heat block sits at the queried position (r3Shift)
%
%   [St, info] = r3Starts(p, DB, FE)     % p = struct(v,beta,k); FE = r3Problem(p)
%
%   Every start is clipped to [0,1] and its fixed regions reset for THIS problem
%   (setPassive), so a neighbour's block and buffers are overwritten by the
%   queried ones.  A query that coincides with a database point gets that point's
%   design (weight 1).
q = r3Norm(p);
d = sqrt(sum((DB.Pn - q).^2, 2));
[ds, ord] = sort(d);
nn = ord(1:min(4, numel(ord)));
if ds(1) == 0
    w = zeros(numel(nn), 1);  w(1) = 1;
else
    w = 1 ./ ds(1:numel(nn)).^2;  w = w / sum(w);
end
fix = @(x) setPassive(min(max(x, 0), 1), FE);
St = struct();
St.C0 = fix(p.v * ones(FE.NEL, 1));
St.C1 = fix(DB.X(:, nn(1)));
St.C2 = fix(DB.X(:, nn) * w);
Xs = zeros(FE.NEL, numel(nn));
for j = 1:numel(nn)
    Xs(:, j) = r3Shift(DB.X(:, nn(j)), p.k - DB.k(nn(j)), FE.nely, FE.nelx);
end
St.C3 = fix(Xs * w);
info = struct('nn', {DB.ids(nn)}, 'dist', ds(1:numel(nn)).', 'w', w(:).', ...
              'kShift', (p.k - DB.k(nn)).');
end
