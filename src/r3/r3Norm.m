function q = r3Norm(p)
% r3Norm  Registered parameter normalisation of the R3-a family (rows = points):
%   [(v - 0.30)/0.10, (beta - 1.6)/0.8, (k - 22)/20]
% p: struct array with fields v, beta, k, or an n x 3 matrix [v beta k].
if isstruct(p); p = [[p.v]', [p.beta]', [p.k]']; end
q = [(p(:,1) - 0.30)/0.10, (p(:,2) - 1.6)/0.8, (p(:,3) - 22)/20];
end
