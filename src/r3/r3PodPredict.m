function x = r3PodPredict(M, p, FE)
% r3PodPredict  Predicted layout of L1 / L1a (r3PodFit) for problem p, clipped to
% [0, 1] and with THIS problem's fixed regions set (setPassive).
%
%   x = r3PodPredict(M, p, FE)      % p = struct(v, beta, k); FE = r3Problem(p)
q = r3Norm(p);
c = zeros(M.r, 1);
for j = 1:M.r; c(j) = predict(M.gp{j}, q); end
x = M.mu + M.Phi * c;
if M.aligned; x = r3Shift(x, p.k - 32, M.nely, M.nelx); end
x = setPassive(min(max(x, 0), 1), FE);
end
