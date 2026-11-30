function M = r3PodFit(DB, aligned, nely, nelx)
% r3PodFit  L1 / L1a of the R3 line (registered 2026-10-10 10:49:00; operational
% details 13:38:40): POD of the training optima plus one ARD squared-exponential
% Gaussian process per mode coefficient, from the normalised parameters.
%
%   M = r3PodFit(DB, false)   % L1:  the optima x* as stored
%   M = r3PodFit(DB, true)    % L1a: each x* first shifted by (32 - k_i) columns,
%                             %      so every heat block sits at k = 32
%
%   DB is r3Database (converged training optima only).  The data are the full NEL
%   vectors: entries that are fixed in every training problem are constant, vanish
%   after centring and do not affect the POD; heat-block entries that move with k
%   keep their stored values.  Modes: r = min(20, first count whose cumulative
%   energy sum(sigma^2) reaches 99.9%).  Each coefficient: fitrgp with
%   'ardsquaredexponential' and 'Standardize', all other options default.
%   Prediction: r3PodPredict.
if nargin < 3 || isempty(nely); nely = 48; end
if nargin < 4 || isempty(nelx); nelx = 96; end
t0 = tic;
X = DB.X;  N = size(X, 2);
if aligned
    for i = 1:N; X(:, i) = r3Shift(X(:, i), 32 - DB.k(i), nely, nelx); end
end
mu = mean(X, 2);  Xc = X - mu;
[U, S, ~] = svd(Xc, 'econ');
sv = diag(S);  e = cumsum(sv.^2) / sum(sv.^2);
r = min(20, find(e >= 0.999, 1));
Phi = U(:, 1:r);  C = Phi.' * Xc;                 % r x N coefficients
gp = cell(r, 1);
for j = 1:r
    gp{j} = compact(fitrgp(DB.Pn, C(j, :).', 'KernelFunction', 'ardsquaredexponential', 'Standardize', true));
end
M = struct('aligned', aligned, 'mu', mu, 'Phi', Phi, 'r', r, 'energy', e(r), 'sv', sv, 'gp', {gp}, ...
           'ids', {DB.ids}, 'nely', nely, 'nelx', nelx, 'tFit', toc(t0));
end
