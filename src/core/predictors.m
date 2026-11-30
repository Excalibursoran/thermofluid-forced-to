function out = predictors(action, varargin)
% predictors  Time-aware cheap baselines with an explicit iteration axis.
%
%   m = predictors('init', opts)
%   m = predictors('update', m, k, s)      s: struct with gJ, gdp, J, dp, x
%   p = predictors('predict', m, kTarget, xTarget)
%
%   WHY THIS EXISTS.  The previous inline implementation extrapolated by adding
%   ONE difference of the last two true snapshots, regardless of how far apart
%   those snapshots were or how far ahead the prediction was needed.  With a
%   correction period of 4 the snapshots sit 4 iterations apart, so "one
%   difference" advances the estimate by FOUR iterations when only one was
%   wanted -- and by four again on the next skipped step.  Nothing in the output
%   distinguished that from a genuinely noisy estimator.
%
%   Every model here therefore carries the real iteration index k of each
%   snapshot and is evaluated at the real target index.  The analytic test in
%   testPredictors pins this down: with a history that is exactly affine in k,
%   the prediction must reproduce it to machine precision.
%
%   MODELS
%     H  hold                 last true value, unchanged
%     L  linear in k          least squares through the snapshot indices
%     P  POD                  centred SVD, each coefficient linear in k
%     D  design increment     first-order model in the DESIGN, not in time:
%                               Fhat(x) = F(xk) + gF(xk)'(x - xk)
%
%   D is the one that can fix a stale constraint VALUE, because a skipped step
%   knows its own design exactly even when it does not know the state.  R1
%   attributed the volume failure to exactly that missing information.

switch lower(action)
    case 'init';    out = doInit(varargin{:});
    case 'update';  out = doUpdate(varargin{:});
    case 'predict'; out = doPredict(varargin{:});
    otherwise; error('predictors:action','未知动作 %s', action);
end
end


function m = doInit(o)
if nargin < 1 || isempty(o); o = struct(); end
def = struct('kind','hold','window',10,'podModes',6);
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(o,f{i}) || isempty(o.(f{i})); o.(f{i}) = def.(f{i}); end
end
m = struct('kind',lower(o.kind),'window',o.window,'podModes',o.podModes, ...
           'k',[],'gJ',[],'gdp',[],'J',[],'dp',[],'x',[]);
end


function m = doUpdate(m, k, s)
% Append one TRUE snapshot.  Called only after the truth at iteration k exists.
m.k(end+1)   = k;
m.J(end+1)   = s.J;
m.dp(end+1)  = s.dp;
m.gJ  = [m.gJ,  s.gJ(:)];
m.gdp = [m.gdp, s.gdp(:)];
m.x   = [m.x,   s.x(:)];
if numel(m.k) > m.window
    m.k(1)=[]; m.J(1)=[]; m.dp(1)=[];
    m.gJ(:,1)=[]; m.gdp(:,1)=[]; m.x(:,1)=[];
end
end


function p = doPredict(m, kT, xT)
% Predict at iteration kT for design xT.  The history must NOT already contain
% kT -- a prediction that can see its own answer measures nothing.
assert(isempty(m.k) || m.k(end) < kT, 'predictors:causality', ...
       '历史包含目标迭代 %d，预测将看到自己的答案', kT);
n = numel(m.k);
if n == 0; error('predictors:empty','历史为空'); end

switch m.kind
    case 'hold'
        p.gJ = m.gJ(:,end);  p.gdp = m.gdp(:,end);
        p.J  = m.J(end);     p.dp  = m.dp(end);

    case 'linear'
        p.gJ  = affine(m.k, m.gJ,  kT);
        p.gdp = affine(m.k, m.gdp, kT);
        p.J   = affine(m.k, m.J(:).',  kT);
        p.dp  = affine(m.k, m.dp(:).', kT);

    case 'pod'
        p.gJ  = podPred(m.k, m.gJ,  kT, m.podModes);
        p.gdp = podPred(m.k, m.gdp, kT, m.podModes);
        p.J   = affine(m.k, m.J(:).',  kT);
        p.dp  = affine(m.k, m.dp(:).', kT);

    case 'design'
        % Gradients are held; the VALUES come from a first-order model in the
        % design, which a skipped step can evaluate because it knows xT exactly.
        p.gJ = m.gJ(:,end);  p.gdp = m.gdp(:,end);
        dx   = xT(:) - m.x(:,end);
        p.J  = m.J(end)  + m.gJ(:,end).'  * dx;
        p.dp = m.dp(end) + m.gdp(:,end).' * dx;

    otherwise
        error('predictors:kind','未知预测器 %s', m.kind);
end
end


function v = affine(k, Y, kT)
% Least-squares fit of each row of Y as a + b*k, evaluated at kT.
% With two snapshots this is exact interpolation through them; with one it
% degenerates to hold, which is the correct behaviour rather than an error.
k = k(:);  n = numel(k);
if n == 1; v = Y(:,1); return; end
A = [ones(n,1), k];
C = (A \ Y.').';            % rows: [a b]
v = C(:,1) + C(:,2)*kT;
end


function g = podPred(k, S, kT, r)
% Centred SVD, then each retained coefficient extrapolated affinely in the REAL
% iteration index.  Centring matters: without it the mean is forced through the
% same linear model as the fluctuations.
n = numel(k);
if n < 3; g = affine(k, S, kT); return; end
mu = mean(S, 2);
[U,Sg,V] = svd(S - mu, 'econ');
r = min(r, size(Sg,1));
C = Sg(1:r,1:r)*V(:,1:r).';          % r x n coefficients over time
cT = affine(k, C, kT);
g = mu + U(:,1:r)*cT;
end
