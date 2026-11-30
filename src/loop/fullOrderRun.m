function R = fullOrderRun(x0, FE, o, opt)
% fullOrderRun  P3 full-order optimisation: a true flow + temperature + adjoint
% solve at EVERY design update.  Nothing is predicted or reused.
%
%   R = fullOrderRun(x0, FE, o, opt)
%
%   x0   [NEL x 1] initial design (passive entries are reset)
%   o    problem definition (reference_case)
%   opt  maxIter 1000 · feasTol 1e-3 · stepTol 1e-3 · stepWin 10 · kktTol 1e-2
%        boundTol 1e-6 · diagEvery 10 · verbose 50 · label '' · mma (mmaStep options)
%
%   STOPPING.  The rule registered for P3 (docs/preregistration.md, 2026-09-19
%   09:37:23): stop at the first iterate k where ALL of
%     C1  max(g_V, g_p) <= feasTol           (true values at x_k)
%     C2  the last stepWin rms steps <= stepTol
%     C3  epsKKT <= kktTol                   (kktResidual, lambda from the MMA
%                                             subproblem solved at x_k)
%   hold; the returned design is then x_k itself, whose values come from its own
%   solve.  Otherwise the run spends maxIter solves and returns the LAST EVALUATED
%   iterate, flagged as "budget exhausted".  The objective history is recorded
%   but never used to stop: a flat objective curve is not convergence.
%
%   Every design variable update goes through mmaStep on the ACTIVE entries only;
%   the fixed regions are not design and never enter the subproblem.

def = struct('maxIter',1000,'feasTol',1e-3,'stepTol',1e-3,'stepWin',10, ...
             'kktTol',1e-2,'boundTol',1e-6,'diagEvery',10,'verbose',50,'label','', ...
             'snapEvery',0, 'snapSens',false, ...
             'mma',struct('move',o.move,'cPen',o.cPen,'dPen',1,'warmDual',true, ...
                          'maxCycles',200,'dualTol',1e-10));
if nargin < 4 || isempty(opt); opt = struct(); end
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(opt,f{i}) || isempty(opt.(f{i})); opt.(f{i}) = def.(f{i}); end
end

act = find(FE.active);  n = numel(act);  K = opt.maxIter;
x = setPassive(x0(:), FE);

nanv = nan(K,1);
H = struct('J',nanv,'gV',nanv,'gp',nanv,'V',nanv,'dp',nanv,'lam',nan(K,2),'y',nan(K,2), ...
           'compl',nan(K,2),'dualConv',false(K,1),'cycles',nanv,'linViol',nanv, ...
           'atMove',nanv,'stepRms',nanv,'stepMax',nanv,'kkt',nanv,'grey',nanv, ...
           'PeMax',nanv,'Tmax',nanv,'tSolve',nanv,'tMma',nanv,'c',false(K,3));

% mmaStep warns when its dual hits the sweep cap.  The warning is switched off
% here only because the loop COUNTS those steps itself (H.dualConv) -- a log
% filter once hid thousands of them.
ws = warning('off', 'mmaStep:dualCap');
restoreWarn = onCleanup(@() warning(ws));

% snapEvery > 0 records the PHYSICAL density every snapEvery-th iterate (for the
% animation); snapSens additionally keeps the RHO-SPACE sensitivities of that
% iterate, which is the training data of the N track -- exactly the quantities
% predictors() models, so a learned predictor is comparable to hold/linear/POD
% on the same axis.  Both are off by default and touch nothing else: with
% snapEvery = 0 this loop is the one testP3Loop and testP4Skip compare against.
snapRho = {};  snapK = [];  snapGJ = {};  snapGD = {};

st = [];  conv = false;  kEnd = K;  tRun = tic;
for k = 1:K
    wantD = mod(k-1, opt.diagEvery) == 0;
    a = tic;  E = evalDesign(x, FE, o, wantD);  H.tSolve(k) = toc(a);
    if opt.snapEvery > 0 && mod(k-1, opt.snapEvery) == 0
        snapRho{end+1} = E.rho(:);  snapK(end+1) = k; %#ok<AGROW>
        if opt.snapSens
            snapGJ{end+1} = E.gJr(:);  snapGD{end+1} = E.gdr(:); %#ok<AGROW>
        end
    end
    xa = x(act);
    a = tic;
    [xan, st] = mmaStep(xa, E.J, E.df0(act), E.g, E.dg(:,act), ...
                        zeros(n,1), ones(n,1), st, opt.mma);
    H.tMma(k) = toc(a);
    kkt = kktResidual(xa, E.df0(act), E.dg(:,act), st.lam, opt.boundTol);
    dxa = xan - xa;

    H.J(k) = E.J;  H.gV(k) = E.g(1);  H.gp(k) = E.g(2);  H.V(k) = E.V;  H.dp(k) = E.dp;
    H.lam(k,:) = st.lam(:).';  H.y(k,:) = st.y(:).';  H.compl(k,:) = (st.lam(:).*E.g(:)).';
    H.dualConv(k) = st.dualConverged;  H.cycles(k) = st.cycles;
    H.linViol(k) = st.linViol;  H.atMove(k) = st.atMove;
    H.stepRms(k) = norm(dxa)/sqrt(n);  H.stepMax(k) = max(abs(dxa));
    H.kkt(k) = kkt;  H.grey(k) = E.grey;
    if wantD; H.PeMax(k) = E.D.PeElemMax; H.Tmax(k) = E.D.Tmax; end

    c1 = max(E.g) <= opt.feasTol;
    c2 = k >= opt.stepWin && all(H.stepRms(k-opt.stepWin+1:k) <= opt.stepTol);
    c3 = kkt <= opt.kktTol;
    H.c(k,:) = [c1 c2 c3];

    if opt.verbose > 0 && (k == 1 || mod(k, opt.verbose) == 0)
        fprintf(['  [%s] %4d  J %.5f  gV %+.2e  gp %+.2e  kkt %.2e  step %.1e  ' ...
                 'grey %.3f  lam [%.3g %.3g]  %s\n'], opt.label, k, E.J, E.g(1), E.g(2), ...
                kkt, H.stepRms(k), E.grey, st.lam(1), st.lam(2), flags(H.c(k,:)));
    end
    xEval = x;  EEval = E;
    if c1 && c2 && c3
        conv = true;  kEnd = k;
        break;
    end
    x(act) = xan;
    x = setPassive(x, FE);
end

fn = fieldnames(H);
for i = 1:numel(fn); H.(fn{i}) = H.(fn{i})(1:kEnd,:); end

R = struct();
R.label = opt.label;  R.opt = opt;  R.problem = o;
R.x0 = setPassive(x0(:), FE);
R.x = xEval;  R.rho = EEval.rho;
R.final = struct('J',EEval.J,'dp',EEval.dp,'V',EEval.V,'g',EEval.g,'grey',EEval.grey, ...
                 'kkt',H.kkt(end),'stepRms',H.stepRms(end),'c',H.c(end,:));
R.converged = conv;  R.kEnd = kEnd;  R.nSolve = kEnd;
if ~isempty(snapK)
    if snapK(end) ~= kEnd
        snapRho{end+1} = EEval.rho(:);  snapK(end+1) = kEnd;
        if opt.snapSens; snapGJ{end+1} = EEval.gJr(:);  snapGD{end+1} = EEval.gdr(:); end
    end
    R.snap = struct('k', snapK, 'rho', [snapRho{:}]);
    if opt.snapSens
        R.snap.gJ = [snapGJ{:}];  R.snap.gd = [snapGD{:}];   % rho-space, NEL x nSnap
    end
end
R.mmaState = st;
R.hist = H;
R.nDualCap = nnz(~H.dualConv);
R.tRun = toc(tRun);
R.status = tern(conv, 'converged', 'budget exhausted');
fprintf('  [%s] %s at k = %d: J %.5f  gV %+.2e  gp %+.2e  kkt %.2e  (%.0f s, dual cap %d)\n', ...
        opt.label, R.status, kEnd, EEval.J, EEval.g(1), EEval.g(2), H.kkt(end), R.tRun, R.nDualCap);
end

function s = flags(c)
m = 'C1C2C3';  s = '';
for i = 1:3
    if c(i); s = [s m(2*i-1:2*i) ' ']; else; s = [s '-- ']; end %#ok<AGROW>
end
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
