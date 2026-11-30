function R = skipRun(x0, FE, o, opt)
% skipRun  P4: optimisation in which some design updates use a CHEAP method
% instead of the full coupled solve.  'F' (every step true) is the reference.
%
%   R = skipRun(x0, FE, o, opt)
%
%   opt.method   'F'            full solve at every step (= fullOrderRun)
%                'H' 'L' 'P'    hold / linear-in-k / POD extrapolation of the rho-space
%                               sensitivities AND of dp, from true snapshots only
%                'AH' 'AL' 'AP' route A': flow, dp and g_dp solved exactly at every
%                               step ('flowdp'); only the objective sensitivity is
%                               held / extrapolated
%                'HT'           (P5) held sensitivities, dp VALUE by a first-order
%                               Taylor model in rho: dp_j + g_dp,j'(rho_k - rho_j)
%   opt.trig     (P5) struct margin / drift / kkt, NaN = off.  A would-be skipped
%                step becomes a true solve if the predicted g_p >= -margin, or if the
%                rms change of rho since the last true step exceeds drift; once a
%                true step has eps_KKT <= kkt, every later step is true (endgame).
%   opt.moveSkip (P5) move limit at skipped steps, NaN = the run's move limit
%   opt.dpBackoff (experiment B, registered 2026-10-17 13:06:11) constraint
%                back-off at SKIPPED steps only: the optimiser is given
%                g_p = dp_pred/((1 - m) dpMax) - 1 and the matching gradient, so a
%                predicted pressure drop that under-estimates the truth by up to m
%                still keeps the true design inside the limit.  Scalar m in [0, 1),
%                or 'adaptive': m_k = 95 % quantile of max(0, -corrErr) over the
%                true steps seen so far (0 until the first observation, capped at
%                0.5).  True steps, the stopping rule and every recorded error use
%                the ORIGINAL dpMax.  m = 0 (default) leaves the code path untouched.
%                The m used at each step is in hist.mBack (0 at true steps).
%   opt.dpBackoffTrue (experiment B', registered 2026-10-17 13:45:52) false by
%                default.  true: the tightened limit (1 - m) dpMax is used at EVERY
%                step, true steps included, so the whole run solves the more
%                conservative problem  min J  s.t. dp <= (1 - m) dpMax ; C1 and C3
%                are judged on that problem, and since v1.8.1 so is the fixed-budget
%                polish (it used the original dpMax before).  g_p and its gradient are computed
%                exactly as evalDesign would with dpMax replaced (bit for bit), the
%                network inputs keep the original dpMax.  hist.gpOrig records g_p
%                under the ORIGINAL limit at true steps (recorded only).
%   At every true step after warm-up the prediction the history WOULD have made is
%   compared with the truth (corrErr, the relative dp error) -- recorded only.
%   opt.warmup 20, opt.period 4    true solves at k <= warmup, then at every
%                                  period-th step (mod(k - warmup, period) == 0)
%   opt.maxIter 600, opt.checkpoints [150 300]
%   opt.diag false   DIAGNOSTIC mode: at every step the truth is also computed
%                    and compared with the prediction, but never given to the
%                    optimiser or to the history -- the trajectory must stay
%                    bit-identical to the performance run (checked via R.hist.xsum)
%   opt.jStar, opt.qual    measurement only (time to reach J <= jStar(1+q), feasible);
%                          NOTHING in the algorithm reads them
%   stopping: the P3 rule (C1 feasible, C2 steps, C3 KKT), checked at TRUE steps only,
%   because only there are the constraint values and gradients known
%
%   TIMING.  Every iteration is timed as a whole (tIter) and in non-overlapping
%   parts: tPhys (the physics call; itemised by physThermofluidSens in tParts),
%   tChain (filter / projection / volume), tPred (predictor update + predict),
%   tMma, tKkt.  The residual tIter - sum(parts) is kept, not absorbed: the P4
%   cost closure is judged on it.

def = struct('method','F','warmup',20,'period',4,'maxIter',600,'checkpoints',[150 300], ...
             'diag',false,'jStar',NaN,'qual',[0.01 0.001],'window',10,'podModes',6, ...
             'feasTol',1e-3,'stepTol',1e-3,'stepWin',10,'kktTol',1e-2,'boundTol',1e-6, ...
             'maxPolish',50,'verbose',100,'label','', ...
             'mma',struct('move',o.move,'cPen',o.cPen,'dPen',1,'warmDual',true, ...
                          'maxCycles',200,'dualTol',1e-10), ...
             'trig',struct('margin',NaN,'kkt',NaN,'drift',NaN),'moveSkip',NaN, ...
             'snapEvery',0,'snapSens',false,'nn',[],'nnMix','','dpBackoff',0,'dpBackoffTrue',false);
if nargin < 4 || isempty(opt); opt = struct(); end
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(opt,f{i}) || isempty(opt.(f{i})); opt.(f{i}) = def.(f{i}); end
end
for g = {'margin','kkt','drift'}
    if ~isfield(opt.trig, g{1}) || isempty(opt.trig.(g{1})); opt.trig.(g{1}) = NaN; end
end
meth = upper(opt.method);
assert(any(strcmp(meth, {'F','H','L','P','AH','AL','AP','HT','NN','ANN'})), 'skipRun:method', '未知方法 %s', meth);
isF = strcmp(meth, 'F');
flowExact = any(strcmp(meth, {'AH','AL','AP','ANN'}));
% NN / ANN (N track): the learned predictor.  Its history container is 'hold',
% which is exactly "the last true step" -- all nnPredict needs.  NN skips the
% whole physics (like H); ANN keeps the flow and dp exact (like A').
isNN = any(strcmp(meth, {'NN','ANN'}));
kinds = struct('H','hold','L','linear','P','pod','T','design','N','hold');
if ~isF; kind = kinds.(meth(end)); else; kind = 'hold'; end
nnCtx = [];
if isNN
    assert(isstruct(opt.nn) && isfield(opt.nn,'weights'), 'skipRun:nn', '方法 %s 需要 opt.nn.weights 与 opt.nn.base', meth);
    nnCtx = nnBridge(opt.nn.weights, opt.nn.base);
end
trg = opt.trig;
useMargin = ~isnan(trg.margin);
useDrift  = ~isnan(trg.drift) && isfinite(trg.drift);
useEnd    = ~isnan(trg.kkt);
mmaSkip = opt.mma;
if ~isnan(opt.moveSkip); mmaSkip.move = opt.moveSkip; end
% constraint back-off (experiment B): fixed m, or 'adaptive' from corrErr
boAdaptive = ischar(opt.dpBackoff) || isstring(opt.dpBackoff);
if boAdaptive
    assert(strcmpi(char(opt.dpBackoff), 'adaptive'), 'skipRun:dpBackoff', 'dpBackoff 只接受数值或 ''adaptive''');
    boFixed = 0;
else
    boFixed = opt.dpBackoff;
    assert(isscalar(boFixed) && isnumeric(boFixed) && boFixed >= 0 && boFixed < 1, 'skipRun:dpBackoff', ...
           'dpBackoff 须在 [0, 1) 内');
end
useBackoff = boAdaptive || boFixed > 0;
useBackoffTrue = logical(opt.dpBackoffTrue);
if useBackoffTrue
    assert(useBackoff, 'skipRun:dpBackoffTrue', 'dpBackoffTrue 需要 dpBackoff > 0 或 ''adaptive''');
end

act = find(FE.active);  n = numel(act);  K = opt.maxIter;
x = setPassive(x0(:), FE);
wsum = sin((1:n).' * 0.7);                        % fixed weights for the trajectory checksum
partNames = {'asmFlow','factFlow','solveFlow','asmTherm','solveTherm','adjTherm', ...
             'coupSrc','adjFlow','grad','gradDp','residual'};

nanv = nan(K,1);
H = struct('isTrue',false(K,1),'J',nanv,'gV',nanv,'gp',nanv,'V',nanv,'dp',nanv, ...
           'lam',nan(K,2),'y',nan(K,2),'dualConv',false(K,1),'cycles',nanv,'linViol',nanv, ...
           'atMove',nanv,'stepRms',nanv,'stepMax',nanv,'kkt',nanv,'grey',nanv,'PeMax',nanv, ...
           'c',false(K,3),'xsum',nan(K,3), ...
           'tIter',nanv,'tPhys',nanv,'tChain',nanv,'tPred',nanv,'tMma',nanv,'tKkt',nanv, ...
           'tParts',nan(K,numel(partNames)), ...
           'trig',zeros(K,1,'int8'),'drift',nanv,'gpPred',nanv,'corrErr',nanv,'mBack',zeros(K,1),'gpOrig',nanv);
if opt.diag
    H.err = struct('cosJ',nanv,'relJ',nanv,'cosDp',nanv,'relDp',nanv,'dpRel',nanv, ...
                   'gpPred',nanv,'gpTrue',nanv,'Jtrue',nanv);
end

ws = warning('off', 'mmaStep:dualCap');
restoreWarn = onCleanup(@() warning(ws));

m = predictors('init', struct('kind',kind,'window',opt.window,'podModes',opt.podModes));
st = [];  conv = false;  kEnd = K;
ckp = struct('B',num2cell(opt.checkpoints),'x',[],'st',[],'k',[],'tCum',[]);
qualK = nan(1, numel(opt.qual));
endgame = false;  rhoLast = [];
snapRho = {};  snapK = [];  snapT = false(1,0);  snapGJ = {};  snapGD = {};
tRun = tic;

for k = 1:K
    tI = tic;
    sched = isF || k <= opt.warmup || mod(k - opt.warmup, opt.period) == 0;
    isTrue = sched || endgame;
    if endgame && ~sched; H.trig(k) = 3; end
    xa = x(act);
    H.xsum(k,:) = [sum(xa), sum(xa.^2), wsum.'*xa];
    tPred = 0;

    if ~isTrue
        % a would-be skipped step: predict from the history (which cannot contain
        % k), then let the triggers decide whether to pay for the truth instead
        a = tic;
        rhoK = abFilter(setPassive(x, FE), FE);
        p = predictors('predict', m, k, rhoK(:));
        if isNN; p = nnPredict(m, k, rhoK(:), FE, o, p, nnCtx); end   % inference is timed here
        tPred = toc(a);
        H.gpPred(k) = p.dp/o.dpMax - 1;
        if ~isempty(rhoLast); H.drift(k) = norm(rhoK(act) - rhoLast(act))/sqrt(n); end
        if useMargin && H.gpPred(k) >= -trg.margin
            isTrue = true;  H.trig(k) = 1;
        elseif useDrift && H.drift(k) > trg.drift
            isTrue = true;  H.trig(k) = 2;
        end
    end

    Et = [];
    if isTrue
        E = evalDesign(x, FE, o, true);
        if ~isF && k > opt.warmup && numel(m.k) > 0
            % predict FIRST (from history that does not contain k), then compare:
            % the historical correction error (recorded, never used)
            a = tic;
            pT = predictors('predict', m, k, E.rho(:));
            if isNN; pT = nnPredict(m, k, E.rho(:), FE, o, pT, nnCtx); end
            tPred = tPred + toc(a);
            H.corrErr(k) = (pT.dp - E.dp)/E.dp;
            if opt.diag; recordErr(k, pT, E, x); end
        end
        a = tic;
        if ~isF
            m = predictors('update', m, k, struct('gJ',E.gJr,'gdp',E.gdr,'J',E.J,'dp',E.dp, ...
                                               'x',E.rho(:)));
        end
        tPred = tPred + toc(a);
        rhoLast = E.rho(:);
        H.PeMax(k) = E.D.PeElemMax;
        if useBackoffTrue
            % EXPERIMENT B': the true step solves the tightened problem as well
            H.gpOrig(k) = E.g(2);
            mk = backoffM(k);
            if mk > 0; E = tighten(E, mk);  H.mBack(k) = mk; end
        end
    else
        if isNN && ~isempty(opt.nnMix)
            % MECHANISM CONTROLS (diagnostic only, registered 2026-10-03 15:06:13).
            % NN keeps the dp GRADIENT held while ANN restores dp value AND
            % gradient, so NN vs ANN cannot say which of the two binds.  Here one
            % of them is replaced by its exact value:
            %   'A'  exact dp VALUE,    held dp gradient
            %   'B'  exact dp GRADIENT, network dp value
            % The extra exact solve is NOT a cost anyone could avoid -- no
            % speed-up may be read from these runs.
            Ex = evalDesign(x, FE, o);
            switch opt.nnMix
                case 'A';  p.dp  = Ex.dp;
                case 'B';  p.gdp = Ex.gdr;
                otherwise; error('skipRun:nnMix', '未知的 nnMix %s', opt.nnMix);
            end
        end
        E = evalPredicted(x, FE, o, p, flowExact);
        if opt.diag
            Et = evalDesign(x, FE, o);            % the truth: compared, never used
            recordErr(k, p, Et, x, E);           % errors on the ORIGINAL scale, before any back-off
        end
        if useBackoff
            % EXPERIMENT B: tighten the pressure-drop limit the optimiser sees at
            % this skipped step.  Only g_p and its gradient change; the predicted
            % dp itself, the objective sensitivity and the volume constraint do
            % not.  The true step that follows uses dpMax again.
            mk = backoffM(k);
            if mk > 0
                if useBackoffTrue
                    E = tighten(E, mk);                 % B': same arithmetic as the true step
                else
                    dpEff = (1 - mk)*o.dpMax;           % B (as run 2026-10-17 13:13-13:38)
                    E.g(2) = E.dp/dpEff - 1;
                    E.dg(2,:) = E.dg(2,:)*(o.dpMax/dpEff);
                end
                H.mBack(k) = mk;
            end
        end
    end
    % ON-POLICY SNAPSHOT (N track).  The states a skipping run creates are NOT the
    % states the full-order run visits -- measured 2026-09-20: the rms step is
    % 3-4x larger here and the design leaves the pressure-drop boundary, which is
    % why hold looks perfect on full-order data (cos 1.0000) and poor here (0.913).
    % Training data for a learned predictor must therefore come from THIS
    % distribution.  Off by default; with diag on, the truth at a skipped step is
    % Et, so every step can carry a (state, truth) pair.
    if opt.snapEvery > 0 && mod(k-1, opt.snapEvery) == 0 && (isTrue || opt.diag)
        Etr = E;  if ~isTrue; Etr = Et; end
        snapRho{end+1} = E.rho(:);  snapK(end+1) = k;  snapT(end+1) = isTrue; %#ok<AGROW>
        if opt.snapSens
            snapGJ{end+1} = Etr.gJr(:);  snapGD{end+1} = Etr.gdr(:); %#ok<AGROW>
        end
    end
    H.tPhys(k) = E.tPhys;  H.tChain(k) = E.tChain;  H.tPred(k) = tPred;
    if ~isempty(E.D) && isfield(E.D,'t')
        for i = 1:numel(partNames)
            if isfield(E.D.t, partNames{i}); H.tParts(k,i) = E.D.t.(partNames{i}); end
        end
    end

    a = tic;
    if isTrue; mmaOpt = opt.mma; else; mmaOpt = mmaSkip; end
    [xan, st] = mmaStep(xa, E.J, E.df0(act), E.g, E.dg(:,act), zeros(n,1), ones(n,1), st, mmaOpt);
    H.tMma(k) = toc(a);

    a = tic;
    if isTrue
        H.kkt(k) = kktResidual(xa, E.df0(act), E.dg(:,act), st.lam, opt.boundTol);
        if useEnd && H.kkt(k) <= trg.kkt; endgame = true; end
    end
    H.tKkt(k) = toc(a);

    dxa = xan - xa;
    H.isTrue(k) = isTrue;
    H.J(k) = E.J;  H.gV(k) = E.g(1);  H.gp(k) = E.g(2);  H.V(k) = E.V;  H.dp(k) = E.dp;
    H.lam(k,:) = st.lam(:).';  H.y(k,:) = st.y(:).';
    H.dualConv(k) = st.dualConverged;  H.cycles(k) = st.cycles;
    H.linViol(k) = st.linViol;  H.atMove(k) = st.atMove;
    H.stepRms(k) = norm(dxa)/sqrt(n);  H.stepMax(k) = max(abs(dxa));
    H.grey(k) = E.grey;

    stop = false;
    if isTrue
        c1 = max(E.g) <= opt.feasTol;
        c2 = k >= opt.stepWin && all(H.stepRms(k-opt.stepWin+1:k) <= opt.stepTol);
        c3 = H.kkt(k) <= opt.kktTol;
        H.c(k,:) = [c1 c2 c3];
        stop = c1 && c2 && c3;
        % measurement only: first true step meeting each quality level
        for q = 1:numel(opt.qual)
            if isnan(qualK(q)) && c1 && E.J <= opt.jStar*(1 + opt.qual(q)); qualK(q) = k; end
        end
    end
    if stop
        conv = true;  kEnd = k;  xEval = x;  EEval = E;
    else
        x(act) = xan;
        x = setPassive(x, FE);
    end
    H.tIter(k) = toc(tI);

    for c = 1:numel(ckp)
        if k == ckp(c).B && ~stop
            ckp(c).x = x;  ckp(c).st = st;  ckp(c).k = k;  ckp(c).tCum = sum(H.tIter(1:k));
        end
    end
    if opt.verbose > 0 && (k == 1 || mod(k, opt.verbose) == 0 || stop)
        fprintf('  [%s %s] %4d %s J %.5f gV %+.2e gp %+.2e kkt %.2e step %.1e\n', opt.label, meth, k, ...
                tern(isTrue,'T','p'), E.J, E.g(1), E.g(2), H.kkt(k), H.stepRms(k));
    end
    if stop; break; end
end
tLoop = toc(tRun);

fn = fieldnames(H);
for i = 1:numel(fn)
    if isstruct(H.(fn{i}))
        g = fieldnames(H.(fn{i}));
        for j = 1:numel(g); H.(fn{i}).(g{j}) = H.(fn{i}).(g{j})(1:kEnd,:); end
    else
        H.(fn{i}) = H.(fn{i})(1:kEnd,:);
    end
end
tCum = cumsum(H.tIter);

R = struct('label',opt.label,'method',meth,'opt',opt,'problem',o,'converged',conv,'kEnd',kEnd);
R.hist = H;  R.tLoop = tLoop;
R.nTrue = nnz(H.isTrue);  R.nSkip = kEnd - R.nTrue;
R.nTrig = [nnz(H.trig == 1), nnz(H.trig == 2), nnz(H.trig == 3)];   % margin, drift, endgame
R.trig = trg;
R.nFlow = R.nTrue + flowExact*R.nSkip;             % flow solves (A' solves flow every step)
if isNN   % provenance of the learned predictor (the Python handle itself cannot be saved)
    R.nn = struct('key',nnCtx.key,'sha256',nnCtx.sha256,'torch',nnCtx.torch, ...
                  'weights',nnCtx.weights,'base',nnCtx.base);
end
if ~isempty(snapK)
    R.snap = struct('k', snapK, 'isTrue', snapT, 'rho', [snapRho{:}]);
    if opt.snapSens; R.snap.gJ = [snapGJ{:}];  R.snap.gd = [snapGD{:}]; end   % TRUE, rho-space
end
R.nDualCap = nnz(~H.dualConv);
if conv
    R.final = struct('J',EEval.J,'dp',EEval.dp,'V',EEval.V,'g',EEval.g,'k',kEnd,'tCum',tCum(end));
    R.xFinal = xEval;
else
    R.final = struct('J',NaN,'dp',NaN,'V',NaN,'g',[NaN;NaN],'k',kEnd,'tCum',tCum(end));
    R.xFinal = x;
end
R.qual = struct('q',opt.qual,'k',qualK,'tCum',arrayfun(@(kk) tq(kk, tCum), qualK));

% ---- fixed-budget checkpoints: verify (true solve) and polish, both timed ----
R.budget = struct('B',{},'k',{},'tRun',{},'tFinal',{},'nPol',{},'ok',{},'J',{},'g',{},'polished',{});
for c = 1:numel(ckp)
    B = ckp(c).B;
    if conv && kEnd <= B
        % stopped by the rule before the budget: the converged design, already
        % verified by its own true solve, is the answer; nothing more is spent
        R.budget(end+1) = struct('B',B,'k',kEnd,'tRun',tCum(end),'tFinal',0,'nPol',0,'ok',true, ...
                                 'J',EEval.J,'g',EEval.g,'polished',false);
        continue;
    end
    if isempty(ckp(c).x); continue; end            % run ended (converged) earlier: handled above
    oPol = o;                                       % B': polish the same tightened problem the run solved
    if useBackoffTrue; oPol.dpMax = (1 - backoffM(ckp(c).k))*o.dpMax; end
    a = tic;
    [xp, ~, out] = polishToFeasible(ckp(c).x, ckp(c).st, FE, oPol, opt.mma, opt.maxPolish, opt.feasTol, 1);
    tF = toc(a);
    R.budget(end+1) = struct('B',B,'k',ckp(c).k,'tRun',ckp(c).tCum,'tFinal',tF,'nPol',out.nPol, ...
                             'ok',out.ok,'J',out.J,'g',[out.cV; out.cDp],'polished',out.nPol > 1); %#ok<AGROW>
    R.budgetX{c} = xp;
end

fprintf('  [%s %s] %s k=%d  真实求解 %d  跳过 %d  J %.5f  %.0f s\n', opt.label, meth, ...
        tern(conv,'收敛','未收敛'), kEnd, R.nTrue, R.nSkip, R.final.J, tCum(end));

    function mk = backoffM(kk)
        % the back-off at step kk: fixed, or the 95 % quantile of the under-
        % prediction seen at the TRUE steps before kk (corrErr), capped at 0.5
        if boAdaptive
            obs = H.corrErr(1:kk-1);  obs = obs(~isnan(obs));
            if isempty(obs); mk = 0; else; mk = min(0.5, quantile(max(0, -obs), 0.95)); end
        else
            mk = boFixed;
        end
    end

    function Ec = tighten(Ec, mk)
        % g_p and its gradient for the limit (1 - mk) dpMax, with exactly the
        % arithmetic evalDesign / evalPredicted use for dpMax (bit for bit)
        dpEff = (1 - mk)*o.dpMax;
        Ec.g(2) = Ec.dp/dpEff - 1;
        Ec.dg(2,:) = abFilterGrad(Ec.gdr(:), FE, Ec.x).'/dpEff;
    end

    function recordErr(kk, p, Et, xx, Ep)
        % prediction vs truth at the SAME design; nothing here flows back
        if nargin < 5
            Ep = struct('df0', abFilterGrad(p.gJ(:), FE, xx), 'dp', p.dp, ...
                        'dg', [zeros(1,FE.NEL); (abFilterGrad(p.gdp(:), FE, xx)/o.dpMax).']);
            Ep.g = [NaN; p.dp/o.dpMax - 1];
        end
        gT = Et.df0(act);  gP = Ep.df0(act);
        dT = Et.dg(2,act).'; dP = Ep.dg(2,act).';
        H.err.cosJ(kk)  = (gP.'*gT)/max(norm(gP)*norm(gT), realmin);
        H.err.relJ(kk)  = norm(gP - gT)/max(norm(gT), realmin);
        H.err.cosDp(kk) = (dP.'*dT)/max(norm(dP)*norm(dT), realmin);
        H.err.relDp(kk) = norm(dP - dT)/max(norm(dT), realmin);
        H.err.dpRel(kk) = (Ep.dp - Et.dp)/Et.dp;
        H.err.gpPred(kk) = Ep.dp/o.dpMax - 1;
        H.err.gpTrue(kk) = Et.g(2);
        H.err.Jtrue(kk) = Et.J;
    end
end

function t = tq(k, tCum)
if isnan(k); t = NaN; else; t = tCum(k); end
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
