function G = ns_gate0(varargin)
% ns_gate0  S line, stage S2 (gate 0): replay stored design sequences through
% the Navier-Stokes solver with every initial-guess / linear-solve strategy, and
% record what each one costs.  No ML, no adjoint, no optimisation.
%
%   G = ns_gate0('Re', 15.7, 'mesh', 192)                 % D-off, 3 repetitions
%   G = ns_gate0('Re', 1.59, 'mesh', 96, 'reps', 1)
%   G = ns_gate0('Re', 15.7, 'mesh', 192, 'set', 'on', 'stride', 4, 'reps', 1, ...
%                'strategies', {'B1','B3','B4','PN0.9','PC0.9'})
%
%   Registered: docs/preregistration.md, S line (2026-10-08 23:44:00) and the S2
%   run protocol appended before this was first run.  Analysis: ns_gate0_report.
%
%   PER-FRAME INDEPENDENCE.  A reference pass first solves every frame to the
%   registered tolerance (frame 1 from Stokes, frame k from frame k-1).  Each
%   strategy's inputs at frame k are then built from reference states:
%     B0     Stokes solution of design k (solved inside, counted)      Newton
%     B1     u_{k-1}                                                   Newton
%     B2     2 u_{k-1} - u_{k-2}                                       Newton
%     B3     u_{k-1}                       chord on LU of J(gamma_{k-1}, u_{k-1})
%     B4     2 u_{k-1} - u_{k-2}           chord, same matrix
%     PN<t>  u_{k-1} + t (u_k - u_{k-1})                               Newton
%     PC<t>  same guess                    chord, same matrix
%   The LU of J(gamma_{k-1}, u_{k-1}) is the factorisation the previous
%   optimisation step's adjoint left behind, so making it is NOT charged to frame
%   k (registered).  Every run asks nsSolve for an adjoint-ready factorisation
%   at the end (ensureAdj), so T_adj is measured where it is not free.
%
%   TIMING.  Fixed threads, strictly serial, strategy order rotated per frame and
%   per repetition.  A failed solve is charged its own time plus the B0 time of
%   the same frame and repetition (registered).
%
%   Output: results/ns/gate0/<tag>.mat with struct G (per frame x strategy x rep).

p = inputParser;
p.addParameter('Re', 15.7);
p.addParameter('mesh', 192);
p.addParameter('set', 'off');
p.addParameter('starts', {'I1','I2','I3','I4'});
p.addParameter('reps', 3);
p.addParameter('stride', 1);
p.addParameter('kMin', 3);
p.addParameter('strategies', {'B0','B1','B2','B3','B4', ...
                              'PN0.5','PN0.9','PN0.99','PN1','PC0.5','PC0.9','PC0.99','PC1'});
p.addParameter('threads', 3);
p.addParameter('outDir', fullfile('results','ns','gate0'));
p.addParameter('tag', '');
p.addParameter('maxFrames', Inf);                 % development only
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
if isempty(q.tag); q.tag = sprintf('%s_Re%g_m%d', q.set, q.Re, q.mesh); end

o  = reference_case(q.mesh);
FE = abSetupThermofluid(o);  FE.rhoF = 9*q.Re;
fct = q.mesh/96;
nS = numel(q.strategies);
fprintf('\n########## S2 关口 0 · %s · Re %.2f（ρ_f = %.2f）· %d×%d · %d 次重复 · %d 线程 · %s ##########\n', ...
        q.set, q.Re, FE.rhoF, FE.nelx, FE.nely, q.reps, q.threads, datestr(now,'yyyy-mm-dd HH:MM:SS'));
fprintf('策略：%s\n', strjoin(q.strategies, ' '));

G = struct('q', q, 'runs', {{}}, 'date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
           'version', strtrim(fileread('VERSION')));
for si = 1:numel(q.starts)
    lab = q.starts{si};
    [Rr, meta] = nsLoadFrames(lab, q.set, fct);
    nF = min(size(Rr,2), q.maxFrames);
    rhoAt = @(k) reshape(Rr(:,k), FE.nely, FE.nelx);

    %% ---- reference pass ----
    tr = tic;
    Uref = zeros(FE.ndof, nF);  ref = struct('dp',zeros(1,nF),'nIt',zeros(1,nF),'ReCell',zeros(1,nF),'r',zeros(1,nF));
    for k = 1:nF
        if k == 1; op = struct('init','stokes'); else; op = struct('init','given','U0',Uref(:,k-1)); end
        [U, S] = nsSolve(rhoAt(k), FE, op);
        assert(S.converged, 'ns_gate0:ref', '%s 第 %d 帧参考解未收敛（%s）', lab, k, S.fail);
        Uref(:,k) = U;  ref.dp(k) = S.dp;  ref.nIt(k) = S.nIt;  ref.r(k) = S.rFinal;
        ref.ReCell(k) = nsCellRe(U, rhoAt(k), FE);
    end
    fprintf('\n[%s] 参考解 %d 帧，用时 %.0f s；最大单元 Re %.3f；输入 %s（sha256 %s…）\n', ...
            lab, nF, toc(tr), max(ref.ReCell), meta.file, meta.sha256(1:12));

    %% ---- strategy pass ----
    frames = q.kMin:q.stride:nF;  nK = numel(frames);
    Z = nan(nK, nS, q.reps);
    Rec = struct('tFlow',Z,'tAdj',Z,'tTotal',Z,'nIt',Z,'nFact',Z,'nSolve',Z,'nRes',Z,'nReject',Z, ...
                 'conv',Z,'adjExtra',Z,'dp',Z,'charged',Z, ...
                 'tAsmA',Z,'tAsmJ',Z,'tFact',Z,'tSolve',Z,'tRes',Z,'tStokes',Z);
    ts = tic;
    for kk = 1:nK
        k = frames(kk);  rho = rhoAt(k);
        % previous step's adjoint factorisation (not charged to this frame)
        Mprev = factorJ(rhoAt(k-1), Uref(:,k-1), FE);
        u1 = Uref(:,k-1);  u2 = 2*Uref(:,k-1) - Uref(:,k-2);  uk = Uref(:,k);
        for rep = 1:q.reps
            order = circshift(1:nS, -(mod(kk + rep - 2, nS)));
            tB0 = NaN;  pend = [];
            for s = order
                op = stratOpt(q.strategies{s}, u1, u2, uk, Mprev);
                [~, S] = nsSolve(rho, FE, op);
                Rec.tTotal(kk,s,rep) = S.t.total;
                Rec.tAdj(kk,s,rep)   = S.t.adj;
                Rec.tFlow(kk,s,rep)  = S.t.total - S.t.adj;
                Rec.nIt(kk,s,rep) = S.nIt;  Rec.nFact(kk,s,rep) = S.nFact;  Rec.nSolve(kk,s,rep) = S.nSolve;
                Rec.nRes(kk,s,rep) = S.nRes;  Rec.nReject(kk,s,rep) = S.nReject;
                Rec.conv(kk,s,rep) = S.converged;  Rec.adjExtra(kk,s,rep) = S.adjExtra;  Rec.dp(kk,s,rep) = S.dp;
                Rec.tAsmA(kk,s,rep) = S.t.asmA;  Rec.tAsmJ(kk,s,rep) = S.t.asmJ;  Rec.tFact(kk,s,rep) = S.t.fact;
                Rec.tSolve(kk,s,rep) = S.t.solve;  Rec.tRes(kk,s,rep) = S.t.res;  Rec.tStokes(kk,s,rep) = S.t.stokes;
                Rec.charged(kk,s,rep) = 0;
                if strcmp(q.strategies{s}, 'B0'); tB0 = S.t.total; end
                if ~S.converged; pend(end+1) = s; end %#ok<AGROW>
            end
            for s = pend          % registered failure charge: own time + this frame's B0
                if isnan(tB0)
                    [~, S0] = nsSolve(rho, FE, struct('init','stokes'));  tB0 = S0.t.total;
                end
                Rec.charged(kk,s,rep) = 1;
                Rec.tFlow(kk,s,rep) = Rec.tTotal(kk,s,rep) + tB0;  Rec.tAdj(kk,s,rep) = 0;
            end
        end
        if mod(kk, 50) == 0 || kk == nK
            el = toc(ts);
            fprintf('  [%s] 帧 %d/%d（k = %d），已用 %.0f s，预计还需 %.0f s\n', lab, kk, nK, k, el, el/kk*(nK-kk));
        end
    end
    rr = struct('label',lab,'nF',nF,'frames',frames,'ref',ref,'rec',Rec,'meta',meta,'tStrategies',toc(ts));
    G.runs{end+1} = rr;
    save(fullfile(q.outDir, [q.tag '.mat']), 'G', '-v7.3');      % checkpoint after every start
    fprintf('[%s] 完成，策略重放用时 %.0f s，已存 %s\n', lab, toc(ts), fullfile(q.outDir, [q.tag '.mat']));
end
src = {'ns_gate0','nsSolve','nsConvection','nsQuad','nsLoadFrames','nsCellRe','brinkmanAssembly', ...
       'abSetupThermofluid','abSetupStokes','reference_case'};
G.provenance = struct('files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)}, ...
                      'matlab', version, 'threads', maxNumCompThreads);
G.dateEnd = datestr(now,'yyyy-mm-dd HH:MM:SS');
save(fullfile(q.outDir, [q.tag '.mat']), 'G', '-v7.3');
fprintf('\n全部完成 %s -> %s\n', G.dateEnd, fullfile(q.outDir, [q.tag '.mat']));
end


function M = factorJ(rho, U, FE)
A = brinkmanAssembly(rho, FE);  A = (A+A')/2;
if FE.rhoF ~= 0
    [~, C] = nsConvection(U, FE);  A = A + FE.rhoF*C;
end
fd = FE.freedofs;
M = struct('dec', decomposition(A(fd,fd), 'lu'));
end

function op = stratOpt(name, u1, u2, uk, Mprev)
op = struct('ensureAdj', true);
switch name
    case 'B0'; op.init = 'stokes';
    case 'B1'; op.init = 'given';  op.U0 = u1;
    case 'B2'; op.init = 'given';  op.U0 = u2;
    case 'B3'; op.init = 'given';  op.U0 = u1;  op.mode = 'chord';  op.M = Mprev;
    case 'B4'; op.init = 'given';  op.U0 = u2;  op.mode = 'chord';  op.M = Mprev;
    otherwise
        th = str2double(name(3:end));
        assert(~isnan(th) && any(strcmp(name(1:2), {'PN','PC'})), 'ns_gate0:strategy', '未知策略 %s', name);
        op.init = 'given';  op.U0 = u1 + th*(uk - u1);
        if name(2) == 'C'; op.mode = 'chord';  op.M = Mprev; end
end
end
