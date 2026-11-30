function Rep = ns_gate0_report(varargin)
% ns_gate0_report  S line, gate 0: turn the replay records of ns_gate0 into the
% registered quantities and the verdict G0.
%
%   Rep = ns_gate0_report('decision', 'off_Re15.7_m192', ...
%                         'others', {'off_Re1.59_m96','off_Re0.37_m96','on_Re15.7_m192'})
%
%   Registered (docs/preregistration.md, S line 2026-10-08 23:44:00 + S2 protocol):
%     T_step   = T_flow + T_adj + T_rest      (per frame: median over repetitions)
%     best     = argmin over B1..B4 of sum_{k>20} T_step   (pooled over the starts)
%     S(theta) = [T_step(best) - T_step(P(theta)) - t_inf] / T_step(best),  t_inf = 5 ms,
%                P(theta) in the linear-solve mode of best (Newton for B1/B2, chord for B3/B4)
%     B_i      = sum_{k>20} [T_step(best) - T_step(P(0.9)) - t_inf]      per start
%     T_train,min,i = floor(n_i/20) * 20 * t_g     (t_g on the 97x49 node grid, registered)
%     G0       : pooled median_{k>20} S(0.9) >= 10%  AND  median_i B_i >= median_i T_train,min,i
%   T_rest from results/ns/S1_verify.mat (Trest96 / Trest192 by mesh); t_g from
%   results/ns/tg.json.  Everything else is reported, not judged.

p = inputParser;
p.addParameter('decision', 'off_Re15.7_m192');
p.addParameter('others', {});
p.addParameter('dir', fullfile('results','ns','gate0'));
p.addParameter('tInf', 0.005);
p.addParameter('out', 'report');        % report_decision = the early verdict on the decision set alone
p.parse(varargin{:});  q = p.Results;

V = load(fullfile('results','ns','S1_verify.mat'));
tg = jsondecode(fileread(fullfile('results','ns','tg.json')));
tgReg = tg.grids(1).t_g_median_s;   tgFine = tg.grids(2).t_g_median_s;
assert(isequal(tg.grids(1).grid_nodes(:)', [49 97]), 'tg.json 的第一项不是登记的 97×49 网格');

tags = [{q.decision}, q.others(:)'];
Rep = struct('tInf', q.tInf, 't_g', tgReg, 't_g_fine', tgFine, 'sets', {{}});
for it = 1:numel(tags)
    f = fullfile(q.dir, [tags{it} '.mat']);
    if ~exist(f,'file'); fprintf('（缺 %s，跳过）\n', f); continue; end
    L = load(f);  G = L.G;
    switch G.q.mesh
        case 96;  Tr = V.R.Trest96.Trest;
        case 192; Tr = V.R.Trest192.Trest;
        otherwise; error('没有 %d 网格的 T_rest', G.q.mesh);
    end
    A = analyse(G, Tr, q.tInf, tgReg, tgFine, it == 1);
    A.tag = tags{it};  A.isDecision = (it == 1);
    Rep.sets{end+1} = A;
end
fid = fopen(fullfile(q.dir, [q.out '.json']), 'w');  fwrite(fid, jsonencode(Rep));  fclose(fid);
save(fullfile(q.dir, [q.out '.mat']), 'Rep');
fprintf('\nsaved -> %s\n', fullfile(q.dir, [q.out '.json']));
end


function A = analyse(G, Tr, tInf, tgReg, tgFine, isDecision)
st = G.q.strategies;  nS = numel(st);
idx = @(n) find(strcmp(st, n), 1);
fprintf('\n================ %s · Re %.2f · %d×%d · %d 次重复 · T_rest = %.1f ms ================\n', ...
        G.q.set, G.q.Re, G.q.mesh, G.q.mesh/2, G.q.reps, 1e3*Tr);

% pool frames over starts
K = [];  Start = [];  Tst = [];  Flow = [];  nIt = [];  nFact = [];  nSol = [];  conv = [];  chg = [];
adjX = [];  dp = [];  tFlowReps = [];  nF = [];  labels = {};
for i = 1:numel(G.runs)
    r = G.runs{i};  R = r.rec;
    T = median(R.tFlow + R.tAdj, 3, 'omitnan') + Tr;            % nK x nS
    K = [K; r.frames(:)];  Start = [Start; i*ones(numel(r.frames),1)]; %#ok<AGROW>
    Tst = [Tst; T];  Flow = [Flow; median(R.tFlow, 3, 'omitnan')]; %#ok<AGROW>
    nIt = [nIt; R.nIt(:,:,1)];  nFact = [nFact; R.nFact(:,:,1)];  nSol = [nSol; R.nSolve(:,:,1)]; %#ok<AGROW>
    conv = [conv; all(R.conv == 1, 3)];  chg = [chg; any(R.charged == 1, 3)]; %#ok<AGROW>
    adjX = [adjX; R.adjExtra(:,:,1)];  dp = [dp; R.dp(:,:,1)]; %#ok<AGROW>
    tFlowReps = cat(1, tFlowReps, R.tFlow);
    nF(i) = r.nF;  labels{i} = r.label; %#ok<AGROW>
end
late = K > 20;
A = struct();

% ---- timing outliers (the 2026-10-09 08:30:51-08:32:48 suspension shows up here) ----
% a repetition more than 30 s slower than the median of its three is listed; the
% verdict uses the median, which one such repetition does not move
if size(tFlowReps,3) >= 3
    dev = tFlowReps - median(tFlowReps, 3);
    [ri, si, rp] = ind2sub(size(dev), find(dev > 30));
    A.outliers = struct('start', num2cell(Start(ri)), 'k', num2cell(K(ri)), 'strategy', reshape(st(si), [], 1), ...
                        'rep', num2cell(rp), 'excess_s', num2cell(dev(sub2ind(size(dev), ri, si, rp))));
    for o = 1:numel(ri)
        fprintf('计时离群：%s k = %d %s 第 %d 次重复，比三次中位慢 %.0f s（不影响中位数）\n', ...
                labels{Start(ri(o))}, K(ri(o)), st{si(o)}, rp(o), dev(ri(o), si(o), rp(o)));
    end
    if isempty(ri); fprintf('计时离群：无（> 30 s）\n'); end
end

% ---- K-G1: same solution ----
iB0 = idx('B0');
if ~isempty(iB0)
    rel = abs(dp - dp(:,iB0)) ./ abs(dp(:,iB0));
    A.KG1max = max(rel(:), [], 'omitnan');  A.KG1viol = nnz(rel > 1e-9);
    fprintf('K-G1：各策略收敛压降与 B0 的最大相对差 %.2e，超过 1e-9 的 %d 个（须为 0）\n', A.KG1max, A.KG1viol);
end

% ---- per-strategy table ----
fprintf('\n%-7s %10s %9s %8s %8s %8s %7s %7s %8s\n', '策略','ΣT_step(s)','中位(ms)','迭代均','分解均','回代均','失败','伴随补','重复离散');
sumT = nan(1,nS);
for s = 1:nS
    sumT(s) = sum(Tst(late,s));
    spread = median((max(tFlowReps(:,s,:),[],3) - min(tFlowReps(:,s,:),[],3)) ./ median(tFlowReps(:,s,:),3), 'omitnan');
    fprintf('%-7s %10.1f %9.1f %8.2f %8.2f %8.2f %7d %6.0f%% %7.1f%%\n', st{s}, sumT(s), 1e3*median(Tst(late,s)), ...
            mean(nIt(late,s)), mean(nFact(late,s)), mean(nSol(late,s)), nnz(chg(late,s)), ...
            100*mean(adjX(late,s)), 100*spread);
end
A.strategies = st;  A.sumT = sumT;

% ---- strongest conventional baseline ----
bNames = {'B1','B2','B3','B4'};  bi = cellfun(idx, bNames, 'uni', 0);
have = ~cellfun(@isempty, bi);
if ~any(have); fprintf('（没有 B1–B4，不判定）\n'); return; end
bIdx = cell2mat(bi(have));  [~, j] = min(sumT(bIdx));  best = bIdx(j);
modeP = 'PN';  if any(strcmp(st{best}, {'B3','B4'})); modeP = 'PC'; end
fprintf('\n最强常规基线（B1–B4，k > 20 的 ΣT_step 最小）：%s → P(θ) 用 %s\n', st{best}, modeP);
A.best = st{best};  A.modeP = modeP;

% ---- S(theta), both modes, both frame sets ----
thetas = [0.5 0.9 0.99 1];
fprintf('\n%-6s %12s %12s %12s %12s\n', '', 'S 中位 k>20', 'S 中位 k≥3', '另一模式k>20', 'S 均值 k>20');
for th = thetas
    for md = {modeP, otherMode(modeP)}
        s = idx(sprintf('%s%g', md{1}, th));
        if isempty(s); continue; end
        Sv = (Tst(:,best) - Tst(:,s) - tInf) ./ Tst(:,best);
        nm = matlab.lang.makeValidName(sprintf('S_%s_%g', md{1}, th));
        A.(nm) = struct('medLate', median(Sv(late)), 'medAll', median(Sv), 'meanLate', mean(Sv(late)));
    end
    nmP = matlab.lang.makeValidName(sprintf('S_%s_%g', modeP, th));
    if ~isfield(A, nmP); continue; end              % e.g. D-on runs only theta = 0.9
    a = A.(nmP);
    o2 = matlab.lang.makeValidName(sprintf('S_%s_%g', otherMode(modeP), th));
    oth = NaN;  if isfield(A, o2); oth = A.(o2).medLate; end
    fprintf('θ=%-4g %11.2f%% %11.2f%% %11.2f%% %11.2f%%\n', th, 100*a.medLate, 100*a.medAll, 100*oth, 100*a.meanLate);
end

% ---- by phase (first 20% / middle / last 20% of each start's frames) ----
s09 = idx(sprintf('%s0.9', modeP));
S09 = (Tst(:,best) - Tst(:,s09) - tInf) ./ Tst(:,best);
ph = zeros(size(K));
for i = 1:numel(G.runs)
    m = Start == i;  kk = K(m);  fr = (kk - 1) / (nF(i) - 1);
    ph(m) = 1 + (fr > 0.2) + (fr > 0.8);
end
pn = {'前 20%','中段','后 20%'};
fprintf('\nS(0.9) 按阶段（k > 20）：');
for b = 1:3
    m = late & ph == b;
    A.phase(b) = struct('name', pn{b}, 'n', nnz(m), 'medS09', median(S09(m)), ...
                        'nItBest', mean(nIt(m,best)), 'nItP', mean(nIt(m,s09)));
    fprintf('%s %.2f%%（n=%d，迭代 %.2f → %.2f）  ', pn{b}, 100*A.phase(b).medS09, A.phase(b).n, ...
            A.phase(b).nItBest, A.phase(b).nItP);
end
fprintf('\n');

% ---- budget vs minimum training cost ----
Bi = zeros(1,numel(G.runs));  Ti = Bi;  TiF = Bi;
for i = 1:numel(G.runs)
    m = Start == i & late;
    Bi(i) = sum(Tst(m,best) - Tst(m,s09) - tInf);
    Ti(i) = floor(nF(i)/20) * 20 * tgReg;  TiF(i) = floor(nF(i)/20) * 20 * tgFine;
    fprintf('  %s：预算 B = %.2f s，最小训练 T_train,min = %.2f s（t_g %.1f ms；193×97 时 %.2f s）\n', ...
            labels{i}, Bi(i), Ti(i), 1e3*tgReg, TiF(i));
end
A.B = Bi;  A.Ttrain = Ti;  A.TtrainFine = TiF;  A.labels = labels;
A.S09 = median(S09(late));
A.G0cond1 = A.S09 >= 0.10;  A.G0cond2 = median(Bi) >= median(Ti);
A.G0 = A.G0cond1 && A.G0cond2;
A.G0fine = A.G0cond1 && (median(Bi) >= median(TiF));
fprintf('\nS(0.9) 合并中位（k > 20）= %.2f%%（门槛 10%%）：%s；中位 B = %.2f s vs 中位 T_train,min = %.2f s：%s\n', ...
        100*A.S09, yn(A.G0cond1), median(Bi), median(Ti), yn(A.G0cond2));
if isDecision
    fprintf('==> G0（判定集）：%s　（若用 193×97 的 t_g：%s）\n', ...
            tern(A.G0, '通过', '不通过'), tern(A.G0fine, '通过', '不通过'));
end

% ---- per-operation unit costs (for the write-up) ----
R1 = G.runs{1}.rec;
A.unit = struct('asmA', median(R1.tAsmA(:),'omitnan'), ...
                'asmJ', median(R1.tAsmJ(:)./R1.nFact(:), 'omitnan'), ...
                'fact', median(R1.tFact(:)./R1.nFact(:), 'omitnan'), ...
                'solve', median(R1.tSolve(:)./R1.nSolve(:), 'omitnan'), ...
                'res', median(R1.tRes(:)./R1.nRes(:), 'omitnan'));
fprintf('单位耗时（%s，中位）：A 组装 %.1f ms，J 组装 %.1f ms，LU %.1f ms，回代 %.1f ms，残差 %.1f ms\n', ...
        labels{1}, 1e3*A.unit.asmA, 1e3*A.unit.asmJ, 1e3*A.unit.fact, 1e3*A.unit.solve, 1e3*A.unit.res);
A.Re = G.q.Re;  A.mesh = G.q.mesh;  A.set = G.q.set;  A.reps = G.q.reps;  A.Trest = Tr;
A.nFramesLate = nnz(late);
end

function m = otherMode(m); if strcmp(m,'PN'); m = 'PC'; else; m = 'PN'; end; end
function s = yn(b); if b; s = '满足'; else; s = '不满足'; end; end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
