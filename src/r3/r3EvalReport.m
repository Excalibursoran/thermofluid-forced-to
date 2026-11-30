function R = r3EvalReport(outDir)
% r3EvalReport  S-7 of the R3 line from the stored records only (no runs):
% H-R3-0, H-R3-1, H-R3-2, H-R3-4, H-R3-5, the learning curve and U3 (in range),
% exactly as registered (docs/preregistration.md, 2026-10-10 10:49:00, 10:55:36
% and 13:38:40).
%
%   R = r3EvalReport            % -> results/r3/eval.json and the printed summary
%
%   J_ref(p): min own-solve J over EVERY converged and own-feasible U2 run at p
%   (C0, C1-C3, oracle, L1, L1a, L2 and the learning-curve variants); all gaps,
%   conventional ones included, use it.  kEnd of an unconverged run counts as 1000.
%   Methods whose records are missing are reported as NaN and kept out of the
%   verdicts (the printout says which).
if nargin < 1; outDir = fullfile('results','r3'); end
ed = fullfile(outDir, 'eval');  dd = fullfile(outDir, 'data');  md = fullfile(outDir, 'ml');
S = r3Samples();  S = S(ismember({S.set}, {'test','slice'}));
main2 = {'C0','C1','C2','C3','OR','L1','L1a','L2'};
lc = {'C1','C2','C3','L1','L1a','L2'};
lcTags = [strcat(lc, '-n16'), strcat(lc, '-n32')];
tags2 = [main2, lcTags];  tags1 = [lc, lcTags];
nP = numel(S);  n2 = numel(tags2);  n1 = numel(tags1);
K = nan(nP, n2);  CV = false(nP, n2);  FS = false(nP, n2);  JJ = nan(nP, n2);  DF = nan(nP, n2);  HAS2 = false(nP, n2);
OK = false(nP, n1);  NP = nan(nP, n1);  JU = nan(nP, n1);  J1 = nan(nP, n1);  G1 = nan(nP, n1);  HAS1 = false(nP, n1);
F20f = nan(nP, 1);  F20J = nan(nP, 1);
for i = 1:nP
    id = S(i).id;
    [~, FEp] = r3Problem(struct('v', S(i).v, 'beta', S(i).beta, 'k', S(i).k));
    act = FEp.active;  rho0 = [];
    for t = 1:n2
        if strcmp(tags2{t}, 'C0'); f = fullfile(dd, [id '_C0.mat']); else; f = fullfile(ed, sprintf('%s_%s_U2.mat', id, tags2{t})); end
        if ~exist(f, 'file'); continue; end
        L = load(f);  r = L.rec;  HAS2(i, t) = true;
        CV(i, t) = r.converged;  K(i, t) = r.kEnd;  if ~r.converged; K(i, t) = 1000; end
        FS(i, t) = r.feas.own.feasible;  JJ(i, t) = r.feas.own.J;
        if t == 1; rho0 = r.rho(:); end
        if ~isempty(rho0); DF(i, t) = mean((r.rho(act) > 0.5) ~= (rho0(act) > 0.5)); end
    end
    for t = 1:n1
        f = fullfile(ed, sprintf('%s_%s_U1.mat', id, tags1{t}));
        if ~exist(f, 'file'); continue; end
        L = load(f);  r = L.rec;  HAS1(i, t) = true;
        OK(i, t) = r.ok;  NP(i, t) = r.nPol;  JU(i, t) = r.J;  J1(i, t) = r.J1;  G1(i, t) = max(r.g1);
    end
    f = fullfile(ed, sprintf('%s_F20.mat', id));
    if exist(f, 'file'); L = load(f);  F20f(i) = L.rec.feas.own.feasible;  F20J(i) = L.rec.feas.own.J; end
end
good = CV & FS & HAS2;
Jref = nan(nP, 1);
for i = 1:nP; if any(good(i, :)); Jref(i) = min(JJ(i, good(i, :))); end; end
GAP2 = (JJ - Jref) ./ Jref;
GAP1 = (JU - Jref) ./ Jref;  GAP1(~OK) = NaN;
GAPpre = (J1 - Jref) ./ Jref;
F20gap = (F20J - Jref) ./ Jref;  F20gap(F20f ~= 1) = NaN;

te = strcmp({S.set}, 'test').';
ix2 = @(tg) find(strcmp(tags2, tg));  ix1 = @(tg) find(strcmp(tags1, tg));
med2 = @(tg, m) median(K(m, ix2(tg)), 'omitnan');
R = struct('Jref', Jref, 'ids', {{S.id}}, 'tags2', {tags2}, 'tags1', {tags1});

%% H-R3-1 (test points)
conv = {'C0','C1','C2','C3'};  lrn = {'L1','L1a','L2'};
mc = cellfun(@(t) med2(t, te), conv);  ml = cellfun(@(t) med2(t, te), lrn);
haveL = cellfun(@(t) all(HAS2(te, ix2(t))), lrn);
ml(~haveL) = NaN;
[mlBest, b] = min(ml);  bestL = lrn{b};
okPts = CV(te, ix2(bestL)) & FS(te, ix2(bestL)) & GAP2(te, ix2(bestL)) <= 1e-3;
R.H1 = struct('medConv', mc, 'medLearn', ml, 'bestLearned', bestL, 'medBestLearned', mlBest, ...
              'threshold', 0.9*min(mc), 'cond1', mlBest <= 0.9*min(mc), 'fracGood', mean(okPts), ...
              'cond2', mean(okPts) >= 0.9, 'complete', all(haveL));
R.H1.holds = R.H1.cond1 && R.H1.cond2;

%% H-R3-2 (test points)
gm = @(t) median(GAP1(te, ix1(t)), 'omitnan');
fr = @(t) mean(OK(te, ix1(t)));
gC = [cellfun(gm, {'C1','C2','C3'}), median(F20gap(te), 'omitnan')];
[gCbest, bc] = min(gC);  convNames = {'C1','C2','C3','F20'};
gL = cellfun(gm, lrn);  fL = cellfun(fr, lrn);
haveL1 = cellfun(@(t) all(HAS1(te, ix1(t))), lrn);  gL(~haveL1) = NaN;
[gLbest, bl] = min(gL);
R.H2 = struct('gapConv', gC, 'bestConv', convNames{bc}, 'gapLearn', gL, 'feasLearn', fL, 'bestLearned', lrn{bl}, ...
              'cond1', gLbest <= 0.5*gCbest, 'cond2', (gCbest - gLbest) >= 1e-3, 'cond3', fL(bl) >= 0.9, ...
              'complete', all(haveL1));
R.H2.holds = R.H2.cond1 && R.H2.cond2 && R.H2.cond3;
R.H2.preRepairGap = cellfun(@(t) median(GAPpre(te, ix1(t)), 'omitnan'), [{'C1','C2','C3'}, lrn]);
R.H2.preRepairViol = cellfun(@(t) median(G1(te, ix1(t)), 'omitnan'), [{'C1','C2','C3'}, lrn]);
R.H2.nPol = cellfun(@(t) median(NP(te, ix1(t)), 'omitnan'), [{'C1','C2','C3'}, lrn]);

%% H-R3-0 (report): best data-driven vs C0
dd2 = {'C1','C2','C3','L1','L1a','L2'};
md2 = cellfun(@(t) med2(t, te), dd2);  [mbest, ib] = min(md2);
R.H0 = struct('medC0', med2('C0', te), 'bestDataDriven', dd2{ib}, 'medBest', mbest, 'ratio', mbest/med2('C0', te), ...
              'u1BestGap', min([gC(1:3), gL]), 'u1Feas', [cellfun(fr, {'C1','C2','C3'}), fL]);

%% U3 in range, U2 quality
R.U3 = struct('tags', {main2}, 'conv400', arrayfun(@(t) mean(CV(te, t) & K(te, t) <= 400), 1:numel(main2)), ...
              'convFeas', arrayfun(@(t) mean(CV(te, t) & FS(te, t)), 1:numel(main2)), ...
              'medGap', arrayfun(@(t) median(GAP2(te, t), 'omitnan'), 1:numel(main2)), ...
              'medDiffC0', arrayfun(@(t) median(DF(te, t), 'omitnan'), 1:numel(main2)));

%% learning curve (test points)
LC = struct('n', {}, 'method', {}, 'medK', {}, 'u1gap', {}, 'u1feas', {});
for n = [16 32 64]
    for m = lc
        tg = m{1};  if n ~= 64; tg = sprintf('%s-n%d', m{1}, n); end
        LC(end+1) = struct('n', n, 'method', m{1}, 'medK', med2(tg, te), 'u1gap', gm(tg), 'u1feas', fr(tg)); %#ok<AGROW>
    end
end
R.learningCurve = LC;

%% H-R3-5 (slices, report)
grp = {'Sv','Sb','Sk'};  R.slices = struct('group', {}, 'medK', {}, 'u1gap', {});
for g = grp
    m = startsWith({S.id}, g{1}).';
    R.slices(end+1) = struct('group', g{1}, 'medK', cellfun(@(t) med2(t, m), dd2), ...
        'u1gap', cellfun(@(t) median(GAP1(m, ix1(t)), 'omitnan'), dd2)); %#ok<AGROW>
end
R.slicesMethods = dd2;

%% H-R3-4 payback (U2 main, U1 secondary), in true-solve equivalents
Sall = r3Samples();  tr = Sall(strcmp({Sall.set}, 'train'));
kTr = arrayfun(@(s) loadK(fullfile(dd, [s.id '_C0.mat'])), tr);
cal = []; ts = [];
if exist(fullfile(md, 'L2_calibration.json'), 'file'); cal = jsondecode(fileread(fullfile(md, 'L2_calibration.json'))); end
if exist(fullfile(md, 't_solve.json'), 'file'); ts = jsondecode(fileread(fullfile(md, 't_solve.json'))); end
PB = struct('n', {}, 'method', {}, 'D', {}, 'train', {}, 'q2', {}, 'q1', {}, 'Q0star', {}, 'Qstar', {}, 'total', {});
for n = [16 32 64]
    Dn = sum(kTr(1:n));
    sfx = '';  if n ~= 64; sfx = sprintf('-n%d', n); end
    q2 = cellfun(@(t) med2([t sfx], te), dd2);
    q1 = cellfun(@(t) median(NP(te, ix1([t sfx])), 'omitnan'), dd2);
    trn = zeros(1, numel(dd2));
    for j = 4:6
        trn(j) = trainEq(dd2{j}, n, md, cal, ts);
    end
    qC0 = med2('C0', te);
    cIdx = 1:3;  [qC, ci] = min(q2(cIdx));
    for j = 1:numel(dd2)
        D = Dn + trn(j);
        Q0 = D / (qC0 - q2(j));  if qC0 - q2(j) <= 0; Q0 = Inf; end
        Qs = NaN;
        if j >= 4
            Qs = (D - (Dn + trn(cIdx(ci)))) / (qC - q2(j));  if qC - q2(j) <= 0; Qs = Inf; end
        end
        PB(end+1) = struct('n', n, 'method', dd2{j}, 'D', D, 'train', trn(j), 'q2', q2(j), 'q1', q1(j), ...
            'Q0star', Q0, 'Qstar', Qs, 'total', D + [10 50 200]*q2(j)); %#ok<AGROW>
    end
end
R.payback = PB;  R.paybackC0 = struct('q2', med2('C0', te), 'total', [10 50 200]*med2('C0', te));

%% L2 records
for n = [16 32 64]
    f = fullfile(md, sprintf('L2_n%d_record.json', n));
    if exist(f, 'file')
        J = jsondecode(fileread(f));
        R.(sprintf('L2_n%d', n)) = struct('width', J.chosen_width, 'meanVal', J.mean_val, 'reproducible', J.inference_reproducible, ...
                                          'K_R3_3', J.K_R3_3, 'K_R3_4', J.K_R3_4);
    end
end

%% printout
fprintf('\n=== R3 S-7 评估（16 个测试点；J_ref 用全部收敛且可行的 U2 运行）===\n');
fprintf('U2 步数中位：C0 %.1f  C1 %.1f  C2 %.1f  C3 %.1f | L1 %.1f  L1a %.1f  L2 %.1f\n', mc, ml);
fprintf('H-R3-1：最好的学习起点 %s，中位 %.1f（门槛 ≤ %.2f）→ %d；≥ 90%% 的点收敛、可行且差距 ≤ 0.1%%：%.0f%% → %d ==> %s%s\n', ...
        bestL, mlBest, R.H1.threshold, R.H1.cond1, 100*R.H1.fracGood, R.H1.cond2, yn(R.H1.holds), incompl(R.H1.complete));
fprintf('U1 目标差距中位：C1 %.3f%%  C2 %.3f%%  C3 %.3f%%  F20 %.3f%% | L1 %.3f%%  L1a %.3f%%  L2 %.3f%%；学习方法可行率 %s\n', ...
        100*gC, 100*gL, mat2str(round(100*fL)));
fprintf('H-R3-2：最好的学习 %s %.3f%% 对最好的常规 %s %.3f%%（需 ≤ 一半 %d、差 ≥ 0.1 个百分点 %d、可行率 ≥ 90%% %d）==> %s%s\n', ...
        lrn{bl}, 100*gLbest, convNames{bc}, 100*gCbest, R.H2.cond1, R.H2.cond2, R.H2.cond3, yn(R.H2.holds), incompl(R.H2.complete));
fprintf('H-R3-0：最好的数据驱动 %s 的步数中位为 C0 的 %.0f%%\n', R.H0.bestDataDriven, 100*R.H0.ratio);
fprintf('学习曲线（U2 步数中位 / U1 差距中位）：\n');
for n = [16 32 64]
    x = LC([LC.n] == n);
    fprintf('  n %2d：%s\n', n, strjoin(arrayfun(@(y) sprintf('%s %.0f / %.2f%%', y.method, y.medK, 100*y.u1gap), x, 'uni', 0), '；'));
end
R.date = datestr(now,'yyyy-mm-dd HH:MM:SS');
fid = fopen(fullfile(outDir, 'eval.json'), 'w');  fwrite(fid, jsonencode(R));  fclose(fid);
end

function k = loadK(f)
L = load(f);  k = L.rec.kEnd;
end

function e = trainEq(method, n, md, cal, ts)
% training (or fitting) cost in true-solve equivalents
e = NaN;
if isempty(ts); return; end
switch method
    case {'L1','L1a'}
        f = fullfile(md, sprintf('%s_n%d.mat', method, n));
        if exist(f, 'file'); L = load(f);  e = L.M.tFit / ts.t_solve_s; end
    case 'L2'
        f = fullfile(md, sprintf('L2_n%d_record.json', n));
        if ~exist(f, 'file') || isempty(cal); return; end
        J = jsondecode(fileread(f));  rows = cal.rows;  e = 0;
        ws = fieldnames(J.folds);
        for w = ws.'
            fr = J.folds.(w{1});  if iscell(fr); fr = [fr{:}]; end
            wv = str2double(erase(w{1}, 'x'));
            per = rows([rows.n] == n & [rows.width] == wv).per_epoch_s;
            e = e + sum([fr.epochs]) * per;
        end
        e = e / ts.t_solve_s;
end
end

function s = yn(b); if b; s = '成立'; else; s = '不成立'; end; end
function s = incompl(c); if c; s = ''; else; s = '（记录不全，未判定）'; end; end
