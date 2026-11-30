function G = r3GateReport(outDir)
% r3GateReport  The registered gate G-R3 and the non-ML summaries, computed from
% the stored S-3 / S-5 records only (no runs).
%
%   Definitions (preregistration 2026-10-10 10:49:00 and the operational addendum
%   appended before the S-5 runs):
%     kEnd of an unconverged run counts as 1000
%     J_ref(p)  min own-solve J over the CONVERGED and own-feasible U2 runs at p
%               (C0, C1, C2, C3, oracle at gate time; learned starts added later)
%     warm-start room   upper_i = 1 - kEnd(OR)/kEnd(C0)
%                       rest_i  = [min(kEnd C0..C3) - kEnd(OR)] / kEnd(C0)
%                       open iff median(upper) >= 0.30 AND median(rest) >= 0.10
%     fast-exploration room   for C1, C2, C3 + repair: gap_i = (J - J_ref)/J_ref
%                       over the points whose repair succeeded, feasibility rate =
%                       share of points repaired within 20 solves; the method with
%                       the smallest median gap is "the best conventional"; open iff
%                       its median gap >= 0.005 OR its feasibility rate < 0.90
%   Only the 16 TEST points enter the gate; slice points are reported.
%
%   Also reported, outside the gate (plan v4 5.2-5.3): for every U2 run the share
%   of active elements whose 0.5-thresholded density differs from the C0 optimum
%   (a different local optimum shows up here); convergence within 400 steps (U3);
%   and a reproducibility check -- F20 is the first 20 iterations of the stored C0
%   run, so its J and g_p histories must equal that run's bit for bit.
if nargin < 1; outDir = fullfile('results','r3'); end
ed = fullfile(outDir, 'eval');  dd = fullfile(outDir, 'data');
S = r3Samples();  S = S(ismember({S.set}, {'test','slice'}));
U2s = {'C0','C1','C2','C3','OR'};  U1s = {'C1','C2','C3'};
P = struct('id',{},'set',{},'k',{},'conv',{},'kEnd',{},'Jref',{},'gapU2',{},'u1ok',{},'u1gap',{},'u1n',{}, ...
           'u1gap1',{},'u1g1',{},'f20feas',{},'f20gap',{},'upper',{},'rest',{}, ...
           'feas',{},'conv400',{},'diffC0',{},'f20same',{});
for i = 1:numel(S)
    id = S(i).id;  kE = nan(1,5);  cv = false(1,5);  Jv = nan(1,5);  fe = false(1,5);
    [~, FEp] = r3Problem(struct('v', S(i).v, 'beta', S(i).beta, 'k', S(i).k));
    act = FEp.active;  rho = cell(1,5);  hC0 = [];
    for j = 1:5
        if j == 1; f = fullfile(dd, [id '_C0.mat']); else; f = fullfile(ed, sprintf('%s_%s_U2.mat', id, U2s{j})); end
        if ~exist(f, 'file'); continue; end
        L = load(f);  r = L.rec;
        cv(j) = r.converged;  kE(j) = r.kEnd;  if ~r.converged; kE(j) = 1000; end
        Jv(j) = r.feas.own.J;  fe(j) = r.feas.own.feasible;
        rho{j} = r.rho(:);  if j == 1; hC0 = r.hist; end
    end
    diffC0 = nan(1,5);
    for j = find(~cellfun(@isempty, rho))
        if ~isempty(rho{1}); diffC0(j) = mean((rho{j}(act) > 0.5) ~= (rho{1}(act) > 0.5)); end
    end
    ok = cv & fe;
    Jref = min(Jv(ok));  if isempty(Jref); Jref = NaN; end
    u1ok = false(1,3);  u1gap = nan(1,3);  u1n = nan(1,3);  u1gap1 = nan(1,3);  u1g1 = nan(1,3);
    for j = 1:3
        f = fullfile(ed, sprintf('%s_%s_U1.mat', id, U1s{j}));
        if ~exist(f, 'file'); continue; end
        L = load(f);  r = L.rec;
        u1ok(j) = r.ok;  u1n(j) = r.nPol;
        if r.ok; u1gap(j) = (r.J - Jref)/Jref; end
        u1gap1(j) = (r.J1 - Jref)/Jref;  u1g1(j) = max(r.g1);
    end
    f20feas = NaN;  f20gap = NaN;  f20same = NaN;
    f = fullfile(ed, sprintf('%s_F20.mat', id));
    if exist(f, 'file')
        L = load(f);  f20feas = L.rec.feas.own.feasible;  f20gap = (L.rec.feas.own.J - Jref)/Jref;
        if ~isempty(hC0) && numel(hC0.J) >= 20
            f20same = isequal(L.rec.hist.J, hC0.J(1:20)) && isequal(L.rec.hist.gp, hC0.gp(1:20));
        end
    end
    upper = 1 - kE(5)/kE(1);
    rest = (min(kE(1:4)) - kE(5)) / kE(1);
    P(end+1) = struct('id',id,'set',S(i).set,'k',S(i).k,'conv',cv,'kEnd',kE,'Jref',Jref, ...
        'gapU2',(Jv - Jref)/Jref,'u1ok',u1ok,'u1gap',u1gap,'u1n',u1n,'u1gap1',u1gap1,'u1g1',u1g1, ...
        'f20feas',f20feas,'f20gap',f20gap,'upper',upper,'rest',rest, ...
        'feas',fe,'conv400',cv & kE <= 400,'diffC0',diffC0,'f20same',f20same); %#ok<AGROW>
end

T = P(strcmp({P.set}, 'test'));
G = struct('points', P, 'nTest', numel(T));
if ~isempty(T)
    K = reshape([T.kEnd], 5, []).';
    G.medKEnd = median(K, 1, 'omitnan');
    G.medUpper = median([T.upper], 'omitnan');  G.medRest = median([T.rest], 'omitnan');
    G.warmOpen = G.medUpper >= 0.30 && G.medRest >= 0.10;
    ok = reshape([T.u1ok], 3, []).';  gp = reshape([T.u1gap], 3, []).';
    G.u1Feas = mean(ok, 1);  G.u1MedGap = median(gp, 1, 'omitnan');
    [~, b] = min(G.u1MedGap);  G.u1Best = U1s{b};
    G.fastOpen = G.u1MedGap(b) >= 0.005 || G.u1Feas(b) < 0.90;
    G.f20Feas = mean([T.f20feas] == 1);  G.f20MedGap = median([T.f20gap], 'omitnan');
    G.open = G.warmOpen || G.fastOpen;
    fprintf('\n=== 关口 G-R3（16 个测试点）===\n');
    fprintf('U2 步数中位：C0 %.0f  C1 %.0f  C2 %.0f  C3 %.0f  神谕 %.0f\n', G.medKEnd);
    fprintf('热启动：上限中位 %.1f%%（≥ 30%%），常规之后剩余中位 %.1f 个百分点（≥ 10）→ %s\n', ...
            100*G.medUpper, 100*G.medRest, yn(G.warmOpen));
    fprintf('快速探索（修复 20 次）：可行率 C1 %.0f%% C2 %.0f%% C3 %.0f%%；目标差距中位 C1 %.3f%% C2 %.3f%% C3 %.3f%%；最好 %s\n', ...
            100*G.u1Feas, 100*G.u1MedGap, G.u1Best);
    fprintf('  同预算的 F（20 次）：可行率 %.0f%%，目标差距中位 %.3f%%\n', 100*G.f20Feas, 100*G.f20MedGap);
    fprintf('快速探索留有空间（最好者差距中位 ≥ 0.5%% 或可行率 < 90%%）→ %s\n', yn(G.fastOpen));
    fprintf('==> G-R3：%s\n', tern(G.open, '留有空间，可进入训练（S-6 需导师已回复）', '两种用法都没有空间，R3 停在关口'));
    % reported only (not part of the gate)
    G.u2ConvFeas = mean(reshape([T.conv] & [T.feas], 5, []).', 1);
    G.u3Conv400 = mean(reshape([T.conv400], 5, []).', 1);
    G.medDiffC0 = median(reshape([T.diffC0], 5, []).', 1, 'omitnan');
    G.f20SameAll = all([P.f20same] == 1);
    fprintf('只报告：收敛且自身可行  C0 %.0f%% C1 %.0f%% C2 %.0f%% C3 %.0f%% 神谕 %.0f%%\n', 100*G.u2ConvFeas);
    fprintf('        400 步内收敛    C0 %.0f%% C1 %.0f%% C2 %.0f%% C3 %.0f%% 神谕 %.0f%%\n', 100*G.u3Conv400);
    fprintf('        与 C0 最优设计不同的单元比例（中位）C1 %.2f%% C2 %.2f%% C3 %.2f%% 神谕 %.2f%%\n', 100*G.medDiffC0(2:5));
    fprintf('        F20 与 C0 运行前 20 步逐位相同（全部测试与切片点）：%d\n', G.f20SameAll);
end
G.date = datestr(now, 'yyyy-mm-dd HH:MM:SS');
fid = fopen(fullfile(outDir, 'gate.json'), 'w');  fwrite(fid, jsonencode(G));  fclose(fid);
end

function s = yn(b); if b; s = '成立'; else; s = '不成立'; end; end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
