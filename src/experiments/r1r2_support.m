function S = r1r2_support(outDir)
% r1r2_support  Supporting tasks R1-1 and R2-c of the R3 plan (registered
% 2026-10-10 10:49:00, report-only).  No runs: both read stored results of earlier
% lines, copied unchanged into this version.
%
%   R1-1  How the choice of baseline changes the speed-up claimed for the SAME ideal
%         initial-guess predictor (theta = 0.9), from the S-line gate-0 report
%         (results/ns/gate0/report.json): saving = 1 - SumT(P)/SumT(baseline), with
%         SumT the k > 20 sum of T_step.  Shown for both solver modes of the
%         predictor (PN = full Newton, PC = chord with the previous LU) against
%         B0..B4; the registered pairs are PN0.9 vs B0 and B1, PC0.9 vs B4 (each
%         predictor with the solver its baseline uses).  A second value charges the
%         predictor's inference time tInf per frame, as the gate-0 S(theta) did.
%   R2-c  The pressure-drop margin a skipping scheme would need, from the N-line
%         closed-loop runs (results/nn/cl_NN_I*.mat, diagnostic mode: the truth is
%         solved at every step and never used).  On the SKIPPED steps,
%         e = (dp_pred - dp_true)/dp_true (skipRun), so e < 0 is UNDER-prediction:
%         the optimiser sees a smaller pressure drop than the design has.
%           u = max(0, -e)  over all skipped steps   -> margin with coverage q
%                                                       (main: q = 95%, 99%)
%           -e | e < 0      the under-predicted steps only (conditional; larger)
%         MATLAB quantile() (piecewise linear).  Pooled over the four starts and
%         per start.
%
%   Output: <outDir>/support.json (default results/r3) and the printed tables.
if nargin < 1; outDir = fullfile('results','r3'); end
if ~exist(outDir, 'dir'); mkdir(outDir); end

%% R1-1
d = jsondecode(fileread(fullfile('results','ns','gate0','report.json')));
sets = d.sets;  if ~iscell(sets); sets = num2cell(sets); end
tInf = d.tInf;
R1 = struct('tag',{},'Re',{},'mesh',{},'isDecision',{},'nFramesLate',{},'baselines',{}, ...
            'sumTbase',{},'preds',{},'sumTpred',{},'saving',{},'savingInf',{},'pairs',{});
fprintf('\n=== R1-1 基线选择如何改变同一理想预测器的节省（ΣT_step，k > 20）===\n');
for i = 1:numel(sets)
    s = sets{i};  st = cellstr(s.strategies);  T = s.sumT(:).';
    bl = st(startsWith(st, 'B'));  pr = intersect({'PN0.9','PC0.9','PN1','PC1'}, st, 'stable');
    Tb = cellfun(@(b) T(strcmp(st, b)), bl);
    Tp = cellfun(@(p) T(strcmp(st, p)), pr);
    sav = 1 - Tp(:).' ./ Tb(:);                              % rows baseline, cols predictor
    savI = 1 - (Tp(:).' + tInf*s.nFramesLate) ./ Tb(:);
    pairs = struct('pred',{'PN0.9','PN0.9','PC0.9'}, 'base',{'B0','B1','B4'}, 'saving',NaN, 'savingInf',NaN);
    for j = 1:numel(pairs)
        ib = strcmp(bl, pairs(j).base);  ip = strcmp(pr, pairs(j).pred);
        if any(ib) && any(ip); pairs(j).saving = sav(ib, ip);  pairs(j).savingInf = savI(ib, ip); end
    end
    R1(end+1) = struct('tag',s.tag,'Re',s.Re,'mesh',s.mesh,'isDecision',logical(s.isDecision), ...
        'nFramesLate',s.nFramesLate,'baselines',{bl},'sumTbase',Tb,'preds',{pr},'sumTpred',Tp, ...
        'saving',sav,'savingInf',savI,'pairs',{pairs}); %#ok<AGROW>
    fprintf('\n[%s] Re %.3g，%d 网格，%s，k > 20 帧 %d\n', s.tag, s.Re, s.mesh, ...
            tern(s.isDecision, '判定集', '只报告'), s.nFramesLate);
    fprintf('  %-6s %10s', '基线', 'ΣT (s)');  fprintf('  %8s', pr{:});  fprintf('\n');
    for b = 1:numel(bl)
        fprintf('  %-6s %10.1f', bl{b}, Tb(b));  fprintf('  %+7.1f%%', 100*sav(b,:));  fprintf('\n');
    end
    fprintf('  同求解方式的配对（登记）：');
    for j = 1:numel(pairs)
        fprintf('%s 对 %s %+.1f%%（计推理 %+.1f%%）  ', pairs(j).pred, pairs(j).base, ...
                100*pairs(j).saving, 100*pairs(j).savingInf);
    end
    fprintf('\n');
    ib1 = strcmp(bl, 'B1');  ib4 = strcmp(bl, 'B4');
    if any(ib1) && any(ib4)
        fprintf('  不用 ML、只换求解方式（B1 → B4）：%+.1f%%\n', 100*(1 - Tb(ib4)/Tb(ib1)));
    end
end

%% R2-c
fprintf('\n=== R2-c 压降低估：网络跳步所需的余量（N 线闭环，跳过步）===\n');
R2 = struct('start',{},'nSkip',{},'fracUnder',{},'q95',{},'q99',{},'q95cond',{},'q99cond',{},'worst',{});
eAll = [];
for s = {'I1','I2','I3','I4'}
    L = load(fullfile('results','nn',sprintf('cl_NN_%s.mat', s{1})));  H = L.R.hist;
    sk = ~H.isTrue & ~isnan(H.err.cosJ);
    e = H.err.dpRel(sk);  e = e(:);  eAll = [eAll; e]; %#ok<AGROW>
    R2(end+1) = under(s{1}, e); %#ok<AGROW>
end
R2(end+1) = under('合并', eAll);
fprintf('  %-4s %6s %8s %10s %10s %12s %12s %10s\n', '起点', '跳过步', '低估占比', 'u 的 95%', 'u 的 99%', ...
        '低估者 95%', '低估者 99%', '最大低估');
for r = R2
    fprintf('  %-4s %6d %7.1f%% %9.2f%% %9.2f%% %11.2f%% %11.2f%% %9.2f%%\n', r.start, r.nSkip, 100*r.fracUnder, ...
            100*r.q95, 100*r.q99, 100*r.q95cond, 100*r.q99cond, 100*r.worst);
end
fprintf('  u = max(0, -e)，e = (预测压降 - 真实压降)/真实压降；"低估者"只取 e < 0 的步\n');

S = struct('R1_1', R1, 'R2_c', R2, 'tInf', tInf, ...
           'provenance', struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, ...
               'sha256_report', fileSha256(fullfile('results','ns','gate0','report.json')), ...
               'sha256_cl', {cellfun(@(s) fileSha256(fullfile('results','nn',sprintf('cl_NN_%s.mat', s))), ...
                                     {'I1','I2','I3','I4'}, 'UniformOutput', false)}, ...
               'sha256_script', fileSha256([mfilename('fullpath') '.m'])));
fid = fopen(fullfile(outDir, 'support.json'), 'w');  fwrite(fid, jsonencode(S));  fclose(fid);
end

function r = under(lbl, e)
u = max(0, -e);  c = -e(e < 0);
q = quantile(u, [0.95 0.99]);
if isempty(c); qc = [NaN NaN]; w = 0; else; qc = quantile(c, [0.95 0.99]); w = max(c); end
r = struct('start', lbl, 'nSkip', numel(e), 'fracUnder', mean(e < 0), 'q95', q(1), 'q99', q(2), ...
           'q95cond', qc(1), 'q99cond', qc(2), 'worst', w);
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
