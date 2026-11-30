function S = p4_report(varargin)
% p4_report  P4: collect performance and diagnostic runs -> metrics M1-M5,
% verdicts H1-H5 exactly as registered (docs/preregistration.md, P4,
% 2026-09-19 10:20:09), figures, and results/P4/cost_breakdown.mat.
%
%   S = p4_report()

p = inputParser;
p.addParameter('outDir', fullfile('results','P4'));
p.parse(varargin{:}); q = p.Results;
figDir = fullfile(q.outDir, 'figs');
if ~exist(figDir,'dir'); mkdir(figDir); end

jStar = 5.06320;  W = 20;  tol = 1e-3;
starts  = {'I1','I2','I3','I4'};
methods = {'F','H','L','P','AH','AL','AP'};
nS = numel(starts);  nM = numel(methods);

%% ---------------- per-run metrics ----------------
M = struct();
fld = {'conv','kEnd','nTrue','nSkip','tConv','Jconv','lossConv', ...
       'tB150','JB150','lossB150','polB150','okB150','tB300','JB300','lossB300','polB300','okB300', ...
       'tQ1','tQ01','fracGp','fracGv','maxGp','maxGv','nDualCap','closeMed','closeMax', ...
       'tTrueMed','tSkipMed','tMmaMed','tModel','tWall'};
for f = fld; M.(f{1}) = nan(nS, nM); end
runs = cell(nS, nM);
for i = 1:nS
    for j = 1:nM
        fn = fullfile(q.outDir, sprintf('perf_%s_%s.mat', starts{i}, methods{j}));
        if ~exist(fn,'file'); continue; end
        Rm = load(fn);  R = Rm.R;  runs{i,j} = R;  H = R.hist;
        M.conv(i,j) = R.converged;  M.kEnd(i,j) = R.kEnd;
        M.nTrue(i,j) = R.nTrue;  M.nSkip(i,j) = R.nSkip;
        tCum = cumsum(H.tIter);
        if R.converged
            M.tConv(i,j) = tCum(end);  M.Jconv(i,j) = R.final.J;
            M.lossConv(i,j) = (R.final.J - jStar)/jStar;
        end
        for b = R.budget
            tt = b.tRun + b.tFinal;  ls = (b.J - jStar)/jStar;
            if b.B == 150
                M.tB150(i,j) = tt; M.JB150(i,j) = b.J; M.lossB150(i,j) = ls; M.polB150(i,j) = b.nPol; M.okB150(i,j) = b.ok;
            elseif b.B == 300
                M.tB300(i,j) = tt; M.JB300(i,j) = b.J; M.lossB300(i,j) = ls; M.polB300(i,j) = b.nPol; M.okB300(i,j) = b.ok;
            end
        end
        M.tQ1(i,j)  = R.qual.tCum(1);  M.tQ01(i,j) = R.qual.tCum(2);
        k = (1:R.kEnd).';  tr = H.isTrue & k > W;
        if any(tr)
            M.fracGp(i,j) = mean(H.gp(tr) > tol);  M.fracGv(i,j) = mean(H.gV(tr) > tol);
            M.maxGp(i,j)  = max(H.gp(tr));         M.maxGv(i,j)  = max(H.gV(tr));
        end
        M.nDualCap(i,j) = R.nDualCap;
        parts = H.tPhys + H.tChain + H.tPred + H.tMma + H.tKkt;
        rf = (H.tIter - parts)./H.tIter;
        M.closeMed(i,j) = median(rf);  M.closeMax(i,j) = max(rf);
        M.tTrueMed(i,j) = median(H.tIter(H.isTrue));
        if any(~H.isTrue); M.tSkipMed(i,j) = median(H.tIter(~H.isTrue)); end
        M.tMmaMed(i,j) = median(H.tMma);
        % M4 cost model: per-type median iteration time x count (robust to drift)
        tS = M.tSkipMed(i,j);  if isnan(tS); tS = 0; end
        M.tModel(i,j) = M.tTrueMed(i,j)*R.nTrue + tS*R.nSkip;
        M.tWall(i,j)  = tCum(end);
    end
end

%% ---------------- print ----------------
fprintf('\n########## P4 · 结果（J* = %.5f；时间为单进程 3 线程墙钟）##########\n', jStar);
fprintf('\nM1 自停（C1–C3 于真实步）：收敛步数 / 累计时间 s / J 损失\n');
fprintf('%-4s', '');  fprintf('%26s', methods{:});  fprintf('\n');
for i = 1:nS
    fprintf('%-4s', starts{i});
    for j = 1:nM
        if M.conv(i,j) == 1
            fprintf('%26s', sprintf('%d / %.1f / %+.1e', M.kEnd(i,j), M.tConv(i,j), M.lossConv(i,j)));
        elseif ~isnan(M.conv(i,j))
            fprintf('%26s', sprintf('未收敛(%d) / %.1f', M.kEnd(i,j), M.tWall(i,j)));
        else
            fprintf('%26s', '—');
        end
    end
    fprintf('\n');
end
for B = [150 300]
    fprintf('\nM2 固定预算 %d：总时间 s（含复核+打磨）/ J 损失 / 打磨次数\n', B);
    fprintf('%-4s', '');  fprintf('%26s', methods{:});  fprintf('\n');
    for i = 1:nS
        fprintf('%-4s', starts{i});
        for j = 1:nM
            t = M.(sprintf('tB%d',B))(i,j);  l = M.(sprintf('lossB%d',B))(i,j);  pl = M.(sprintf('polB%d',B))(i,j);
            if isnan(t); fprintf('%26s', '—'); else; fprintf('%26s', sprintf('%.1f / %+.1e / %d', t, l, pl)); end
        end
        fprintf('\n');
    end
end
fprintf('\nM3 达到质量的累计时间 s（δ = 1%% | 0.1%%）\n');
fprintf('%-4s', '');  fprintf('%20s', methods{:});  fprintf('\n');
for i = 1:nS
    fprintf('%-4s', starts{i});
    for j = 1:nM; fprintf('%20s', sprintf('%.1f | %.1f', M.tQ1(i,j), M.tQ01(i,j))); end
    fprintf('\n');
end
fprintf('\nM4 单步耗时中位 s（真实步 | 跳过步 | MMA），成本模型 vs 墙钟\n');
for j = 1:nM
    fprintf('  %-3s 真实 %.3f | 跳过 %.3f | MMA %.3f | 模型/墙钟 %.3f\n', methods{j}, ...
            median(M.tTrueMed(:,j),'omitnan'), median(M.tSkipMed(:,j),'omitnan'), ...
            median(M.tMmaMed(:,j),'omitnan'), median(M.tModel(:,j)./M.tWall(:,j),'omitnan'));
end
fprintf('\nM5 热身后真实步上的违反比例（g_p > 1e-3 | g_V > 1e-3），最大违反，对偶封顶\n');
for j = 2:nM
    fprintf('  %-3s', methods{j});
    for i = 1:nS
        fprintf('  %s: %.2f|%.2f (max %+.1e|%+.1e, cap %d)', starts{i}, M.fracGp(i,j), M.fracGv(i,j), ...
                M.maxGp(i,j), M.maxGv(i,j), M.nDualCap(i,j));
    end
    fprintf('\n');
end

%% ---------------- verdicts, exactly as registered ----------------
V = struct();
jF = 1;
% H1: >= 3/4 starts with tConv at least 10% below F AND loss <= 0.1%
H1m = false(1,nM);  H1cnt = zeros(1,nM);
for j = 2:nM
    ok = M.conv(:,j) == 1 & M.conv(:,jF) == 1 & M.tConv(:,j) <= 0.9*M.tConv(:,jF) & M.lossConv(:,j) <= 1e-3;
    H1cnt(j) = nnz(ok);  H1m(j) = H1cnt(j) >= 3;
end
V.H1 = any(H1m);  V.H1cnt = H1cnt;
% H2: H/L/P: fraction of g_V violations = 0 on all starts, g_p fraction > 0
iHLP = 2:4;
V.H2gv0 = all(all(M.fracGv(:,iHLP) == 0));  V.H2gpPos = all(all(M.fracGp(:,iHLP) > 0));
V.H2 = V.H2gv0 && V.H2gpPos;
% H3: paired by predictor, A' has a lower g_p violation fraction on >= 3/4 starts
pairs = [2 5; 3 6; 4 7];  V.H3cnt = zeros(1,3);
for r = 1:3
    V.H3cnt(r) = nnz(M.fracGp(:,pairs(r,2)) < M.fracGp(:,pairs(r,1)));
end
V.H3 = all(V.H3cnt >= 3);
% H4: diagnostic vs performance trajectories bit-identical (24 pairs)
V.H4pairs = 0;  V.H4same = 0;  E = struct();
for i = 1:nS
    for j = 2:nM
        fp = fullfile(q.outDir, sprintf('perf_%s_%s.mat', starts{i}, methods{j}));
        fd = fullfile(q.outDir, sprintf('diag_%s_%s.mat', starts{i}, methods{j}));
        if ~exist(fp,'file') || ~exist(fd,'file'); continue; end
        A = load(fp);  B = load(fd);
        V.H4pairs = V.H4pairs + 1;
        same = isequal(A.R.hist.xsum, B.R.hist.xsum);
        V.H4same = V.H4same + same;
        if ~same; fprintf('  **H4 不一致**：%s %s\n', starts{i}, methods{j}); end
        E.(sprintf('%s_%s', starts{i}, methods{j})) = B.R.hist.err;
        E.(sprintf('%s_%s_isTrue', starts{i}, methods{j})) = B.R.hist.isTrue;
    end
end
V.H4 = V.H4pairs == 24 && V.H4same == 24;
% H5: median residual fraction <= 5% (all runs pooled, per-run medians)
V.H5med = median(M.closeMed(:),'omitnan');  V.H5max = max(M.closeMed(:));
V.H5 = V.H5max <= 0.05;

fprintf('\n判定：\n');
fprintf('  H1 净收益：%s（各方法满足的起点数 %s；需 ≥ 3）\n', vd(V.H1), mat2str(H1cnt(2:end)));
fprintf('  H2 失败在约束：%s（H/L/P 的 g_V 违反全为 0：%s；g_p 违反均 > 0：%s）\n', vd(V.H2), ...
        yn(V.H2gv0), yn(V.H2gpPos));
fprintf('  H3 A′ 修复约束：%s（H↔AH、L↔AL、P↔AP 各自成立的起点数 %s；需 ≥ 3）\n', vd(V.H3), mat2str(V.H3cnt));
fprintf('  H4 无泄漏：%s（%d/%d 对逐位相同）\n', vd(V.H4), V.H4same, V.H4pairs);
fprintf('  H5 成本闭合：%s（各运行残差中位的最大值 %.2f%%，总中位 %.2f%%）\n', vd(V.H5), 100*V.H5max, 100*V.H5med);

%% ---------------- prediction error summary (diagnostic runs) ----------------
fprintf('\n预测误差（诊断运行，跳过步上；中位）：\n');
fprintf('  %-3s %10s %10s %10s %10s %10s\n', '方法', 'cos(gJ)', 'rel(gJ)', 'cos(gdp)', 'rel(gdp)', '|dp 相对|');
PE = struct();
for j = 2:nM
    cJ = []; rJ = []; cD = []; rD = []; dR = [];
    for i = 1:nS
        key = sprintf('%s_%s', starts{i}, methods{j});
        if ~isfield(E, key); continue; end
        e = E.(key);  sk = ~E.([key '_isTrue']);
        cJ = [cJ; e.cosJ(sk)]; rJ = [rJ; e.relJ(sk)]; %#ok<AGROW>
        cD = [cD; e.cosDp(sk)]; rD = [rD; e.relDp(sk)]; dR = [dR; abs(e.dpRel(sk))]; %#ok<AGROW>
    end
    if isempty(cJ); continue; end
    PE.(methods{j}) = struct('cosJ',median(cJ,'omitnan'),'relJ',median(rJ,'omitnan'), ...
                             'cosDp',median(cD,'omitnan'),'relDp',median(rD,'omitnan'),'dpRel',median(dR,'omitnan'));
    fprintf('  %-3s %10.4f %10.3f %10.4f %10.3f %10.2e\n', methods{j}, PE.(methods{j}).cosJ, ...
            PE.(methods{j}).relJ, PE.(methods{j}).cosDp, PE.(methods{j}).relDp, PE.(methods{j}).dpRel);
end

%% ---------------- figures ----------------
figQualityTime(runs, starts, methods, jStar, figDir);
figCost(M, methods, figDir);

S = struct('M',M,'V',V,'PE',PE,'jStar',jStar,'starts',{starts},'methods',{methods});
meta = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
              'rule', 'docs/preregistration.md P4 (2026-09-19 10:20:09)', ...
              'timing', 'single MATLAB process, 3 threads, runs sequential (p4_perf)');
save(fullfile(q.outDir,'cost_breakdown.mat'), 'S', 'meta');
fprintf('\nsaved -> %s\n', fullfile(q.outDir,'cost_breakdown.mat'));
end

%% ------------------------------------------------------------------------
function figQualityTime(runs, starts, methods, jStar, figDir)
f = figure('Visible','off','Color','w','Position',[50 50 1500 950]);
cols = lines(numel(methods));
for i = 1:numel(starts)
    ax = subplot(2,2,i); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    set(ax,'YScale','log');
    for j = 1:numel(methods)
        R = runs{i,j}; if isempty(R); continue; end
        H = R.hist;  t = cumsum(H.tIter);
        ok = H.isTrue & max(H.gV, H.gp) <= 1e-3;
        loss = (H.J - jStar)/jStar;  loss(~ok) = NaN;
        best = loss;  cur = inf;
        for k = 1:numel(best)
            if ~isnan(best(k)); cur = min(cur, best(k)); end
            if isinf(cur); best(k) = NaN; else; best(k) = cur; end
        end
        nn = ~isnan(best);  best(nn) = max(best(nn), 1e-7);   % floor only where defined
        plot(ax, t, best, '-', 'Color', cols(j,:), 'LineWidth', 1.3, 'DisplayName', methods{j});
        if R.converged
            plot(ax, t(end), best(end), 'o', 'Color', cols(j,:), 'MarkerFaceColor', cols(j,:), ...
                 'MarkerSize', 6, 'HandleVisibility', 'off');
        end
    end
    yline(ax, 1e-2, 'k:', '1%', 'HandleVisibility', 'off');
    yline(ax, 1e-3, 'k:', '0.1%', 'HandleVisibility', 'off');
    xlabel(ax, 'cumulative wall time (s)');  ylabel(ax, 'best feasible true loss (J-J^*)/J^*');
    title(ax, sprintf('start %s   (dot = stopped by C1-C3)', starts{i}), 'FontWeight', 'normal');
    if i == 1; legend(ax, 'Location', 'northeast'); end
end
fn = fullfile(figDir, 'quality_time.png');
try; exportgraphics(f, fn, 'Resolution', 150); catch; print(f, fn, '-dpng', '-r150'); end
close(f);  fprintf('figure -> %s\n', fn);
end

function figCost(M, methods, figDir)
f = figure('Visible','off','Color','w','Position',[50 50 1200 420]);
ax = subplot(1,2,1);
v = [median(M.tTrueMed(:,1),'omitnan'), median(M.tSkipMed(:,2:4),'all','omitnan'), ...
     median(M.tSkipMed(:,5:7),'all','omitnan'), median(M.tMmaMed(:),'omitnan')];
bar(ax, v, 0.6);  grid(ax,'on');
set(ax, 'XTickLabel', {'true','skip H/L/P','skip A''','MMA'});
ylabel(ax, 'median wall time per iteration (s)');
title(ax, 'Per-iteration cost (all methods pooled)', 'FontWeight', 'normal');
for i = 1:numel(v); text(ax, i, v(i), sprintf('%.3f', v(i)), 'HorizontalAlignment','center', ...
                          'VerticalAlignment','bottom'); end
% the trade-off actually on offer: verified quality after a fixed budget of 300
% iterations (+ verification + polish) against the time F needs to CONVERGE
ax = subplot(1,2,2);  hold(ax,'on');  box(ax,'on');  grid(ax,'on');
set(ax, 'YScale', 'log');
cols = lines(numel(methods));  mk = 'osd^v><';
for j = 1:numel(methods)
    rt = M.tB300(:,j) ./ M.tConv(:,1);
    ls = max(M.lossB300(:,j), 1e-7);
    if j == 1; rt = M.tConv(:,1) ./ M.tConv(:,1); ls = max(M.lossConv(:,1), 1e-7); end
    plot(ax, rt, ls, mk(j), 'Color', cols(j,:), 'MarkerFaceColor', cols(j,:), 'MarkerSize', 7, ...
         'LineStyle', 'none', 'DisplayName', methods{j});
end
yline(ax, 1e-2, 'k:', '1%', 'HandleVisibility', 'off');
yline(ax, 1e-3, 'k:', '0.1%', 'HandleVisibility', 'off');
xline(ax, 1, 'k-', 'HandleVisibility', 'off');
xlabel(ax, 'time / time F needs to converge (same start)');
ylabel(ax, 'true loss (J-J^*)/J^*');
title(ax, 'Budget 300 (F: converged), one marker per start', 'FontWeight', 'normal');
legend(ax, 'Location', 'eastoutside');
fn = fullfile(figDir, 'cost.png');
try; exportgraphics(f, fn, 'Resolution', 150); catch; print(f, fn, '-dpng', '-r150'); end
close(f);  fprintf('figure -> %s\n', fn);
end

function s = vd(ok); if ok; s = '成立'; else; s = '**不成立**'; end; end
function s = yn(ok); if ok; s = '是'; else; s = '否'; end; end
