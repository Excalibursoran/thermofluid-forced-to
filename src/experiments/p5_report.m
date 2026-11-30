function B = p5_report(varargin)
% p5_report  P5: boundary map of the uncorrected H, the corrected HC and the
% exploratory arm HX across the registered cells; verdicts B1-B4 exactly as
% registered (docs/preregistration.md, P5, 2026-09-19 11:29:47, with the
% amendments of 11:45:05 and 14:21:59).  HX is reported separately and does not
% enter B1-B4.
%
%   B = p5_report()
%
%   Cost is in TRUE-SOLVE EQUIVALENTS, cost = nTrue + r*nSkip, with r from the
%   registered single-process calibration (96x48: 0.335, 192x96: 0.209) and the
%   registered sensitivities r = 0.19 and 0.5.  Wall time is not used: P5 ran in
%   parallel.
%
%   Reference cell: F and H are the P4 performance runs (same configuration);
%   HC and HX on I1/I2 are the TUNING runs of their settings (drawn as squares,
%   never counted); only I3/I4 are test starts there.

p = inputParser;
p.addParameter('outDir', fullfile('results','P5'));
p.parse(varargin{:}); q = p.Results;
figDir = fullfile(q.outDir, 'figs');
if ~exist(figDir,'dir'); mkdir(figDir); end

C = p5_cells();  nC = numel(C);
methods = {'F','H','HC','HX'};  nM = numel(methods);  starts = {'I1','I2','I3','I4'};
rPrim = containers.Map({96, 192}, {0.335, 0.209});
rSens = [0.19 0.5];
T = load(fullfile(q.outDir,'tuned.mat'));        tuned = T.tuned;
X = load(fullfile(q.outDir,'exploratory.mat'));  explo = X.tuned;
tagHC = sprintf('tune_m%g_k%g_d%g', tuned.trig.margin, tuned.trig.kkt, tuned.trig.drift);
tagHX = sprintf('tune2_t%g_s%g_k%g', -explo.trig.margin, explo.moveSkip, explo.trig.kkt);

% ---- load ----
Rs = cell(nC, nM, 4);
for i = 1:nC
    isRef = strcmp(C(i).name, 'ref');
    for j = 1:nM
        for s = 1:4
            if isRef && j <= 2
                fn = fullfile('results','P4', sprintf('perf_%s_%s.mat', starts{s}, methods{j}));
            elseif isRef && s <= 2 && j == 3
                fn = fullfile(q.outDir, 'tune', sprintf('%s_HC_%s.mat', tagHC, starts{s}));
            elseif isRef && s <= 2 && j == 4
                fn = fullfile(q.outDir, 'tune', sprintf('%s_HC_%s.mat', tagHX, starts{s}));
            else
                fn = fullfile(q.outDir, sprintf('%s_%s_%s.mat', C(i).name, methods{j}, starts{s}));
            end
            if exist(fn,'file'); Rm = load(fn); Rs{i,j,s} = Rm.R; end
        end
    end
end

% ---- per-run metrics ----
fld = {'conv','nTrue','nSkip','cost','costLo','costHi','J','loss','Pe','J300','loss300', ...
       'nTrig1','nTrig2','nTrig3'};
for f = fld; M.(f{1}) = nan(nC, nM, 4); end
Jstar = nan(nC,1);
for i = 1:nC
    r = rPrim(C(i).nelx);
    for j = 1:nM
        for s = 1:4
            R = Rs{i,j,s};  if isempty(R); continue; end
            M.conv(i,j,s) = R.converged;  M.nTrue(i,j,s) = R.nTrue;  M.nSkip(i,j,s) = R.nSkip;
            M.cost(i,j,s)   = R.nTrue + r*R.nSkip;
            M.costLo(i,j,s) = R.nTrue + rSens(1)*R.nSkip;
            M.costHi(i,j,s) = R.nTrue + rSens(2)*R.nSkip;
            if R.converged; M.J(i,j,s) = R.final.J; end
            M.Pe(i,j,s) = max(R.hist.PeMax, [], 'omitnan');
            b = R.budget([R.budget.B] == 300);
            if ~isempty(b); M.J300(i,j,s) = b.J; end
            if isfield(R,'nTrig')
                M.nTrig1(i,j,s) = R.nTrig(1); M.nTrig2(i,j,s) = R.nTrig(2); M.nTrig3(i,j,s) = R.nTrig(3);
            end
        end
    end
    Jf = squeeze(M.J(i,1,:));  Jc = Jf(squeeze(M.conv(i,1,:)) == 1);
    if isempty(Jc)
        fprintf('  **%s：F 在所有起点都未收敛，J* 无定义，该格不作判定**\n', C(i).name);
    else
        Jstar(i) = min(Jc);
    end
    M.loss(i,:,:)    = (M.J(i,:,:)    - Jstar(i))/Jstar(i);
    M.loss300(i,:,:) = (M.J300(i,:,:) - Jstar(i))/Jstar(i);
end

% ---- "works" per cell and method (registered definition) ----
isTest = true(nC, 4);  isTest(strcmp({C.name},'ref'), 1:2) = false;   % ref: tuning starts excluded
works = false(nC, nM);  nOk = zeros(nC, nM);  worksLo = works;  worksHi = works;
for i = 1:nC
    need = 3;  if strcmp(C(i).name,'ref'); need = 2; end
    for j = 2:nM
        okS = @(cst) squeeze(M.conv(i,j,:) == 1 & M.loss(i,j,:) <= 1e-3 & ...
                             cst(i,j,:) <= 0.9*cst(i,1,:)) & isTest(i,:).';
        nOk(i,j) = nnz(okS(M.cost));
        works(i,j)   = nOk(i,j) >= need;
        worksLo(i,j) = nnz(okS(M.costLo)) >= need;
        worksHi(i,j) = nnz(okS(M.costHi)) >= need;
    end
end
med = @(v) median(v(:), 'omitnan');

% ---- print ----
fprintf('\n########## P5 · 边界图（成本 = 真实求解当量，r 主口径 96:0.335 / 192:0.209）##########\n');
fprintf('HC（冻结，按规则）：margin %g，kkt %g，drift %g，moveSkip %g\n', tuned.trig.margin, ...
        tuned.trig.kkt, tuned.trig.drift, tuned.moveSkip);
fprintf('HX（探索臂，不进判定）：margin %g，kkt %g，drift %g，moveSkip %g\n', explo.trig.margin, ...
        explo.trig.kkt, explo.trig.drift, explo.moveSkip);
fprintf('\n%-8s | %-12s | %-22s | %-38s | %-38s | %s\n', '格子', 'F 收敛/真实', ...
        'H 收敛 | 300步损失', 'HC 有效 | 成本比 | 损失 | 跳过/触发m,e', 'HX 有效 | 成本比 | 损失 | 收敛 | 跳过', 'Pe最大');
for i = 1:nC
    tst = isTest(i,:).';
    cf = squeeze(M.nTrue(i,1,:));  convF = nnz(squeeze(M.conv(i,1,:)) == 1);
    rHC = squeeze(M.cost(i,3,:) ./ M.cost(i,1,:));  rHX = squeeze(M.cost(i,4,:) ./ M.cost(i,1,:));
    fprintf('%-8s | %d/4, %4.0f   | %d/4 | %9.2e    | %d | %5.3f | %8.1e | %4.0f / %3.0f,%3.0f | %d | %5.3f | %8.1e | %d/%d | %4.0f | %.2f\n', ...
            C(i).name, convF, med(cf), nnz(squeeze(M.conv(i,2,:)) == 1), med(squeeze(M.loss300(i,2,:))), ...
            nOk(i,3), med(rHC(tst)), med(squeeze(M.loss(i,3,tst))), med(squeeze(M.nSkip(i,3,tst))), ...
            med(squeeze(M.nTrig1(i,3,tst))), med(squeeze(M.nTrig3(i,3,tst))), ...
            nOk(i,4), med(rHX(tst)), med(squeeze(M.loss(i,4,tst))), ...
            nnz(squeeze(M.conv(i,4,:)) == 1 & tst), nnz(tst), med(squeeze(M.nSkip(i,4,tst))), ...
            max(M.Pe(i,:,:),[],'all','omitnan'));
end

% ---- verdicts (H and HC only) ----
V = struct();
V.B1 = ~any(works(:,2));  V.B1cells = {C(works(:,2)).name};
V.B2 = nnz(works(:,3)) > nnz(works(:,2));
V.nWorksH = nnz(works(:,2));  V.nWorksHC = nnz(works(:,3));  V.nWorksHX = nnz(works(:,4));
V.sens = struct('rLo', [nnz(worksLo(:,2)) nnz(worksLo(:,3)) nnz(worksLo(:,4))], ...
                'rHi', [nnz(worksHi(:,2)) nnz(worksHi(:,3)) nnz(worksHi(:,4))]);
extra = M.nTrue(:,3,:) - M.nTrue(:,2,:);
V.B3 = struct('extraTrueMedian', med(extra), 'skipHC', med(M.nSkip(:,3,:)), ...
              'trigMargin', med(M.nTrig1(:,3,:)), 'trigDrift', med(M.nTrig2(:,3,:)), ...
              'trigEndgame', med(M.nTrig3(:,3,:)));
iFlow = find(contains({C.name}, '_192'));
PeD = 11.1;  Pr = [7 30 60];  fl = {'水','乙二醇水溶液','介电液'};
fprintf('\n判定（B1–B4 只看 H 与 HC）：\n');
fprintf('  B1 未纠偏 H 在任何格都不有效：%s（H 有效的格：%s）\n', vd(V.B1), strjoin(V.B1cells, ', '));
fprintf('  B2 纠偏扩大有效范围：%s（有效格数 H %d → HC %d；敏感性 r=0.19: %d → %d，r=0.5: %d → %d）\n', ...
        vd(V.B2), V.nWorksH, V.nWorksHC, V.sens.rLo(1), V.sens.rLo(2), V.sens.rHi(1), V.sens.rHi(2));
fprintf('  B3 纠偏的代价：HC 比 H 多出的真实求解中位 %.0f；HC 跳过步中位 %.0f；触发中位 余量 %.0f / 漂移 %.0f / 收尾 %.0f\n', ...
        V.B3.extraTrueMedian, V.B3.skipHC, V.B3.trigMargin, V.B3.trigDrift, V.B3.trigEndgame);
fprintf('  B4 流量轴：\n');
for i = iFlow
    m = C(i).m;  pm = max(M.Pe(i,:,:),[],'all','omitnan');
    fprintf('     %-8s ×%.1f  Re_D：%s  | 最大单元 Pe（所有运行）%.2f%s\n', C(i).name, m, ...
            strjoin(arrayfun(@(k) sprintf('%s %.2f', fl{k}, PeD*m/Pr(k)), 1:3, 'uni', 0), '，'), ...
            pm, tern(pm > 1, '  **> 1**', ''));
end
fprintf('     单元 Pe > 1 的运行：%d 个\n', nnz(M.Pe > 1));
fprintf('\n探索臂 HX（不进判定）：有效格数 %d（r=0.19: %d，r=0.5: %d）\n', V.nWorksHX, V.sens.rLo(3), V.sens.rHi(3));

% ---- figure: boundary map ----
f = figure('Visible','off','Color','w','Position',[50 50 1600 600]);
ax1 = subplot(1,2,1); hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
ax2 = subplot(1,2,2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on'); set(ax2,'YScale','log');
cols = lines(4);  jit = [NaN -0.2 0 0.2];
for i = 1:nC
    for jj = 2:nM
        for s = 1:4
            if isnan(M.cost(i,jj,s)); continue; end
            rr = M.cost(i,jj,s)/M.cost(i,1,s);
            good = M.conv(i,jj,s) == 1 && M.loss(i,jj,s) <= 1e-3;
            mk = 'o';  if ~isTest(i,s); mk = 's'; end
            if good; fc = cols(jj,:); else; fc = 'none'; end
            plot(ax1, i + jit(jj), rr, mk, 'Color', cols(jj,:), 'MarkerFaceColor', fc, 'MarkerSize', 5, ...
                 'HandleVisibility', 'off');
            ls = M.loss(i,jj,s);  if isnan(ls); ls = M.loss300(i,jj,s); end
            plot(ax2, i + jit(jj), max(ls, 1e-8), mk, 'Color', cols(jj,:), 'MarkerFaceColor', fc, ...
                 'MarkerSize', 5, 'HandleVisibility', 'off');
        end
    end
end
for jj = 2:nM
    plot(ax1, nan, nan, 'o', 'Color', cols(jj,:), 'MarkerFaceColor', cols(jj,:), 'DisplayName', methods{jj});
end
yline(ax1, 0.9, 'k:', '0.9 x F', 'HandleVisibility','off');  yline(ax1, 1, 'k-', 'HandleVisibility','off');
yline(ax2, 1e-3, 'k:', '0.1%', 'HandleVisibility','off');
for ax = [ax1 ax2]
    set(ax, 'XTick', 1:nC, 'XTickLabel', {C.name}, 'XTickLabelRotation', 45, ...
            'TickLabelInterpreter', 'none');                  % 'm05_192' must not become a subscript
    xlim(ax, [0.5 nC+0.5]);
end
text(ax2, nC + 0.4, 1.6e-8, 'loss \leq 1e-8 drawn at 1e-8', 'HorizontalAlignment', 'right', 'FontSize', 8);
ylabel(ax1, 'cost / cost of F (true-solve equivalents)');
title(ax1, 'Cost vs F  (filled: stopped by C1-C3, loss <= 0.1%;  square: tuning start)', ...
      'FontWeight','normal','FontSize',9);
ylabel(ax2, 'true loss at stop (at budget 300 if not stopped)');
title(ax2, 'Quality', 'FontWeight', 'normal');
legend(ax1, 'Location', 'northwest');
fn = fullfile(figDir, 'boundary_map.png');
try; exportgraphics(f, fn, 'Resolution', 150); catch; print(f, fn, '-dpng', '-r150'); end
close(f);  fprintf('figure -> %s\n', fn);

B = struct('cells', C, 'methods', {methods}, 'M', M, 'Jstar', Jstar, 'works', works, 'nOk', nOk, ...
           'V', V, 'tuned', tuned, 'explo', explo, 'rPrimary', [0.335 0.209], 'rSens', rSens, 'isTest', isTest);
meta = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
              'rule', 'docs/preregistration.md P5 (11:29:47) + amendments (11:45:05, 14:21:59)');
save(fullfile(q.outDir, 'boundary_map.mat'), 'B', 'meta');
fprintf('saved -> %s\n', fullfile(q.outDir, 'boundary_map.mat'));
end

function s = vd(ok); if ok; s = '成立'; else; s = '**不成立**'; end; end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
