function R5b = p5b_report(varargin)
% p5b_report  P5b combination experiment (interval 2 x move limit): verdicts
% C1-C3 exactly as registered (docs/preregistration.md, P5b, 2026-09-19 20:57:08).
%
%   R5b = p5b_report()
%
%   F is reused: F does not depend on the correction interval, so the F runs of
%   K2 / K2mv05 / K2mv20 are the P5 runs of cells K2 / mv05 / mv20.
%   Cost in true-solve equivalents, r = 0.335 (sensitivities 0.19, 0.5).

p = inputParser;
p.addParameter('outDir', fullfile('results','P5'));
p.parse(varargin{:}); q = p.Results;

cells  = {'K2','K2mv05','K2mv20'};
fCell  = {'K2','mv05','mv20'};                 % where each cell's F lives
meths  = {'F','H','HT'};  starts = {'I1','I2','I3','I4'};
rs = [0.335 0.19 0.5];
nC = numel(cells);
S = struct();
for f = {'conv','nTrue','nSkip','J','loss'}; S.(f{1}) = nan(nC, 3, 4); end
cost = nan(nC, 3, 4, 3);
for i = 1:nC
    for j = 1:3
        for s = 1:4
            if j == 1
                fn = fullfile(q.outDir, sprintf('%s_F_%s.mat', fCell{i}, starts{s}));
            else
                fn = fullfile(q.outDir, sprintf('%s_%s_%s.mat', cells{i}, meths{j}, starts{s}));
            end
            if ~exist(fn,'file'); fprintf('  缺少 %s\n', fn); continue; end
            L = load(fn);  R = L.R;
            S.conv(i,j,s) = R.converged;  S.nTrue(i,j,s) = R.nTrue;  S.nSkip(i,j,s) = R.nSkip;
            if R.converged; S.J(i,j,s) = R.final.J; end
            for k = 1:3; cost(i,j,s,k) = R.nTrue + rs(k)*R.nSkip; end
        end
    end
    Jf = squeeze(S.J(i,1,:));  Jstar = min(Jf(squeeze(S.conv(i,1,:)) == 1));
    S.loss(i,:,:) = (S.J(i,:,:) - Jstar)/Jstar;
end

% ---- "works" (P5 definition) ----
works = false(nC, 3, 3);  nOk = zeros(nC, 3, 3);  ratio = nan(nC, 3, 4, 3);
for i = 1:nC
    for j = 2:3
        for k = 1:3
            rr = squeeze(cost(i,j,:,k) ./ cost(i,1,:,k));
            ratio(i,j,:,k) = rr;
            ok = squeeze(S.conv(i,j,:) == 1 & S.loss(i,j,:) <= 1e-3) & rr <= 0.9;
            nOk(i,j,k) = nnz(ok);  works(i,j,k) = nOk(i,j,k) >= 3;
        end
    end
end

fprintf('\n########## P5b · 组合实验：间隔 2 × 移动限（成本 = 真实求解当量）##########\n');
for i = 1:nC
    fprintf('\n%s（F 取自 %s 格）\n', cells{i}, fCell{i});
    for j = 1:3
        fprintf('  %-2s', meths{j});
        for s = 1:4
            fprintf('  %s: %s 真实 %3.0f 跳过 %3.0f 比 %5.3f 损失 %8.1e |', starts{s}, ...
                    tern(S.conv(i,j,s) == 1, '收敛', '未收'), S.nTrue(i,j,s), S.nSkip(i,j,s), ...
                    ratio(i,j,s,1), S.loss(i,j,s));
        end
        if j >= 2
            fprintf('  → 达标 %d/4（r=0.19: %d，r=0.5: %d）%s', nOk(i,j,1), nOk(i,j,2), nOk(i,j,3), ...
                    tern(works(i,j,1), '  **有效**', ''));
        end
        fprintf('\n');
    end
end

medRatio = @(i, j) median(squeeze(ratio(i,j,:,1)), 'omitnan');
V = struct();
V.C1 = works(2,2,1);
V.C2 = all(arrayfun(@(i) medRatio(i,3) < medRatio(i,2), 1:nC));
V.C3 = medRatio(3,2) > medRatio(1,2);
fprintf('\n判定：\n');
fprintf('  C1 间隔 2 × 移动限 0.05 使 H 有效：%s（达标 %d/4）\n', vd(V.C1), nOk(2,2,1));
fprintf('  C2 泰勒压降值在间隔 2 下改善 H（三格 HT 成本比中位都更低）：%s（H→HT：%s）\n', vd(V.C2), ...
        strjoin(arrayfun(@(i) sprintf('%s %.3f→%.3f', cells{i}, medRatio(i,2), medRatio(i,3)), 1:nC, 'uni', 0), '，'));
fprintf('  C3 移动限 0.2 更差（K2mv20 的 H 成本比中位高于 K2）：%s（%.3f vs %.3f）\n', vd(V.C3), ...
        medRatio(3,2), medRatio(1,2));
anyWorks = squeeze(works(:,:,1));
fprintf('  有效的（格, 方法）：\n');
for i = 1:nC
    for j = 2:3
        if anyWorks(i,j); fprintf('     %s × %s\n', cells{i}, meths{j}); end
    end
end
if ~any(anyWorks(:)); fprintf('     无\n'); end

R5b = struct('cells',{cells},'methods',{meths},'S',S,'cost',cost,'ratio',ratio,'rs',rs, ...
             'works',works,'nOk',nOk,'V',V, ...
             'rule','docs/preregistration.md P5b (2026-09-19 20:57:08)', ...
             'date', datestr(now,'yyyy-mm-dd HH:MM:SS'));
save(fullfile(q.outDir, 'combination_P5b.mat'), 'R5b');
fprintf('\nsaved -> %s\n', fullfile(q.outDir, 'combination_P5b.mat'));
end

function s = vd(ok); if ok; s = '成立'; else; s = '**不成立**'; end; end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
