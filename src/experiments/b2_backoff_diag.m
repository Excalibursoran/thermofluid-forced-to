function D = b2_backoff_diag(outDir, pattern, outName)
% b2_backoff_diag  POST-HOC diagnosis of the experiment-B runs (not registered;
% read-only on results/backoff/B_*.mat; changes no verdict).
%
%   Why does a back-off run not stop?  For every run, on the TRUE steps after
%   warm-up and in the last 50 steps:
%     - which of C1 (feasible) / C2 (small steps) / C3 (KKT) hold at the end
%     - g_p at true steps: fraction > 1e-3, median, min / max, sign flips
%     - the same for g_V
%     - rms step: median over the last 50 steps vs the 1e-3 threshold
%     - eps_KKT range over the last 10 true steps
%     - at skipped steps: the predicted g_p the optimiser saw (with back-off)
%       and its fraction active (> -1e-3), and the recorded truth g_p there
%       (diagnostic mode) -- did the design actually stay inside the limit?
%   Output: results/backoff/diag.json and a printed table.
if nargin < 1 || isempty(outDir); outDir = fullfile('results','backoff'); end
if nargin < 2 || isempty(pattern); pattern = 'B_*.mat'; end       % B' runs: 'Bp_NN_*.mat', outName 'diag_prime.json'
if nargin < 3 || isempty(outName); outName = 'diag.json'; end
fs = dir(fullfile(outDir, pattern));
rows = {};
fprintf('\n%-4s %-6s %-3s | 末段 C1/C2/C3 | 真实步 g_p>1e-3 %% | g_p 中位 / 最小 / 最大（真实步，k>20） | 翻转 | g_V>1e-3 %% | 步长中位（末 50） | ε_KKT 末 10 步 | 跳过步：所见 g_p 活跃 %%，真值 g_p 中位，真值超限 %%\n', '方法','档','起点');
for i = 1:numel(fs)
    L = load(fullfile(fs(i).folder, fs(i).name));  R = L.R;  H = R.hist;
    k = numel(H.gp);  t = find(H.isTrue);  t = t(t > 20);  sk = find(~H.isTrue);
    last50 = max(1, k-49):k;  tl = t(end-min(9, numel(t)-1):end);
    gp = H.gp(t);
    r = struct('method', R.method, 'level', R.level, 'start', R.start, 'converged', R.converged, 'kEnd', k, ...
        'cEnd', double(H.c(t(end),:)), 'c2AnyLast10', any(H.c(tl,2)), 'c3AnyLast10', any(H.c(tl,3)), ...
        'gpViol', mean(gp > 1e-3), 'gpMed', median(gp), 'gpMin', min(gp), 'gpMax', max(gp), ...
        'gpFlips', nnz(abs(diff(sign(gp))) > 0), 'gVViol', mean(H.gV(t) > 1e-3), ...
        'stepMedLast50', median(H.stepRms(last50)), 'stepMaxLast50', max(H.stepRms(last50)), ...
        'kktMinLast10', min(H.kkt(tl)), 'kktMaxLast10', max(H.kkt(tl)), ...
        'seenGpActiveSkip', mean(H.gp(sk) > -1e-3), 'seenGpMedSkip', median(H.gp(sk)), ...
        'trueGpMedSkip', NaN, 'trueGpViolSkip', NaN, 'mMed', median(H.mBack(sk)));
    if isfield(H, 'err')
        g = H.err.gpTrue(sk);  g = g(~isnan(g));
        r.trueGpMedSkip = median(g);  r.trueGpViolSkip = mean(g > 1e-3);
    end
    rows{end+1} = r; %#ok<AGROW>
    fprintf('%-4s %-6s %-3s | %d/%d/%d (末10步 C2 %d C3 %d) | %5.1f%% | %+.4f / %+.4f / %+.4f | %3d | %5.1f%% | %.1e (max %.1e) | %.2e–%.2e | %5.1f%%, %+.4f, %5.1f%%\n', ...
        r.method, r.level, r.start, r.cEnd(1), r.cEnd(2), r.cEnd(3), r.c2AnyLast10, r.c3AnyLast10, 100*r.gpViol, r.gpMed, r.gpMin, r.gpMax, r.gpFlips, ...
        100*r.gVViol, r.stepMedLast50, r.stepMaxLast50, r.kktMinLast10, r.kktMaxLast10, 100*r.seenGpActiveSkip, r.trueGpMedSkip, 100*r.trueGpViolSkip);
end
D = struct('rows', [rows{:}], 'date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'note', '事后诊断，未登记，不改判定');
fid = fopen(fullfile(outDir, outName), 'w');  fwrite(fid, jsonencode(D));  fclose(fid);
end
