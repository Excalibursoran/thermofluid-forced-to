function tuned = p5_tune(varargin)
% p5_tune  Choose the correction settings of HC on the TUNING data only
% (reference cell, starts I1 and I2), by the rule registered in
% docs/preregistration.md (P5), and freeze them in results/P5/tuned.mat.
%
%   tuned = p5_tune('run', true,  'rounds', 1)     % run round 1, then select
%   tuned = p5_tune('run', false, 'rounds', [1 2]) % select over both rounds
%
%   ROUND 1 (registered 11:29:47): margin m in {0.005, 0.02, 0.05}
%       x endgame kappa in {0.02, 0.05, 0.1} x drift d in {Inf, 0.05}.
%   ROUND 2 (registered amendment, see preregistration): round 1 degenerated to F
%       on every combination (endgame at k = 21, margin firing on an active
%       constraint).  Violation tolerance tau in {0.001, 0.01} (margin = -tau:
%       trigger only if the predicted g_p >= +tau) x skipped-step move limit
%       moveSkip in {0.02, 0.05} x endgame kappa in {off, 1e-3}; drift off.
%   RULE: among combinations that stop by C1-C3 on BOTH tuning starts with a
%   loss <= 0.1%, the smallest mean cost ratio (true-solve equivalents vs F);
%   ties by fewer true solves.  If none qualifies, the most stops, then the
%   smallest mean cost ratio -- flagged, not hidden.  Selection is over the union
%   of the requested rounds.

p = inputParser;
p.addParameter('run', false);
p.addParameter('rounds', [1 2]);
p.addParameter('outDir', fullfile('results','P5'));
p.addParameter('outFile', 'tuned.mat');       % 'exploratory.mat' for the round-2-only selection
p.parse(varargin{:}); q = p.Results;
tDir = fullfile(q.outDir, 'tune');
if ~exist(tDir,'dir'); mkdir(tDir); end

starts = {'I1','I2'};
jStar = 5.06320;  r = 0.335;       % registered cost of a skipped step in true-solve units (96x48 calibration)
F = load(fullfile('results','P4','perf_I1_F.mat'));  nF.I1 = F.R.nTrue;
F = load(fullfile('results','P4','perf_I2_F.mat'));  nF.I2 = F.R.nTrue;

combos = struct('round',{},'m',{},'kappa',{},'d',{},'moveSkip',{},'tag',{});
if any(q.rounds == 1)
    for m = [0.005 0.02 0.05]
        for kap = [0.02 0.05 0.1]
            for d = [Inf 0.05]
                combos(end+1) = struct('round',1,'m',m,'kappa',kap,'d',d,'moveSkip',NaN, ...
                                       'tag',sprintf('tune_m%g_k%g_d%g', m, kap, d)); %#ok<AGROW>
            end
        end
    end
end
if any(q.rounds == 2)
    for tau = [0.001 0.01]
        for ms = [0.02 0.05]
            for kap = [NaN 1e-3]
                combos(end+1) = struct('round',2,'m',-tau,'kappa',kap,'d',Inf,'moveSkip',ms, ...
                                       'tag',sprintf('tune2_t%g_s%g_k%g', tau, ms, kap)); %#ok<AGROW>
            end
        end
    end
end

rows = struct('round',{},'m',{},'kappa',{},'d',{},'moveSkip',{},'nStop',{},'ratio',{},'nTrue',{},'loss',{});
for c = combos
    trig = struct('margin', c.m, 'kkt', c.kappa, 'drift', c.d);
    if q.run
        p5_run('ref', {'HC'}, starts, 'trig', trig, 'moveSkip', c.moveSkip, 'tag', fullfile('tune', c.tag));
    end
    nStop = 0;  ratio = [];  nT = [];  loss = [];
    for s = starts
        Rm = load(fullfile(tDir, sprintf('%s_HC_%s.mat', c.tag, s{1})));  R = Rm.R;
        ratio(end+1) = (R.nTrue + r*R.nSkip) / nF.(s{1});  nT(end+1) = R.nTrue; %#ok<AGROW>
        if R.converged
            loss(end+1) = (R.final.J - jStar)/jStar; %#ok<AGROW>
            if loss(end) <= 1e-3; nStop = nStop + 1; end
        else
            loss(end+1) = NaN; %#ok<AGROW>
        end
    end
    rows(end+1) = struct('round',c.round,'m',c.m,'kappa',c.kappa,'d',c.d,'moveSkip',c.moveSkip, ...
                         'nStop',nStop,'ratio',mean(ratio),'nTrue',mean(nT),'loss',max(loss)); %#ok<AGROW>
end

fprintf('\n########## P5 调参（参考格，I1、I2；轮次 %s）##########\n', mat2str(q.rounds));
fprintf('%5s %8s %7s %6s %8s %6s %10s %8s %10s\n', '轮', 'm', 'kappa', 'd', '跳步移动限', '停止', '成本比', '真实求解', '最大损失');
for w = rows
    fprintf('%5d %8.3f %7.3g %6g %8.3g %6d %10.3f %8.1f %10.2e\n', w.round, w.m, w.kappa, w.d, ...
            w.moveSkip, w.nStop, w.ratio, w.nTrue, w.loss);
end
ok = [rows.nStop] == 2;
if any(ok)
    cand = find(ok);
    [~, o2] = sortrows([[rows(cand).ratio].', [rows(cand).nTrue].']);
    pick = cand(o2(1));  flag = '';
else
    [~, o2] = sortrows([-[rows.nStop].', [rows.ratio].']);
    pick = o2(1);  flag = '没有组合在两个调参起点上都收敛：按"收敛最多、成本最低"选出，结论须标注';
end
w = rows(pick);
tuned = struct('trig', struct('margin', w.m, 'kkt', w.kappa, 'drift', w.d), 'moveSkip', w.moveSkip, ...
               'row', w, 'grid', rows, 'flag', flag, 'rounds', q.rounds, ...
               'rule', 'docs/preregistration.md P5 + amendment', 'date', datestr(now,'yyyy-mm-dd HH:MM:SS'));
save(fullfile(q.outDir, q.outFile), 'tuned');
fprintf('-> 冻结：轮 %d，m = %g, kappa = %g, d = %g, moveSkip = %g（停止 %d/2，成本比 %.3f）%s\n', ...
        w.round, w.m, w.kappa, w.d, w.moveSkip, w.nStop, w.ratio, flag);
end
