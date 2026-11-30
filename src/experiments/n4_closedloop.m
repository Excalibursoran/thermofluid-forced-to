function S = n4_closedloop(varargin)
% n4_closedloop  N4: the learned predictor inside the optimisation loop.
%
%   S = n4_closedloop                    % H-N3 (P4 protocol) then H-N4 (P5b)
%   S = n4_closedloop('part', 'N3')      % only one of them
%
%   H-N3  P4 protocol: warmup 20, period 4, maxIter 600, jStar 5.06320, 3 threads.
%         Methods NN (whole physics skipped, like H) and ANN (flow + dp exact,
%         like A').  Each start uses the weights trained WITHOUT it -- the
%         leave-one-start-out protocol carried into the loop.  Diagnostic mode is
%         on: the truth is computed at every step and never used, so the errors of
%         the network ON ITS OWN TRAJECTORY are recorded (P4 showed diag does not
%         change the trajectory: H4, 24/24).
%   H-N4  P5b protocol: cell K2mv20 (interval 2, move 0.2), start I2, 2 threads.
%         Control first: method H must reproduce results/P5/K2mv20_H_I2.mat bit
%         for bit; only then is the NN run, with the fold-I2 weights.
%
%   Registered: docs/preregistration.md, N section (2026-09-24 11:23:19).
%   Output: results/nn/cl_<method>_<start>.mat, cl_K2mv20_<method>_I2.mat,
%           closedloop.json

p = inputParser;
p.addParameter('part', 'all');
p.addParameter('starts', {'I1','I2','I3','I4'});
p.addParameter('methods', {'NN','ANN'});
p.parse(varargin{:});  q = p.Results;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
runsDir = fullfile(root, 'ml', 'runs');
out = fullfile('results', 'nn');
Sum = jsondecode(fileread(fullfile(runsDir, 'summary.json')));
weights = @(s) fullfile(runsDir, sprintf('fold_%s_b%d.pt', s, Sum.folds.(s).pick));
S = struct('N3', [], 'N4', []);

if any(strcmp(q.part, {'all','N3'}))
    maxNumCompThreads(3);
    o  = reference_case(96);
    FE = abSetupThermofluid(o);
    L  = load(fullfile('results','P3','initial_designs.mat'));
    rows = {};
    for mth = q.methods
        for s = q.starts
            nnS = struct('weights', weights(s{1}), 'base', Sum.folds.(s{1}).pick);
            opt = struct('method', mth{1}, 'jStar', 5.06320, 'label', sprintf('%s-%s', s{1}, mth{1}), ...
                         'verbose', 200, 'diag', true, 'nn', nnS);
            R = skipRun(L.I.(s{1}), FE, o, opt);
            R.start = s{1};
            save(fullfile(out, sprintf('cl_%s_%s.mat', mth{1}, s{1})), 'R');
            rows{end+1} = summarise(R, mth{1}, s{1}, 5.06320); %#ok<AGROW>
        end
    end
    S.N3 = [rows{:}];
    nnH = S.N3(strcmp({S.N3.method}, 'NN'));
    fprintf('\nH-N3（NN-H 在 ≥ 3/4 起点按 C1–C3 收敛；保持式 0/4）：%d/4 -> %s\n', ...
            nnz([nnH.converged]), tern(nnz([nnH.converged]) >= 3, '成立', '不成立'));
end

if any(strcmp(q.part, {'all','N4'}))
    maxNumCompThreads(2);
    c = p5_cells('K2mv20');
    [o, FE, X0, info] = p5_problem(c);
    base = struct('warmup', c.warmup, 'period', c.period, 'maxIter', 600, 'checkpoints', 300, 'verbose', 200);
    ctl = base;  ctl.method = 'H';  ctl.label = 'K2mv20 I2 H(对照)';
    Rh = skipRun(X0.I2, FE, o, ctl);
    Ref = load(fullfile('results','P5','K2mv20_H_I2.mat'));
    same = isequal(Rh.hist.xsum, Ref.R.hist.xsum) && isequal(Rh.hist.gp, Ref.R.hist.gp);
    fprintf('\n对照：K2mv20 × H × I2 与 P5b 已存运行 %s\n', tern(same, '逐位相同', '**不同**'));
    save(fullfile(out, 'cl_K2mv20_H_I2.mat'), 'Rh');
    nnr = base;  nnr.method = 'NN';  nnr.label = 'K2mv20 I2 NN';
    nnr.nn = struct('weights', weights('I2'), 'base', Sum.folds.I2.pick);
    R = skipRun(X0.I2, FE, o, nnr);
    R.start = 'I2';  R.cell = c;  R.info = info;
    save(fullfile(out, 'cl_K2mv20_NN_I2.mat'), 'R');
    S.N4 = struct('controlSame', same, 'H', cycle(Rh), 'NN', cycle(R));
    fprintf('H-N4（NN 在 K2mv20 × I2 仍不收敛）：NN %s -> %s\n', ...
            tern(R.converged, sprintf('收敛（k = %d）', R.kEnd), '未收敛'), tern(~R.converged, '成立', '不成立'));
end

S.provenance = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, ...
                      'sha256_skipRun', fileSha256(which('skipRun')), 'sha256_nnPredict', fileSha256(which('nnPredict')));
fid = fopen(fullfile(out, 'closedloop.json'), 'w');  fwrite(fid, jsonencode(S));  fclose(fid);
end

function r = summarise(R, mth, s, jStar)
H = R.hist;  t = H.isTrue;  sk = ~t & ~isnan(H.err.cosJ);
r = struct('method', mth, 'start', s, 'converged', R.converged, 'kEnd', R.kEnd, ...
           'nTrue', R.nTrue, 'nSkip', R.nSkip, 'Jfinal', R.final.J, 'loss', (R.final.J - jStar)/jStar, ...
           'gpViolTrue', mean(H.gp(t & (1:numel(t)).' > 20) > 1e-3), ...
           'gVViolTrue', mean(H.gV(t & (1:numel(t)).' > 20) > 1e-3), ...
           'ownCosJ', median(H.err.cosJ(sk)), 'ownRelJ', median(H.err.relJ(sk)), ...
           'ownAbsDpRel', median(abs(H.err.dpRel(sk))), 'medianStepRms', median(H.stepRms, 'omitnan'));
fprintf(['  %-4s %s：%s，k = %d（真实 %d / 跳过 %d），终值损失 %+.2e | 真实步压降超限 %.0f%%、体积超限 %.0f%% ' ...
         '| 在自身轨迹上：余弦 %.3f、相对误差 %.3f、|压降值误差| %.3f | rms 步长中位 %.1e\n'], mth, s, ...
        tern(r.converged, '收敛', '未收敛'), r.kEnd, r.nTrue, r.nSkip, r.loss, 100*r.gpViolTrue, 100*r.gVViolTrue, ...
        r.ownCosJ, r.ownRelJ, r.ownAbsDpRel, r.medianStepRms);
end

function c = cycle(R)
% the I2 limit-cycle signature: last 50 steps, true steps only
H = R.hist;  k = numel(H.gp);  idx = find(H.isTrue((max(1,k-49)):k)) + max(1,k-49) - 1;
g = H.gp(idx);
c = struct('converged', R.converged, 'kEnd', R.kEnd, 'nTrueLast50', numel(idx), 'nViol', nnz(g > 0), ...
           'gpMin', min(g), 'gpMax', max(g), 'flips', nnz(abs(diff(sign(g))) > 0), ...
           'kktMin', min(H.kkt(idx)), 'kktMax', max(H.kkt(idx)));
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
