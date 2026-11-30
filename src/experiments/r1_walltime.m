function W = r1_walltime(varargin)
% r1_walltime  Supporting task R1-0 of the R3 plan: paired wall-clock timing of
% the P5b result "interval 2 + move limit 0.2 saves 17-33% against the best F".
% That number rests on the registered cost model (true-solve equivalents with
% r = 0.335 from one calibration), not on measured time.
%
%   W = r1_walltime                       % all runs (resumes per run), then the report
%   W = r1_walltime('analyseOnly', true)  % report from the stored timings only
%
%   Registered: docs/preregistration.md, R3 section (2026-10-10 10:49:00) and the
%   R1-0 operational addendum (appended before any R1-0 run).
%
%   Arms per start I1-I4, each exactly as its stored run in results/P5 (P5 options,
%   2 threads, maxIter 600):
%     H    K2mv20 x H                (cell K2mv20)
%     F05  F at move limit 0.05      (cell mv05)
%     F10  F at move limit 0.1       (cell K2; F does not depend on the interval)
%     F20  F at move limit 0.2       (cell mv20)
%   The fixed-budget checkpoints are switched off: they polish copies AFTER the
%   loop and never touch the trajectory, but their solves would land in the time.
%   Wall clock = skipRun's R.tLoop (the optimisation loop only, setup excluded).
%   Every timed run must reproduce its stored run (kEnd, nTrue and the per-step
%   design checksum hist.xsum identical); otherwise it is not the run the cost-model
%   number describes, and the script stops.
%
%   Order: one untimed warm-up (F10, I3, 20 iterations); then 3 repetitions, each
%   over I1..I4, with the arm order [H F05 F10 F20] in repetitions 1 and 3 and
%   reversed in repetition 2.
%
%   Reading: per start, med = median of the 3 wall times; best F = the F arm with
%   the smallest med; saving = 1 - med(H)/med(best F).  R1-0 holds iff saving
%   >= 10% on EVERY start where H converges.  Also reported: the measured cost of
%   a skipped step relative to a true step (mean tIter, H runs), against r = 0.335.
%
%   Output: results/r1/walltime.mat (all timings, appended run by run), walltime.json
ip = inputParser;
ip.addParameter('outDir', fullfile('results','r1'));
ip.addParameter('analyseOnly', false);
ip.addParameter('reps', 3);
ip.parse(varargin{:});  q = ip.Results;
if ~exist(q.outDir, 'dir'); mkdir(q.outDir); end
fMat = fullfile(q.outDir, 'walltime.mat');

arms = {'H','F05','F10','F20'};
cellOf = struct('H','K2mv20','F05','mv05','F10','K2','F20','mv20');
methOf = struct('H','H','F05','F','F10','F','F20','F');
stored = @(a, s) fullfile('results','P5', sprintf('%s_%s_%s.mat', cellOf.(a), methOf.(a), s));
starts = {'I1','I2','I3','I4'};
T = struct('rep',{},'start',{},'arm',{},'pos',{},'tLoop',{},'tCall',{},'kEnd',{},'nTrue',{},'nSkip',{}, ...
           'converged',{},'same',{},'tTrue',{},'tSkip',{},'date',{});
if exist(fMat, 'file'); L = load(fMat); T = L.T; end

if ~q.analyseOnly
    maxNumCompThreads(2);
    P = struct();                              % problems, built once per cell
    for a = arms
        c = p5_cells(cellOf.(a{1}));
        [o, FE, X0] = p5_problem(c);
        P.(a{1}) = struct('c', c, 'o', o, 'FE', FE, 'X0', X0);
    end
    fprintf('\n########## R1-0 配对墙钟：%s 起，2 线程 ##########\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));
    w = P.F10;  wo = opts(w.c, 'F', 20, 'warm-up');
    skipRun(w.X0.I3, w.FE, w.o, wo);                                    % untimed warm-up
    for r = 1:q.reps
        ord = arms;  if mod(r, 2) == 0; ord = fliplr(arms); end
        for s = starts
            for j = 1:numel(ord)
                a = ord{j};
                if any([T.rep] == r & strcmp({T.start}, s{1}) & strcmp({T.arm}, a)); continue; end
                Z = P.(a);  op = opts(Z.c, methOf.(a), 600, sprintf('R1-0 r%d %s %s', r, s{1}, a));
                t0 = tic;
                R = skipRun(Z.X0.(s{1}), Z.FE, Z.o, op);
                tCall = toc(t0);
                S0 = load(stored(a, s{1}));
                same = R.kEnd == S0.R.kEnd && R.nTrue == S0.R.nTrue && isequal(R.hist.xsum, S0.R.hist.xsum);
                isT = R.hist.isTrue;
                T(end+1) = struct('rep', r, 'start', s{1}, 'arm', a, 'pos', j, 'tLoop', R.tLoop, 'tCall', tCall, ...
                    'kEnd', R.kEnd, 'nTrue', R.nTrue, 'nSkip', R.nSkip, 'converged', R.converged, 'same', same, ...
                    'tTrue', mean(R.hist.tIter(isT)), 'tSkip', mean(R.hist.tIter(~isT)), ...
                    'date', datestr(now,'yyyy-mm-dd HH:MM:SS')); %#ok<AGROW>
                save(fMat, 'T');
                fprintf('  r%d %s %-3s：%s k = %d（真实 %d / 跳过 %d），循环 %.1f s，与已存运行相同 %d\n', r, s{1}, a, ...
                        tern(R.converged, '收敛', '未收敛'), R.kEnd, R.nTrue, R.nSkip, R.tLoop, same);
                if ~same
                    error('r1_walltime:repro', '%s %s 未复现已存运行（%s），停止', a, s{1}, stored(a, s{1}));
                end
            end
        end
    end
end

%% report
W = struct('starts', {starts}, 'arms', {arms});
med = nan(numel(starts), numel(arms));  conv = false(numel(starts), numel(arms));  n = zeros(size(med));
for i = 1:numel(starts)
    for j = 1:numel(arms)
        m = strcmp({T.start}, starts{i}) & strcmp({T.arm}, arms{j});
        n(i,j) = nnz(m);
        if any(m); med(i,j) = median([T(m).tLoop]);  conv(i,j) = all([T(m).converged]); end
    end
end
Fm = med(:, 2:4);  Fm(~conv(:, 2:4)) = NaN;
[bestT, bi] = min(Fm, [], 2);
saving = 1 - med(:,1) ./ bestT;
hc = conv(:,1);
W.med = med;  W.n = n;  W.conv = conv;  W.bestF = arms(1 + bi(:).');  W.saving = saving.';
W.holds = all(saving(hc) >= 0.10) && any(hc) && all(n(:) >= q.reps);
mH = strcmp({T.arm}, 'H');
W.rMeasured = median([T(mH).tSkip] ./ [T(mH).tTrue]);
W.allSame = all([T.same]);
fprintf('\n=== R1-0（墙钟中位，s；2 线程）===\n');
fprintf('  起点   H(K2mv20)    F05      F10      F20    最好的 F   节省\n');
for i = 1:numel(starts)
    fprintf('  %-4s %9.1f%s %8.1f %8.1f %8.1f    %-4s  %+6.1f%%\n', starts{i}, med(i,1), tern(hc(i), ' ', '*'), ...
            med(i,2:4), W.bestF{i}, 100*saving(i));
end
fprintf('  * H 在该起点未收敛，不进命题\n');
fprintf('  跳过步相对真实步的实测耗时比（H 运行，中位）%.3f（成本模型用 0.335）\n', W.rMeasured);
fprintf('  全部计时运行与已存运行逐步相同：%d\n', W.allSame);
fprintf('==> R1-0（H 收敛的起点上都省 ≥ 10%%）：%s\n', tern(W.holds, '成立', '不成立'));
W.date = datestr(now,'yyyy-mm-dd HH:MM:SS');
W.provenance = struct('matlab', version, 'sha256_skipRun', fileSha256(which('skipRun')), ...
                      'sha256_script', fileSha256([mfilename('fullpath') '.m']));
fid = fopen(fullfile(q.outDir, 'walltime.json'), 'w');  fwrite(fid, jsonencode(W));  fclose(fid);
end

function op = opts(c, method, maxIter, label)
% the P5 run options (p5_run), with the post-loop checkpoints off and quiet output
op = struct('method', method, 'warmup', c.warmup, 'period', c.period, 'maxIter', maxIter, ...
            'checkpoints', [], 'label', label, 'verbose', 0);
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
