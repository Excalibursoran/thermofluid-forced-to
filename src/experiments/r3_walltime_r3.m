function W = r3_walltime_r3(varargin)
% r3_walltime_r3  S-7 wall-clock confirmation of the R3 line (registered
% 2026-10-10 13:38:40).  Confirms, on a sampled subset and an exclusive machine,
% what the step counts say; it is not a hypothesis of its own.
%
%   W = r3_walltime_r3                   % runs (resumes), then the report
%   W = r3_walltime_r3('analyseOnly', true)
%
%   Points: rng(1015,'twister'); sort(randsample(16, 6)) of the test points.
%   Arms:   C0; the best conventional start (smallest median U2 kEnd over the test
%           points among C0-C3, ties -> smaller mean, then C3, C2, C1); the best
%           learned start (H-R3-1, results/r3/eval.json).
%   Order:  3 repetitions; arms C0, conventional, learned in repetitions 1 and 3,
%           reversed in repetition 2.  3 threads.  Wall clock = r3Run's tWall with
%           the feasibility metrics off; each run's kEnd must equal its stored U2
%           record (otherwise it is not the same computation and the script stops).
ip = inputParser;
ip.addParameter('outDir', fullfile('results','r3'));
ip.addParameter('analyseOnly', false);
ip.parse(varargin{:});  q = ip.Results;
fMat = fullfile(q.outDir, 'walltime_r3.mat');
ed = fullfile(q.outDir, 'eval');  dd = fullfile(q.outDir, 'data');  md = fullfile(q.outDir, 'ml');
S = r3Samples();  Te = S(strcmp({S.set}, 'test'));
rng(1015, 'twister');  pick = sort(randsample(16, 6));  Te = Te(pick);
E = jsondecode(fileread(fullfile(q.outDir, 'eval.json')));
conv = {'C0','C1','C2','C3'};
medK = E.H1.medConv(:).';
meanK = zeros(1, 4);  St16 = S(strcmp({S.set}, 'test'));
for j = 1:4
    kk = zeros(1, 16);
    for i = 1:16
        if j == 1; L = load(fullfile(dd, [St16(i).id '_C0.mat'])); else; L = load(fullfile(ed, sprintf('%s_%s_U2.mat', St16(i).id, conv{j}))); end
        kk(i) = L.rec.kEnd;  if ~L.rec.converged; kk(i) = 1000; end
    end
    meanK(j) = mean(kk);
end
pref = [4 3 2 1];                                   % last tie-break: C3, then C2, C1, C0
[~, o] = sortrows([medK(:), meanK(:), pref(:)]);  bestC = conv{o(1)};
bestL = E.H1.bestLearned;
arms = {'C0', bestC, bestL};
T = struct('rep',{},'id',{},'arm',{},'start',{},'pos',{},'tWall',{},'kEnd',{},'same',{},'date',{});
if exist(fMat, 'file'); L = load(fMat);  T = L.T; end

if ~q.analyseOnly
    maxNumCompThreads(3);
    DB = r3Database();
    fprintf('\n########## R3 墙钟抽样确认：点 %s；臂 %s；%s ##########\n', strjoin({Te.id}, ' '), strjoin(arms, ' / '), ...
            datestr(now,'yyyy-mm-dd HH:MM:SS'));
    for r = 1:3
        ord = 1:3;  if r == 2; ord = 3:-1:1; end
        for i = 1:numel(Te)
            s = Te(i);  p = struct('v', s.v, 'beta', s.beta, 'k', s.k);
            [~, FE] = r3Problem(p);
            for j = 1:3
                a = arms{ord(j)};
                if any([T.rep] == r & strcmp({T.id}, s.id) & strcmp({T.arm}, a)); continue; end
                x0 = startOf(a, p, FE, DB, s.id, md);
                rec = r3Run(p, x0, 'feas', false, 'label', sprintf('wall r%d %s %s', r, s.id, a));
                if strcmp(a, 'C0'); f = fullfile(dd, [s.id '_C0.mat']); else; f = fullfile(ed, sprintf('%s_%s_U2.mat', s.id, a)); end
                L = load(f);  same = rec.kEnd == L.rec.kEnd && rec.converged == L.rec.converged;
                T(end+1) = struct('rep', r, 'id', s.id, 'arm', a, 'start', a, 'pos', j, 'tWall', rec.tWall, ...
                                  'kEnd', rec.kEnd, 'same', same, 'date', datestr(now,'yyyy-mm-dd HH:MM:SS')); %#ok<AGROW>
                save(fMat, 'T');
                fprintf('  r%d %s %-4s：%d 步，%.1f s，与已存运行相同 %d\n', r, s.id, a, rec.kEnd, rec.tWall, same);
                if ~same; error('r3_walltime_r3:repro', '%s %s 未复现已存运行', s.id, a); end
            end
        end
    end
end

%% report: per point, median wall time per arm; ratios against C0
W = struct('ids', {{Te.id}}, 'arms', {arms});
M = nan(numel(Te), 3);  Kp = nan(numel(Te), 3);
for i = 1:numel(Te)
    for j = 1:3
        m = strcmp({T.id}, Te(i).id) & strcmp({T.arm}, arms{j});
        if any(m); M(i, j) = median([T(m).tWall]);  Kp(i, j) = T(find(m, 1)).kEnd; end
    end
end
W.medWall = M;  W.kEnd = Kp;
W.wallRatio = median(M(:, 2:3) ./ M(:, 1), 1, 'omitnan');
W.stepRatio = median(Kp(:, 2:3) ./ Kp(:, 1), 1, 'omitnan');
W.learnedVsConvWall = median(M(:, 3) ./ M(:, 2), 'omitnan');
W.learnedVsConvSteps = median(Kp(:, 3) ./ Kp(:, 2), 'omitnan');
W.allSame = all([T.same]);
fprintf('\n=== R3 墙钟抽样确认（6 个测试点，3 次中位）===\n');
fprintf('相对 C0：%s 墙钟 %.2f、步数 %.2f；%s 墙钟 %.2f、步数 %.2f\n', arms{2}, W.wallRatio(1), W.stepRatio(1), ...
        arms{3}, W.wallRatio(2), W.stepRatio(2));
fprintf('学习对常规：墙钟 %.2f、步数 %.2f；全部与已存运行相同 %d\n', W.learnedVsConvWall, W.learnedVsConvSteps, W.allSame);
W.date = datestr(now,'yyyy-mm-dd HH:MM:SS');
fid = fopen(fullfile(q.outDir, 'walltime_r3.json'), 'w');  fwrite(fid, jsonencode(W));  fclose(fid);
end

function x0 = startOf(a, p, FE, DB, id, md)
switch a
    case 'C0'
        x0 = setPassive(p.v * ones(FE.NEL, 1), FE);
    case {'C1','C2','C3'}
        St = r3Starts(p, DB, FE);  x0 = St.(a);
    case {'L1','L1a'}
        L = load(fullfile(md, sprintf('%s_n64.mat', a)));  x0 = r3PodPredict(L.M, p, FE);
    case 'L2'
        L = load(fullfile(md, 'pred_L2_n64.mat'));
        ids = cellfun(@(c) strtrim(char(c)), cellstr(L.ids), 'UniformOutput', false);
        x0 = setPassive(min(max(L.Xhat(strcmp(ids, id), :).', 0), 1), FE);
end
end
