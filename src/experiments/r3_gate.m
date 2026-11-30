function G = r3_gate(varargin)
% r3_gate  S-5 of the R3 line: the non-ML runs the gate G-R3 is computed from,
% on the 16 test points (the gate) and the 15 slice points (reported only).
%
%   G = r3_gate                         % all runs (resumes), then r3GateReport
%   G = r3_gate('analyseOnly', true)    % only the report from stored records
%   r3_gate('ids', {...}, 'report', false)   % one worker of a parallel split: runs
%                                       % only, no (partial) report.  Results do not
%                                       % depend on the split (fixed 3 threads per
%                                       % run); the wall times of runs made side by
%                                       % side are NOT used for any timing claim.
%
%   Per point (registered 2026-10-10 10:49:00):
%     U2  warm start -> full optimisation (maxIter 1000) from C1, C2, C3 and the
%         ORACLE start (the point's own C0 optimum); C0 itself was run in S-3
%     U1  repair with 20 true solves from C1, C2, C3 (r3U1)
%     F20 the budget-matched standard optimisation: C0 for 20 iterations
%   Nothing here is learned; the gate reads only these runs.
%
%   Output: results/r3/eval/<id>_<start>_U2.mat, <id>_<start>_U1.mat, <id>_F20.mat,
%           results/r3/gate.json (r3GateReport)
ip = inputParser;
ip.addParameter('ids', {});
ip.addParameter('threads', 3);
ip.addParameter('outDir', fullfile('results','r3'));
ip.addParameter('analyseOnly', false);
ip.addParameter('report', true);
ip.parse(varargin{:});  q = ip.Results;
maxNumCompThreads(q.threads);
ed = fullfile(q.outDir, 'eval');  if ~exist(ed,'dir'); mkdir(ed); end

if ~q.analyseOnly
    S = r3Samples();
    S = S(ismember({S.set}, {'test','slice'}));
    if ~isempty(q.ids); S = S(ismember({S.id}, q.ids)); end
    DB = r3Database();
    fprintf('\n########## R3 S-5 关口运行：%d 个点，数据库 %d 个最优设计（排除未收敛 %d），%s ##########\n', ...
            numel(S), numel(DB.ids), numel(DB.excluded), datestr(now,'yyyy-mm-dd HH:MM:SS'));
    tAll = tic;
    for i = 1:numel(S)
        s = S(i);  p = struct('v', s.v, 'beta', s.beta, 'k', s.k);
        L = load(fullfile(q.outDir, 'data', [s.id '_C0.mat']));
        [~, FE] = r3Problem(p);
        [St, info] = r3Starts(p, DB, FE);
        St.OR = L.rec.x;
        for st = {'C1','C2','C3','OR'}
            f = fullfile(ed, sprintf('%s_%s_U2.mat', s.id, st{1}));
            if exist(f, 'file'); continue; end
            rec = r3Run(p, St.(st{1}), 'label', sprintf('%s-%s', s.id, st{1}));
            rec.id = s.id;  rec.set = s.set;  rec.start = st{1};  rec.startInfo = info;
            save(f, 'rec');
        end
        for st = {'C1','C2','C3'}
            f = fullfile(ed, sprintf('%s_%s_U1.mat', s.id, st{1}));
            if exist(f, 'file'); continue; end
            rec = r3U1(p, St.(st{1}), 'label', sprintf('%s-%s-U1', s.id, st{1}));
            rec.id = s.id;  rec.set = s.set;  rec.start = st{1};  rec.startInfo = info;
            save(f, 'rec');
        end
        f = fullfile(ed, sprintf('%s_F20.mat', s.id));
        if ~exist(f, 'file')
            rec = r3Run(p, St.C0, 'maxIter', 20, 'label', sprintf('%s-F20', s.id));
            rec.id = s.id;  rec.set = s.set;  rec.start = 'F20';
            save(f, 'rec');
        end
        fprintf('  [%2d/%d] %-4s 完成（累计 %.0f s）\n', i, numel(S), s.id, toc(tAll));
    end
end
G = [];
if q.report; G = r3GateReport(q.outDir); end
end
