function H = r3_hard(varargin)
% r3_hard  S-8 of the R3 line, hard conditions R3-c (registered 2026-10-10
% 10:49:00): p0 and the first three test points, solid-to-fluid conductivity
% ratio 10 and 30 (o.kSolid 0.1, 0.3; the data were made at 3), from three starts,
% maxIter 600 as in P5:
%
%   C0   uniform x = v
%   REL  the related-condition warm start: the same point's optimum at ratio 3
%        (its S-3 C0 run) -- non-ML
%   L2   the network's prediction (n = 64).  Its inputs do not contain the
%        conductivity ratio, so it predicts the ratio-3 layout: out of
%        distribution by construction, reported alongside only
%
%   H = r3_hard                       % runs (resumes), then the report
%   H = r3_hard('analyseOnly', true)
%   H-R3-3 (exploratory): at ratio 30, REL converges at more of the 4 points than C0.
%   Records: results/r3/hard/<id>_k<10|30>_<start>.mat; report results/r3/hard.json
ip = inputParser;
ip.addParameter('ids', {'T064','E01','E02','E03'});
ip.addParameter('starts', {'C0','REL','L2'});
ip.addParameter('threads', 3);
ip.addParameter('outDir', fullfile('results','r3'));
ip.addParameter('analyseOnly', false);
ip.parse(varargin{:});  q = ip.Results;
hd = fullfile(q.outDir, 'hard');  if ~exist(hd, 'dir'); mkdir(hd); end
S = r3Samples();  ks = [0.1 0.3];  tagK = {'k10','k30'};
if ~q.analyseOnly
    maxNumCompThreads(q.threads);
    if any(strcmp(q.starts, 'L2'))
        L = load(fullfile(q.outDir, 'ml', 'pred_L2_n64.mat'));
        l2ids = cellfun(@(c) strtrim(char(c)), cellstr(L.ids), 'UniformOutput', false);  l2X = L.Xhat;
    end
    for i = 1:numel(q.ids)
        s = S(strcmp({S.id}, q.ids{i}));  p = struct('v', s.v, 'beta', s.beta, 'k', s.k);
        R0 = load(fullfile(q.outDir, 'data', [s.id '_C0.mat']));
        for j = 1:2
            [~, FE] = r3Problem(p, 'kSolid', ks(j));
            for st = q.starts
                f = fullfile(hd, sprintf('%s_%s_%s.mat', s.id, tagK{j}, st{1}));
                if exist(f, 'file'); continue; end
                switch st{1}
                    case 'C0';  x0 = setPassive(s.v * ones(FE.NEL, 1), FE);
                    case 'REL'; x0 = setPassive(R0.rec.x(:), FE);
                    case 'L2';  x0 = setPassive(min(max(l2X(strcmp(l2ids, s.id), :).', 0), 1), FE);
                end
                rec = r3Run(p, x0, 'maxIter', 600, 'kSolid', ks(j), 'label', sprintf('%s-%s-%s', s.id, tagK{j}, st{1}));
                rec.id = s.id;  rec.start = st{1};
                save(f, 'rec');
                fprintf('  %s %s %-3s：%s，%d 步，J %.5f\n', s.id, tagK{j}, st{1}, tern(rec.converged, '收敛', '未收敛'), ...
                        rec.kEnd, rec.feas.own.J);
            end
        end
    end
end

%% report
H = struct('ids', {q.ids}, 'starts', {q.starts}, 'kSolid', ks);
for j = 1:2
    C = false(numel(q.ids), numel(q.starts));  K = nan(size(C));  J = nan(size(C));  F = false(size(C));
    for i = 1:numel(q.ids)
        for t = 1:numel(q.starts)
            f = fullfile(hd, sprintf('%s_%s_%s.mat', q.ids{i}, tagK{j}, q.starts{t}));
            if ~exist(f, 'file'); continue; end
            L = load(f);  C(i, t) = L.rec.converged;  K(i, t) = L.rec.kEnd;  J(i, t) = L.rec.feas.own.J;  F(i, t) = L.rec.feas.own.feasible;
        end
    end
    H.(tagK{j}) = struct('conv', C, 'kEnd', K, 'J', J, 'feasible', F, 'convRate', mean(C, 1));
    fprintf('\n导热比 %d：收敛率 %s；步数 %s\n', round(ks(j)/0.01), ...
            strjoin(arrayfun(@(t) sprintf('%s %d/%d', q.starts{t}, nnz(C(:, t)), numel(q.ids)), 1:numel(q.starts), 'uni', 0), '，'), mat2str(K));
end
iC = find(strcmp(q.starts, 'C0'));  iR = find(strcmp(q.starts, 'REL'));
H.H3 = H.k30.convRate(iR) > H.k30.convRate(iC);
fprintf('H-R3-3（导热比 30 时相关条件热启动的收敛率高于均匀起点）：%s\n', tern(H.H3, '成立', '不成立'));
H.date = datestr(now,'yyyy-mm-dd HH:MM:SS');
fid = fopen(fullfile(q.outDir, 'hard.json'), 'w');  fwrite(fid, jsonencode(H));  fclose(fid);
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
