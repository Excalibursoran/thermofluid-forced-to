function r3_learned(varargin)
% r3_learned  S-6 / S-7 of the R3 line on the MATLAB side (registered 2026-10-10
% 10:49:00; operational details 13:38:40): fit L1 / L1a, then run U2 (warm start,
% maxIter 1000) and U1 (repair, budget 20) from the learned starts -- and, for the
% learning curve, from C1-C3 built on the smaller databases.  The runs use the
% same code as the gate (r3Run, r3U1).
%
%   r3_learned('fitOnly', true)                         % fit L1, L1a for n = 16, 32, 64
%   r3_learned('methods', {'L1','L1a'})                 % n = 64: test + slice points
%   r3_learned('methods', {'L2'})                       % needs results/r3/ml/pred_L2_n64.mat
%   r3_learned('methods', {'C1','C2','C3','L1','L1a'}, 'n', 16)   % learning curve: test points
%   r3_learned(..., 'ids', {...})                       % one parallel worker's share
%
%   Records: results/r3/eval/<id>_<M>_U2.mat, <id>_<M>_U1.mat         (n = 64)
%            results/r3/eval/<id>_<M>-n<n>_U2.mat, ..._U1.mat          (n = 16, 32)
%   Models:  results/r3/ml/L1_n<n>.mat, L1a_n<n>.mat  (fitted once by 'fitOnly',
%            before any parallel worker starts, then only read)
ip = inputParser;
ip.addParameter('methods', {'L1','L1a'});
ip.addParameter('n', 64);
ip.addParameter('ids', {});
ip.addParameter('threads', 3);
ip.addParameter('fitOnly', false);
ip.addParameter('outDir', fullfile('results','r3'));
ip.parse(varargin{:});  q = ip.Results;
maxNumCompThreads(q.threads);
md = fullfile(q.outDir, 'ml');  ed = fullfile(q.outDir, 'eval');
S = r3Samples();
trainIds = {S(strcmp({S.set}, 'train')).id};

if q.fitOnly
    for n = [16 32 64]
        DB = r3Database(trainIds(1:n));
        for a = [false true]
            nm = sprintf('%s_n%d', tern(a, 'L1a', 'L1'), n);
            f = fullfile(md, [nm '.mat']);
            if exist(f, 'file'); continue; end
            M = r3PodFit(DB, a);  M.date = datestr(now,'yyyy-mm-dd HH:MM:SS');
            save(f, 'M');
            fprintf('  %s：%d 个训练点，%d 个模态，累计能量 %.4f，拟合 %.1f s\n', nm, numel(DB.ids), M.r, M.energy, M.tFit);
        end
    end
    return
end

n = q.n;  sfx = '';  if n ~= 64; sfx = sprintf('-n%d', n); end
if n == 64; S = S(ismember({S.set}, {'test','slice'})); else; S = S(strcmp({S.set}, 'test')); end
if ~isempty(q.ids); S = S(ismember({S.id}, q.ids)); end
DB = r3Database(trainIds(1:n));
mods = struct();
for m = intersect(q.methods, {'L1','L1a'})
    L = load(fullfile(md, sprintf('%s_n%d.mat', m{1}, n)));  mods.(m{1}) = L.M;
end
if any(strcmp(q.methods, 'L2'))
    L = load(fullfile(md, sprintf('pred_L2_n%d.mat', n)));
    l2ids = cellfun(@(c) strtrim(char(c)), cellstr(L.ids), 'UniformOutput', false);
    l2X = L.Xhat;  l2w = L.width;
end
fprintf('\n########## R3 S-7：%s，n = %d，%d 个点，%s ##########\n', strjoin(q.methods, ' '), n, numel(S), ...
        datestr(now,'yyyy-mm-dd HH:MM:SS'));
tAll = tic;
for i = 1:numel(S)
    s = S(i);  p = struct('v', s.v, 'beta', s.beta, 'k', s.k);
    [~, FE] = r3Problem(p);
    for m = q.methods
        switch m{1}
            case {'C1','C2','C3'}
                St = r3Starts(p, DB, FE);  x0 = St.(m{1});
            case {'L1','L1a'}
                x0 = r3PodPredict(mods.(m{1}), p, FE);
            case 'L2'
                r = find(strcmp(l2ids, s.id));
                assert(numel(r) == 1, 'r3_learned:L2', 'pred_L2_n%d 中没有 %s', n, s.id);
                x0 = setPassive(min(max(l2X(r, :).', 0), 1), FE);
            otherwise
                error('r3_learned:method', '未知方法 %s', m{1});
        end
        tag = [m{1} sfx];
        f = fullfile(ed, sprintf('%s_%s_U2.mat', s.id, tag));
        if ~exist(f, 'file')
            rec = r3Run(p, x0, 'label', sprintf('%s-%s', s.id, tag));
            rec.id = s.id;  rec.set = s.set;  rec.start = m{1};  rec.n = n;
            if strcmp(m{1}, 'L2'); rec.width = l2w; end
            save(f, 'rec');
        end
        f = fullfile(ed, sprintf('%s_%s_U1.mat', s.id, tag));
        if ~exist(f, 'file')
            rec = r3U1(p, x0, 'label', sprintf('%s-%s-U1', s.id, tag));
            rec.id = s.id;  rec.set = s.set;  rec.start = m{1};  rec.n = n;
            save(f, 'rec');
        end
    end
    fprintf('  [%2d/%d] %-4s 完成（累计 %.0f s）\n', i, numel(S), s.id, toc(tAll));
end
end

function s = tern(c, a, b); if c; s = a; else; s = b; end; end
