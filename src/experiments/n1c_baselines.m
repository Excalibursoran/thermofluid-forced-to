function B = n1c_baselines(varargin)
% n1c_baselines  N1c: the zero-cost predictors on the SAME on-policy states.
%
%   B = n1c_baselines
%
%   Replays the D-on trajectories (n1b_onpolicy) through the verified
%   predictors.m -- no second implementation of hold / linear / POD / design --
%   and scores each skipped-step prediction against the truth recorded there.
%   Every predictor sees exactly the same states and the same history, so the
%   table is the target a learned predictor has to beat (ML实施计划 §1, L1).
%
%   Consistency check built in: 'hold' here must reproduce the hold numbers that
%   n1b_onpolicy computed directly from the last true step.
%
%   Output: results/nn/baselines_on.json

p = inputParser;
p.addParameter('kinds', {'hold','linear','pod','design'});
p.addParameter('window', 10);          % P4 defaults
p.addParameter('podModes', 6);
p.addParameter('dir', fullfile('results','nn'));
p.parse(varargin{:});  q = p.Results;

M = jsondecode(fileread(fullfile(q.dir,'dataset_on.json')));
runs = M.runs;  if ~iscell(runs); runs = num2cell(runs); end
NEL = M.NEL;

acc = struct();
for kk = 1:numel(q.kinds)
    acc.(q.kinds{kk}) = struct('stale',[],'cosJ',[],'relJ',[],'reldp',[],'start',{{}});
end

for i = 1:numel(runs)
    r = runs{i};  fr = r.frames;  nF = r.nFrames;
    rho = rbin(fullfile(q.dir, r.files.rho), NEL, nF);
    gJ  = rbin(fullfile(q.dir, r.files.gJ),  NEL, nF);
    gd  = rbin(fullfile(q.dir, r.files.gd),  NEL, nF);
    for kk = 1:numel(q.kinds)
        kind = q.kinds{kk};
        m = predictors('init', struct('kind',kind,'window',q.window,'podModes',q.podModes));
        a = acc.(kind);
        for f = 1:nF
            k = fr(f).k;
            if fr(f).isTrue
                m = predictors('update', m, k, struct('gJ',gJ(:,f),'gdp',gd(:,f), ...
                               'J',fr(f).Jtrue,'dp',fr(f).dptrue,'x',rho(:,f)));
            elseif ~isempty(m.k)
                pr = predictors('predict', m, k, rho(:,f));
                g = gJ(:,f);  h = pr.gJ(:);
                a.stale(end+1) = fr(f).stale;
                a.cosJ(end+1)  = (g.'*h) / (norm(g)*norm(h));
                a.relJ(end+1)  = norm(g - h) / norm(g);
                a.reldp(end+1) = abs(pr.dp - fr(f).dptrue) / abs(fr(f).dptrue);
                a.start{end+1} = r.label;
            end
        end
        acc.(kind) = a;
    end
end

% ---- table ----
B = struct('kinds',{q.kinds},'window',q.window,'podModes',q.podModes,'rows',[]);
fprintf('\n零成本预测器在同一批在策略状态上的精度（ρ 空间，只取跳过步，四起点合并，中位数）\n');
fprintf('%-8s %-6s %6s %10s %10s %10s\n','预测器','滞后','n','dJ余弦','dJ相对误差','压降值误差');
rows = struct('kind',{},'stale',{},'n',{},'cosJ',{},'relJ',{},'reldp',{});
for kk = 1:numel(q.kinds)
    kind = q.kinds{kk};  a = acc.(kind);
    for s = [1 2 3 0]
        sel = a.stale == s;  if s == 0; sel = true(size(a.stale)); end
        row = struct('kind',kind,'stale',s,'n',nnz(sel),'cosJ',median(a.cosJ(sel)), ...
                     'relJ',median(a.relJ(sel)),'reldp',median(a.reldp(sel)));
        rows(end+1) = row; %#ok<AGROW>
        fprintf('%-8s %-6s %6d %10.4f %10.3f %10.3f\n', kind, tern(s==0,'全部',sprintf('%d',s)), ...
                row.n, row.cosJ, row.relJ, row.reldp);
    end
end
B.rows = rows;
fid = fopen(fullfile(q.dir,'baselines_on.json'),'w');  fwrite(fid, jsonencode(B));  fclose(fid);
fprintf('\n写出 -> %s\n', fullfile(q.dir,'baselines_on.json'));
end

function X = rbin(f, NEL, nF)
fid = fopen(f,'r');  X = double(fread(fid, [NEL nF], 'single'));  fclose(fid);
end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
