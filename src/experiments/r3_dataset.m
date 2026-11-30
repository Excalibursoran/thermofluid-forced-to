function D = r3_dataset(varargin)
% r3_dataset  S-3 of the R3 line: one full-order optimisation per sample point
% from the uniform start C0 (95 points: 64 training, 16 test, 15 slice).
%
%   D = r3_dataset                      % all points, 3 threads, resumes if interrupted
%   D = r3_dataset('ids', {'T064'})     % a subset (development)
%
%   K-R3-1 (registered) runs FIRST: at p0 = (0.35, 2, 32) the C0 start must equal
%   P3's I1 start and the run must reproduce P3's I1 run bit for bit (240 steps,
%   J = 5.0632078693941844) -- the family contains the P3 problem exactly.  If it
%   does not, nothing else is run.
%
%   Output (results/r3/):
%     samples.csv            the registered sample table (r3Samples)
%     data/<id>_C0.mat       rec (r3Run) per point
%     fields/<id>_x.f32      final design variables, float32, column-major (48x96)
%     fields/<id>_rho.f32    final physical density
%     dataset.json           per-point summary + provenance
ip = inputParser;
ip.addParameter('ids', {});
ip.addParameter('threads', 3);
ip.addParameter('outDir', fullfile('results','r3'));
ip.parse(varargin{:});  q = ip.Results;
maxNumCompThreads(q.threads);
dd = fullfile(q.outDir, 'data');  fd = fullfile(q.outDir, 'fields');
if ~exist(dd,'dir'); mkdir(dd); end
if ~exist(fd,'dir'); mkdir(fd); end

S = r3Samples(fullfile(q.outDir, 'samples.csv'));
if ~isempty(q.ids); S = S(ismember({S.id}, q.ids)); end
% p0 first, so K-R3-1 decides before anything else runs
i0 = find(strcmp({S.id}, 'T064'));
S = S([i0, setdiff(1:numel(S), i0)]);
fprintf('\n########## R3 S-3 数据生成：%d 个点，%d 线程，%s ##########\n', numel(S), q.threads, datestr(now,'yyyy-mm-dd HH:MM:SS'));

tAll = tic;
for i = 1:numel(S)
    s = S(i);  f = fullfile(dd, [s.id '_C0.mat']);
    if exist(f, 'file'); fprintf('  [%s] 已有，跳过\n', s.id); continue; end
    p = struct('v', s.v, 'beta', s.beta, 'k', s.k);
    [~, FE] = r3Problem(p);
    x0 = setPassive(s.v * ones(FE.NEL, 1), FE);
    rec = r3Run(p, x0, 'label', [s.id '-C0']);
    rec.id = s.id;  rec.set = s.set;  rec.order = s.order;  rec.start = 'C0';

    if strcmp(s.id, 'T064')
        L = load(fullfile('results','P3','initial_designs.mat'));
        P3 = load(fullfile('results','P3','run_I1.mat'));
        okX0 = isequal(x0, L.I.I1(:));
        okRun = rec.kEnd == P3.R.kEnd && isequal(rec.final.J, P3.R.final.J) && isequal(rec.x, P3.R.x(:));
        fprintf('  K-R3-1：起点与 P3 I1 相同 %d；步数 %d（P3 %d）；J %.17g（P3 %.17g）；最终设计逐位相同 %d\n', ...
                okX0, rec.kEnd, P3.R.kEnd, rec.final.J, P3.R.final.J, isequal(rec.x, P3.R.x(:)));
        rec.KR31 = struct('x0', okX0, 'run', okRun);
        save(f, 'rec');
        assert(okX0 && okRun, 'r3_dataset:KR31', 'K-R3-1 不通过：参考点不能逐位复现 P3，停止');
    else
        save(f, 'rec');
    end
    wbin(fullfile(fd, [s.id '_x.f32']), rec.x);
    wbin(fullfile(fd, [s.id '_rho.f32']), rec.rho);
    el = toc(tAll);
    fprintf('  [%2d/%d] %-5s v %.4f β %.4f k %2d：收敛 %d，%4d 步，J %.5f，dp/上限 %.4f，自身可行 %d，清晰化可行 %d，Pe %.2f，%.0f s（累计 %.0f s）\n', ...
            i, numel(S), s.id, s.v, s.beta, s.k, rec.converged, rec.kEnd, rec.final.J, ...
            rec.feas.own.dp / (s.beta*308.9026813), rec.feas.own.feasible, rec.feas.crisp.feasible96, ...
            rec.feas.own.PeMax, rec.tWall, el);
end

% ---- summary (from the stored records, so a resumed run summarises everything) ----
S = r3Samples();
rows = struct('id',{},'set',{},'v',{},'beta',{},'k',{},'converged',{},'kEnd',{},'J',{},'dp',{}, ...
              'V',{},'gV',{},'gp',{},'feasible',{},'crispFeasible',{},'grey',{},'PeMax',{},'tWall',{});
for i = 1:numel(S)
    f = fullfile(dd, [S(i).id '_C0.mat']);
    if ~exist(f, 'file'); continue; end
    L = load(f);  r = L.rec;
    rows(end+1) = struct('id',S(i).id,'set',S(i).set,'v',S(i).v,'beta',S(i).beta,'k',S(i).k, ...
        'converged',r.converged,'kEnd',r.kEnd,'J',r.feas.own.J,'dp',r.feas.own.dp,'V',r.feas.own.V, ...
        'gV',r.feas.own.g(1),'gp',r.feas.own.g(2),'feasible',r.feas.own.feasible, ...
        'crispFeasible',r.feas.crisp.feasible96,'grey',r.feas.own.grey,'PeMax',r.feas.own.PeMax, ...
        'tWall',r.tWall); %#ok<AGROW>
end
tr = strcmp({rows.set}, 'train');
D = struct('rows', rows, 'nPoints', numel(rows), ...
           'trainConvergedFrac', mean([rows(tr).converged]), ...
           'date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'threads', q.threads, ...
           'version', strtrim(fileread('VERSION')));
src = {'r3_dataset','r3Run','r3Problem','r3Samples','r3Feasibility','fullOrderRun','evalDesign', ...
       'mmaStep','kktResidual','crispReanalysis','crispSolve','abSetupThermofluid','reference_case'};
D.provenance = struct('files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)}, ...
                      'matlab', version, 'samplesSha256', fileSha256(fullfile(q.outDir,'samples.csv')));
fid = fopen(fullfile(q.outDir, 'dataset.json'), 'w');  fwrite(fid, jsonencode(D));  fclose(fid);
fprintf('\n完成 %d 个点；训练点收敛率 %.3f（登记要求 ≥ 0.90）；用时 %.0f s\n', numel(rows), D.trainConvergedFrac, toc(tAll));
end

function wbin(f, X)
fid = fopen(f, 'w');  fwrite(fid, single(X), 'single');  fclose(fid);
end
