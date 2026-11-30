function A = n6_cell(varargin)
% n6_cell  N6 (H-N6): on-policy data for ANOTHER physics cell, to test whether
% the learned predictor generalises beyond the reference physics.
%
%   A = n6_cell                       % cell k10 (k_s/k_f = 10), four starts
%
%   Replays the stored P5 runs <cell>_H_<start> (method H, the cell's warmup and
%   period, maxIter 600, P5 test-cell threads = 2) with diagnostic mode and
%   snapshots ON.  The trajectory must be bit-identical to the stored run --
%   checked on the per-step design checksum and g_p.  Export format is the same
%   as n1b_onpolicy, in results/nn/<cell>/, so ml/data.load('on', sub=cell) reads it.
%
%   H-N6 is registered for k10 only: same 96x48 mesh as the training data.  The
%   flow x2 cell is on 192x96 and is excluded.

p = inputParser;
p.addParameter('cell', 'k10');
p.addParameter('labels', {'I1','I2','I3','I4'});
p.addParameter('threads', 2);
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);

c = p5_cells(q.cell);
assert(c.nelx == 96, 'n6_cell:mesh', 'H-N6 只用与训练同网格（96x48）的格子');
[o, FE, X0] = p5_problem(c);
outDir = fullfile('results','nn',q.cell);
if ~exist(outDir,'dir'); mkdir(outDir); end
M = [double(FE.active(:)).'; double(FE.passiveSolid(:)).'; double(FE.passiveFluid(:)).'];
wbin(fullfile(outDir,'masks.f32'), M);

A = struct('cell',q.cell,'factor',c.factor,'nelx',FE.nelx,'nely',FE.nely,'NEL',FE.NEL, ...
           'dpMax',o.dpMax,'volfrac',o.volfrac,'method','H','period',c.period,'warmup',c.warmup, ...
           'threads',q.threads,'runs',{{}});
for i = 1:numel(q.labels)
    lab = q.labels{i};
    fprintf('\n########## N6 在策略数据 · %s × %s（H，诊断模式）##########\n', q.cell, lab);
    opt = struct('method','H','warmup',c.warmup,'period',c.period,'maxIter',600,'checkpoints',300, ...
                 'label',sprintf('%s %s-on',q.cell,lab),'verbose',200,'diag',true,'snapEvery',1,'snapSens',true);
    R = skipRun(X0.(lab), FE, o, opt);
    S = R.snap;  H = R.hist;  nF = numel(S.k);  k = S.k(:).';
    Ref = load(fullfile('results','P5',sprintf('%s_H_%s.mat', q.cell, lab)));
    same = isequal(H.xsum, Ref.R.hist.xsum) && isequal(H.gp, Ref.R.hist.gp);
    fprintf('  与 P5 已存运行比对：%s\n', tern(same,'逐位相同','**不同**'));

    Jt = H.J(k).';  gpt = H.gp(k).';  sk = ~S.isTrue;
    Jt(sk) = H.err.Jtrue(k(sk)).';  gpt(sk) = H.err.gpTrue(k(sk)).';
    dpt = (gpt + 1) * o.dpMax;
    stale = zeros(1,nF);  lastT = zeros(1,nF);  lt = 0;
    for f = 1:nF
        if S.isTrue(f); lt = f; end
        lastT(f) = lt;  stale(f) = f - lt;
    end
    wbin(fullfile(outDir,[lab '_on_rho.f32']), S.rho);
    wbin(fullfile(outDir,[lab '_on_gJ.f32']),  S.gJ);
    wbin(fullfile(outDir,[lab '_on_gd.f32']),  S.gd);
    row = @(v) reshape(v,1,[]);
    fr = struct('k',num2cell(row(k)),'isTrue',num2cell(row(S.isTrue)),'stale',num2cell(row(stale)), ...
                'lastTrue',num2cell(row(lastT)),'Jtrue',num2cell(row(Jt)),'dptrue',num2cell(row(dpt)), ...
                'gptrue',num2cell(row(gpt)),'gV',num2cell(row(H.gV(k))),'stepRms',num2cell(row(H.stepRms(k))));
    A.runs{end+1} = struct('label',lab,'nFrames',nF,'nTrue',nnz(S.isTrue),'kEnd',R.kEnd, ...
        'converged',R.converged,'sameAsP5',same,'frames',{fr}, ...
        'files',struct('rho',[lab '_on_rho.f32'],'gJ',[lab '_on_gJ.f32'],'gd',[lab '_on_gd.f32']));
end
A.provenance = struct('date',datestr(now,'yyyy-mm-dd HH:MM:SS'),'matlab',version,'threads',maxNumCompThreads, ...
                      'sha256_skipRun',fileSha256(which('skipRun')));
fid = fopen(fullfile(outDir,'dataset_on.json'),'w');  fwrite(fid, jsonencode(A));  fclose(fid);
fprintf('\n写出 -> %s\n', fullfile(outDir,'dataset_on.json'));
end

function wbin(f, X)
fid = fopen(f,'w');  fwrite(fid, single(X), 'single');  fclose(fid);
end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
