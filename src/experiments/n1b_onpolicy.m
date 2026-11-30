function A = n1b_onpolicy(varargin)
% n1b_onpolicy  N1b: ON-POLICY training data -- the states a skipping run creates.
%
%   A = n1b_onpolicy                      % H, period 4, four starts, 3 threads
%
%   WHY.  The full-order data (n1_dataset) turned out to be the wrong
%   distribution: along a full-order trajectory hold is essentially exact
%   (dJ cosine 1.0000, dp value error 0.0000) because consecutive designs barely
%   move.  A skipping run takes 3-4x larger steps and leaves the pressure-drop
%   boundary, and THAT is where a predictor has to work.  (ML实施计划 §2, revision
%   2026-09-20.)
%
%   HOW.  Replays the registered P4 diagnostic runs exactly (method H, jStar
%   5.06320, diag on, P4 defaults) with snapshots ON.  In diag mode the truth is
%   computed at every step but never handed to the optimiser, so every step
%   carries a (state, true sensitivity) pair.  The trajectory must be bit-identical
%   to the stored results/P4/diag_<start>_H.mat -- checked here on the per-step
%   design checksum and on g_p.
%
%   Output (results/nn/):  <label>_on_rho.f32, _on_gJ.f32, _on_gd.f32  (NEL x nF)
%                          dataset_on.json  (per-frame truth, staleness, checks)

p = inputParser;
p.addParameter('labels', {'I1','I2','I3','I4'});
p.addParameter('threads', 3);
p.addParameter('outDir', fullfile('results','nn'));
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);

o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

A = struct('nelx',FE.nelx,'nely',FE.nely,'NEL',FE.NEL,'dpMax',o.dpMax,'method','H', ...
           'period',4,'warmup',20,'threads',q.threads,'runs',{{}});

for i = 1:numel(q.labels)
    lab = q.labels{i};
    fprintf('\n########## N1b 在策略数据 · %s（H，间隔 4，诊断模式）##########\n', lab);
    opt = struct('method','H','jStar',5.06320,'label',[lab '-on'],'verbose',200, ...
                 'diag',true,'snapEvery',1,'snapSens',true);
    R = skipRun(L.I.(lab), FE, o, opt);
    S = R.snap;  H = R.hist;  nF = numel(S.k);  k = S.k(:).';

    % ---- the trajectory must be the registered one ----
    Ref = load(fullfile('results','P4',sprintf('diag_%s_H.mat', lab)));
    sameX = isequal(H.xsum, Ref.R.hist.xsum);
    sameG = isequal(H.gp, Ref.R.hist.gp);
    fprintf('  与 P4 已存诊断运行比对：每步设计校验和 %s，g_p %s\n', tern(sameX,'逐位相同','**不同**'), tern(sameG,'逐位相同','**不同**'));

    % ---- truth scalars at every step ----
    Jt = H.J(k).';  gpt = H.gp(k).';
    sk = ~S.isTrue;
    Jt(sk)  = H.err.Jtrue(k(sk)).';
    gpt(sk) = H.err.gpTrue(k(sk)).';
    dpt = (gpt + 1) * o.dpMax;

    % ---- staleness: steps since the last TRUE step ----
    stale = zeros(1,nF);  lastT = zeros(1,nF);  lt = 0;
    for f = 1:nF
        if S.isTrue(f); lt = f; end
        lastT(f) = lt;  stale(f) = f - lt;
    end

    % ---- on-policy hold baseline (rho space, the training target space) ----
    hb = struct('stale',{},'n',{},'cosJ',{},'relJ',{},'reldp',{});
    for s = 1:3
        idx = find(stale == s & lastT > 0);
        if isempty(idx); continue; end
        a = S.gJ(:,idx);  b = S.gJ(:,lastT(idx));
        cs  = sum(a.*b,1) ./ (vecnorm(a,2,1).*vecnorm(b,2,1));
        rel = vecnorm(a-b,2,1) ./ vecnorm(a,2,1);
        rdp = abs(dpt(lastT(idx)) - dpt(idx)) ./ abs(dpt(idx));
        hb(end+1) = struct('stale',s,'n',numel(idx),'cosJ',median(cs),'relJ',median(rel),'reldp',median(rdp)); %#ok<AGROW>
        fprintf('  保持式（在策略，滞后 %d 步，n=%d）：dJ 余弦 %.4f，相对误差 %.3f，压降值误差 %.4f\n', ...
                s, numel(idx), hb(end).cosJ, hb(end).relJ, hb(end).reldp);
    end

    wbin(fullfile(q.outDir,[lab '_on_rho.f32']), S.rho);
    wbin(fullfile(q.outDir,[lab '_on_gJ.f32']),  S.gJ);
    wbin(fullfile(q.outDir,[lab '_on_gd.f32']),  S.gd);

    row = @(v) reshape(v,1,[]);
    fr = struct('k',num2cell(row(k)),'isTrue',num2cell(row(S.isTrue)),'stale',num2cell(row(stale)), ...
                'lastTrue',num2cell(row(lastT)),'Jtrue',num2cell(row(Jt)),'dptrue',num2cell(row(dpt)), ...
                'gptrue',num2cell(row(gpt)),'gV',num2cell(row(H.gV(k))),'stepRms',num2cell(row(H.stepRms(k))));

    A.runs{end+1} = struct('label',lab,'nFrames',nF,'nTrue',nnz(S.isTrue),'kEnd',R.kEnd, ...
        'converged',R.converged,'sameAsP4',sameX && sameG,'holdOnPolicy',{hb},'frames',{fr}, ...
        'files',struct('rho',[lab '_on_rho.f32'],'gJ',[lab '_on_gJ.f32'],'gd',[lab '_on_gd.f32']));
    fprintf('  %d 帧（真实步 %d，跳过步 %d）\n', nF, nnz(S.isTrue), nnz(~S.isTrue));
end

src = {'skipRun','evalDesign','evalPredicted','predictors','physThermofluidSens','mmaStep', ...
       'abFilter','abFilterGrad','setPassive','abSetupThermofluid','reference_case'};
A.provenance = struct('date',datestr(now,'yyyy-mm-dd HH:MM:SS'),'matlab',version, ...
                      'threads',maxNumCompThreads,'version',strtrim(fileread('VERSION')), ...
                      'files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)});
fid = fopen(fullfile(q.outDir,'dataset_on.json'),'w');  fwrite(fid, jsonencode(A));  fclose(fid);
fprintf('\n合计 %d 帧 -> %s\n', sum(cellfun(@(r) r.nFrames, A.runs)), fullfile(q.outDir,'dataset_on.json'));
end

function wbin(f, X)
fid = fopen(f,'w');  fwrite(fid, single(X), 'single');  fclose(fid);
end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
