function A = n1_dataset(varargin)
% n1_dataset  N1: the training set of the learned-surrogate track.
%
%   A = n1_dataset                      % four registered starts, every true step
%   A = n1_dataset('labels', {'I1'})
%
%   Re-runs the P3 full-order optimisations with snapshots ON and records, at
%   EVERY true step, the physical density and the RHO-SPACE sensitivities --
%   exactly the quantities predictors() models, so a learned predictor is
%   comparable to hold / linear / POD on the same axis.
%
%   The optimisation itself is untouched (snapEvery/snapSens are inert when off;
%   runAllTests must stay 10/10).  The re-run's final J is printed against the
%   frozen run in the SOURCE project so any drift is visible.
%
%   Output (results/nn/):
%     <label>_rho.f32   NEL x nF float32, column-major (frame f = row f in numpy)
%     <label>_gJ.f32    d J  / d rho
%     <label>_gd.f32    d dp / d rho
%     masks.f32         active / passiveSolid / passiveFluid as 3 x NEL
%     dataset.json      per-frame scalars, shapes, provenance, hold-baseline preview
%
%   NO-LEAKAGE PROTOCOL (ML实施计划 §2): training for a held-out start must use
%   the other starts only.  The split is done in Python; this file just records
%   which start each sample came from.

p = inputParser;
p.addParameter('labels', {'I1','I2','I3','I4'});
p.addParameter('maxIter', 1000);
p.addParameter('outDir', fullfile('results','nn'));
p.parse(varargin{:});  q = p.Results;

o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

A = struct('nelx',FE.nelx,'nely',FE.nely,'NEL',FE.NEL,'volfrac',o.volfrac,'dpMax',o.dpMax, ...
           'nActive',nnz(FE.active),'runs',{{}});

% masks, once
M = [double(FE.active(:)).'; double(FE.passiveSolid(:)).'; double(FE.passiveFluid(:)).'];
wbin(fullfile(q.outDir,'masks.f32'), M);

for i = 1:numel(q.labels)
    lab = q.labels{i};
    fprintf('\n########## N1 数据 · %s ##########\n', lab);
    opt = struct('maxIter',q.maxIter,'label',lab,'verbose',100,'snapEvery',1,'snapSens',true);
    R = fullOrderRun(L.I.(lab), FE, o, opt);
    S = R.snap;  nF = numel(S.k);  H = R.hist;  k = S.k(:).';

    wbin(fullfile(q.outDir,[lab '_rho.f32']), S.rho);
    wbin(fullfile(q.outDir,[lab '_gJ.f32']),  S.gJ);
    wbin(fullfile(q.outDir,[lab '_gd.f32']),  S.gd);

    row = @(v) reshape(v,1,[]);
    fr = struct('k',num2cell(row(k)), 'J',num2cell(row(H.J(k))), 'dp',num2cell(row(H.dp(k))), ...
                'V',num2cell(row(H.V(k))), 'gV',num2cell(row(H.gV(k))), 'gp',num2cell(row(H.gp(k))), ...
                'lam1',num2cell(row(H.lam(k,1))), 'lam2',num2cell(row(H.lam(k,2))), ...
                'kkt',num2cell(row(H.kkt(k))), 'grey',num2cell(row(H.grey(k))), ...
                'stepRms',num2cell(row(H.stepRms(k))));

    % hold-baseline preview: how good is "reuse the step d steps ago"?
    hold = struct('lag',{},'cosJ',{},'relJ',{},'reldp',{});
    for d = 1:3
        if nF <= d; continue; end
        a = S.gJ(:,1+d:end);  b = S.gJ(:,1:end-d);
        cs = sum(a.*b,1) ./ (vecnorm(a,2,1).*vecnorm(b,2,1));
        rel = vecnorm(a-b,2,1) ./ vecnorm(a,2,1);
        dpa = H.dp(k(1+d:end)).';  dpb = H.dp(k(1:end-d)).';
        hold(end+1) = struct('lag',d,'cosJ',median(cs),'relJ',median(rel), ...
                             'reldp',median(abs(dpa-dpb)./abs(dpa))); %#ok<AGROW>
        fprintf('  保持式 滞后 %d 步：dJ 余弦中位 %.4f，相对误差 %.3f，压降值相对误差 %.4f\n', ...
                d, hold(end).cosJ, hold(end).relJ, hold(end).reldp);
    end

    st = load(fullfile('results','P3',['run_' lab '.mat']));
    fprintf('  样本 %d 个；重跑终值 J %.6f，冻结项目已存 J %.6f，差 %.2e\n', ...
            nF, R.final.J, st.R.final.J, abs(R.final.J - st.R.final.J));

    A.runs{end+1} = struct('label',lab,'nFrames',nF,'kEnd',R.kEnd,'converged',R.converged, ...
        'Jstar',R.final.J,'JstarFrozen',st.R.final.J,'frames',{fr},'holdBaseline',{hold}, ...
        'files',struct('rho',[lab '_rho.f32'],'gJ',[lab '_gJ.f32'],'gd',[lab '_gd.f32']));
end

src = {'fullOrderRun','evalDesign','physThermofluidSens','abFilter','abFilterGrad', ...
       'setPassive','mmaStep','abSetupThermofluid','reference_case','predictors'};
A.provenance = struct('date',datestr(now,'yyyy-mm-dd HH:MM:SS'),'matlab',version, ...
                      'threads',maxNumCompThreads,'version',strtrim(fileread('VERSION')), ...
                      'files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)});
fid = fopen(fullfile(q.outDir,'dataset.json'),'w');  fwrite(fid, jsonencode(A));  fclose(fid);
tot = sum(cellfun(@(r) r.nFrames, A.runs));
fprintf('\n合计 %d 个样本 -> %s\n', tot, fullfile(q.outDir,'dataset.json'));
end

function wbin(f, X)
fid = fopen(f,'w');  fwrite(fid, single(X), 'single');  fclose(fid);
end
