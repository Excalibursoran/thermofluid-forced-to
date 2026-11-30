function A = p3_animate(varargin)
% p3_animate  Re-run P3 full-order optimisations WITH design snapshots and export
% the frames the HTML animation needs.
%
%   A = p3_animate                       % starts I1 and I2, every 3rd iterate
%   A = p3_animate('labels', {'I1'}, 'snapEvery', 2)
%
%   VISUALISATION ONLY.  This is not part of the registered evidence: it re-runs
%   the same fullOrderRun with the same frozen problem, and the registered
%   numbers stay those in results/P3.  The re-run's final J is printed next to
%   the stored one so a drift would be visible.
%
%   Per snapshot it also solves the state ONCE more (physThermofluid) to get the
%   temperature and velocity fields of that iterate -- the optimisation loop does
%   not keep them.  That extra solve does not touch the trajectory.
%
%   Output (results/anim/):
%     <label>_rho.png    frames stacked vertically, nely x nelx each, 0..255 = gamma 0..1
%     <label>_T.png      same, nny x nnx, scaled by the run's global Tmax
%     <label>_u.png      same, |u| scaled by the run's global Umax
%     passive.png        1 = heat block (solid), 2 = inlet/outlet buffers (fluid)
%     frames.json        per-frame scalars, scales, geometry, provenance

p = inputParser;
p.addParameter('labels', {'I1','I2'});
p.addParameter('snapEvery', 3);
p.addParameter('maxIter', 1000);
p.addParameter('outDir', fullfile('results','anim'));
p.parse(varargin{:});  q = p.Results;

o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
nny = FE.nely + 1;  nnx = FE.nelx + 1;

A = struct('nelx',FE.nelx,'nely',FE.nely,'nnx',nnx,'nny',nny,'h',FE.h, ...
           'W',FE.nelx*FE.h,'H',FE.nely*FE.h,'volfrac',o.volfrac,'dpMax',o.dpMax, ...
           'snapEvery',q.snapEvery,'runs',{{}});

% fixed regions, once
pass = zeros(FE.nely, FE.nelx, 'uint8');
pass(reshape(FE.passiveSolid, FE.nely, FE.nelx)) = 1;
pass(reshape(FE.passiveFluid, FE.nely, FE.nelx)) = 2;
imwrite(pass, fullfile(q.outDir,'passive.png'));

for i = 1:numel(q.labels)
    lab = q.labels{i};
    fprintf('\n########## 动画数据 · %s ##########\n', lab);
    opt = struct('maxIter',q.maxIter,'label',lab,'verbose',100,'snapEvery',q.snapEvery);
    R = fullOrderRun(L.I.(lab), FE, o, opt);

    S = R.snap;  nF = numel(S.k);
    T = zeros(nny*nnx, nF);  Um = zeros(nny*nnx, nF);  Js = zeros(1,nF);
    for f = 1:nF
        [Jf, Tf, Uf] = physThermofluid(S.rho(:,f), FE);
        T(:,f)  = Tf(:);
        Um(:,f) = hypot(Uf(1:3:end), Uf(2:3:end));
        Js(f)   = Jf;
    end
    Tmax = max(T(:));  Umax = max(Um(:));

    % atlases: frames stacked vertically
    rhoA = zeros(FE.nely*nF, FE.nelx, 'uint8');
    TA   = zeros(nny*nF,     nnx,     'uint8');
    UA   = zeros(nny*nF,     nnx,     'uint8');
    for f = 1:nF
        rhoA((f-1)*FE.nely+(1:FE.nely), :) = uint8(round(255*reshape(min(max(S.rho(:,f),0),1), FE.nely, FE.nelx)));
        TA((f-1)*nny+(1:nny), :)           = uint8(round(255*reshape(T(:,f), nny, nnx)/Tmax));
        UA((f-1)*nny+(1:nny), :)           = uint8(round(255*reshape(Um(:,f), nny, nnx)/Umax));
    end
    imwrite(rhoA, fullfile(q.outDir, [lab '_rho.png']));
    imwrite(TA,   fullfile(q.outDir, [lab '_T.png']));
    imwrite(UA,   fullfile(q.outDir, [lab '_u.png']));

    % per-frame scalars, taken from the loop history at the snapshot iterates
    H = R.hist;  k = S.k(:).';
    row = @(v) reshape(v, 1, []);           % struct() needs identically shaped cells
    fr = struct('k',num2cell(row(k)), 'J',num2cell(row(H.J(k))), 'gV',num2cell(row(H.gV(k))), ...
                'gp',num2cell(row(H.gp(k))), 'kkt',num2cell(row(H.kkt(k))), ...
                'rms',num2cell(row(H.stepRms(k))), 'grey',num2cell(row(H.grey(k))), ...
                'Jsnap',num2cell(row(Js)));

    st = load(fullfile('results','P3',['run_' lab '.mat']));
    fprintf('  快照 %d 帧；重跑终值 J %.6f，已存运行 J %.6f，差 %.2e\n', ...
            nF, R.final.J, st.R.final.J, abs(R.final.J - st.R.final.J));

    A.runs{end+1} = struct('label',lab,'kEnd',R.kEnd,'converged',R.converged, ...
        'nFrames',nF,'Tmax',Tmax,'Umax',Umax,'Jstar',R.final.J,'JstarStored',st.R.final.J, ...
        'kktEnd',R.final.kkt,'frames',{fr}, ...
        'files',struct('rho',[lab '_rho.png'],'T',[lab '_T.png'],'u',[lab '_u.png']));
end

src = {'fullOrderRun','evalDesign','physThermofluid','abFilter','setPassive', ...
       'mmaStep','abSetupThermofluid','reference_case'};
A.provenance = struct('date',datestr(now,'yyyy-mm-dd HH:MM:SS'),'matlab',version, ...
                      'threads',maxNumCompThreads, ...
                      'files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)});

fid = fopen(fullfile(q.outDir,'frames.json'),'w');
fwrite(fid, jsonencode(A));  fclose(fid);
fprintf('\n写出 -> %s\n', fullfile(q.outDir,'frames.json'));
end
