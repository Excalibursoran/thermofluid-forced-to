function S = n9_snap(varargin)
% n9_snap  G track, stage B: re-run the H-N3 NN closed loops WITH per-step snapshots.
%
%   S = n9_snap                          % all four starts
%   S = n9_snap('starts', {'I1'})
%
%   The stored runs results/nn/cl_NN_I*.mat keep only scalar histories, the
%   per-step design checksum hist.xsum and the final design -- not the design at
%   every step, which Q5 of the G track needs (how far the network's OWN
%   trajectory moves from its training data).  This script repeats the N3 call
%   of n4_closedloop exactly (same weights, options, 3 threads, diagnostic mode)
%   and only adds snapEvery = 1, snapSens = true.  Snapshots record, they do not
%   steer, so the trajectory must be the stored one:
%
%   K5 (registered): hist.xsum identical (isequal) to the stored run at all 600
%   steps, for every start.  If not, Q5 is void.
%
%   Registered: docs/preregistration.md, G track (2026-10-08 22:10:11).
%   Output: results/nn/snap/<start>_nn_rho.f32, _gJ.f32, _gd.f32 (NEL x nF,
%           single, as n1b_onpolicy) and snap_NN.json.  No stored file is touched.

p = inputParser;
p.addParameter('starts', {'I1','I2','I3','I4'});
p.parse(varargin{:});  q = p.Results;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
runsDir = fullfile(root, 'ml', 'runs');
nnDir = fullfile(root, 'results', 'nn');
out = fullfile(nnDir, 'snap');
if ~exist(out, 'dir'); mkdir(out); end
Sum = jsondecode(fileread(fullfile(runsDir, 'summary.json')));
weights = @(s) fullfile(runsDir, sprintf('fold_%s_b%d.pt', s, Sum.folds.(s).pick));

maxNumCompThreads(3);
o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile(root, 'results', 'P3', 'initial_designs.mat'));
runs = {};
for s = q.starts
    Ref = load(fullfile(nnDir, sprintf('cl_NN_%s.mat', s{1})));
    nnS = struct('weights', weights(s{1}), 'base', Sum.folds.(s{1}).pick);
    opt = struct('method', 'NN', 'jStar', 5.06320, 'label', sprintf('%s-NN', s{1}), ...
                 'verbose', 200, 'diag', true, 'nn', nnS, 'snapEvery', 1, 'snapSens', true);
    t0 = tic;
    R = skipRun(L.I.(s{1}), FE, o, opt);
    same = isequal(R.hist.xsum, Ref.R.hist.xsum);
    sameW = strcmp(R.nn.sha256, Ref.R.nn.sha256);
    fprintf('  %s：%d 步，%.0f s；每步校验和与已存运行 %s；权重哈希 %s\n', s{1}, R.kEnd, toc(t0), ...
            tern(same, '逐步相同', '**不同**'), tern(sameW, '相同', '**不同**'));
    lab = s{1};
    wbin(fullfile(out, [lab '_nn_rho.f32']), R.snap.rho);
    wbin(fullfile(out, [lab '_nn_gJ.f32']),  R.snap.gJ);
    wbin(fullfile(out, [lab '_nn_gd.f32']),  R.snap.gd);
    kk = R.snap.k(:);
    runs{end+1} = struct('label', lab, 'nFrames', numel(kk), 'k', kk, 'isTrue', R.snap.isTrue(:), ...
        'dpRel', R.hist.err.dpRel(kk), 'xsumSame', same, 'weightsSame', sameW, 'kEnd', R.kEnd, ...
        'converged', R.converged, ...
        'files', struct('rho', [lab '_nn_rho.f32'], 'gJ', [lab '_nn_gJ.f32'], 'gd', [lab '_nn_gd.f32'])); %#ok<AGROW>
end
S = struct('NEL', FE.NEL, 'runs', [runs{:}], ...
    'provenance', struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, 'threads', 3, ...
        'sha256_skipRun', fileSha256(which('skipRun')), 'sha256_nnPredict', fileSha256(which('nnPredict'))));
fid = fopen(fullfile(out, 'snap_NN.json'), 'w');  fwrite(fid, jsonencode(S));  fclose(fid);
fprintf('K5（4 个起点每步校验和全部相同）：%s\n', tern(all([S.runs.xsumSame]), '通过', '不通过，Q5 作废'));
end

function wbin(f, X)
fid = fopen(f, 'w');  fwrite(fid, single(X), 'single');  fclose(fid);
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
