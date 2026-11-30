function ok = testNNBridge()
% testNNBridge  The learned predictor as the optimiser sees it (N track).
%
%   Four checks, none of which depends on how training turned out -- they use
%   two fixed reference models from ml/make_ref.py:
%     1  the bridge loads and returns NEL + 1 numbers
%     2  inference is deterministic: the same input twice -> bit-identical output
%     3  PARITY: nnPredict (inputs built in MATLAB) reproduces the prediction the
%        Python pipeline (train.build) makes on five D-on steps, rel. <= 1e-6.
%        The reference model has RANDOM output layers on purpose: with zero
%        outputs any input layout would pass, so a transposed channel would hide.
%     4  IDENTITY: with the zero-output model nnPredict returns the hold
%        prediction exactly -- the property the whole design rests on.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
refDir = fullfile(root, 'ml', 'ref');
nnDir  = fullfile(root, 'results', 'nn');
o  = reference_case(96);
FE = abSetupThermofluid(o);
NEL = FE.NEL;

R = jsondecode(fileread(fullfile(refDir, 'parity.json')));
M = jsondecode(fileread(fullfile(nnDir, 'dataset_on.json')));
runs = M.runs;  if ~iscell(runs); runs = num2cell(runs); end
r = runs{cellfun(@(q) strcmp(q.label, R.start), runs)};
fr = r.frames;  nF = r.nFrames;
rho = rd(fullfile(nnDir, r.files.rho), NEL, nF);
gJ  = rd(fullfile(nnDir, r.files.gJ),  NEL, nF);
gd  = rd(fullfile(nnDir, r.files.gd),  NEL, nF);

ctxP = nnBridge(fullfile(refDir, 'parity_b8.pt'), 8);
ctxZ = nnBridge(fullfile(refDir, 'zero_b8.pt'),   8);
fprintf('\n=== testNNBridge ===\n  torch %s；参考模型 %s（sha %s…）\n', ctxP.torch, ctxP.key, ctxP.sha256(1:12));

ok1 = true; ok2 = true; worstG = 0; worstD = 0; ok4 = true;
for i = 1:numel(R.frames)
    f = R.frames(i);  j = fr(f).lastTrue;
    m = struct('x', rho(:,j), 'gJ', gJ(:,j), 'gdp', gd(:,j), 'dp', fr(j).dptrue, 'k', fr(j).k);
    p0 = struct('gJ', gJ(:,j), 'gdp', gd(:,j), 'J', fr(j).Jtrue, 'dp', fr(j).dptrue);
    pa = nnPredict(m, fr(f).k, rho(:,f), FE, o, p0, ctxP);
    pb = nnPredict(m, fr(f).k, rho(:,f), FE, o, p0, ctxP);
    ok1 = ok1 && numel(pa.gJ) == NEL && isscalar(pa.dp);
    ok2 = ok2 && isequal(pa.gJ, pb.gJ) && isequal(pa.dp, pb.dp);
    gRef = R.gJ(i,:).';
    worstG = max(worstG, norm(pa.gJ - gRef)/norm(gRef));
    worstD = max(worstD, abs(pa.dp - R.dp(i))/abs(R.dp(i)));
    pz = nnPredict(m, fr(f).k, rho(:,f), FE, o, p0, ctxZ);
    ok4 = ok4 && isequal(pz.gJ, p0.gJ) && isequal(pz.dp, p0.dp);
end
ok3 = worstG <= 1e-6 && worstD <= 1e-6;
fprintf('  1 桥接可达、输出长度 NEL+1：%s\n', pf(ok1));
fprintf('  2 同一输入两次调用逐位相同：%s\n', pf(ok2));
fprintf('  3 与 Python 管线对照（5 个在策略步）：dJ 最大相对差 %.1e，压降 %.1e（容许 ≤1e-6）：%s\n', worstG, worstD, pf(ok3));
fprintf('  4 零输出模型恰好等于保持式：%s\n', pf(ok4));
ok = ok1 && ok2 && ok3 && ok4;
fprintf('=== %s ===\n', tern(ok, 'ALL PASS', '**FAIL**'));
end

function X = rd(f, NEL, nF)
fid = fopen(f, 'r');  X = double(fread(fid, [NEL nF], 'single'));  fclose(fid);
end
function s = pf(c); if c; s = 'PASS'; else; s = '**FAIL**'; end; end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
