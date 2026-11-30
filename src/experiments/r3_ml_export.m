function r3_ml_export(outDir)
% r3_ml_export  Write the data L2 is trained and queried on (registered
% 2026-10-10 13:38:40).  Two files, so that the training side cannot see a test
% or slice target even by mistake (K-R3-3):
%
%   results/r3/ml/r3_ml_inputs.mat  every sample point (95): ids, sets, P = [v beta k],
%                                   Xin [N x 7 x NEL] single (r3MlInputs), and the
%                                   k-independent buffer mask -- NO targets
%   results/r3/ml/r3_ml_train.mat   the 64 training points in generation order: ids,
%                                   P, Xin, Y [64 x NEL] (the C0 optima x*)
%
%   Checks before writing: the heat-block mask equals FE.heatEl, the active mask
%   is exactly the complement of the two fixed regions, and the buffer mask is the
%   same for every k (so Python may rebuild the inputs from (v, beta, k)).
if nargin < 1; outDir = fullfile('results','r3','ml'); end
if ~exist(outDir, 'dir'); mkdir(outDir); end
S = r3Samples();  N = numel(S);
[~, F0] = r3Problem(struct('v',0.35,'beta',2,'k',32));
NEL = F0.NEL;  buf = F0.passiveFluid(:);
Xin = zeros(N, 7, NEL, 'single');  P = zeros(N, 3);
for i = 1:N
    p = struct('v', S(i).v, 'beta', S(i).beta, 'k', S(i).k);
    [~, FE] = r3Problem(p);
    assert(isequal(find(FE.passiveSolid(:)), sort(FE.heatEl(:))), 'r3_ml_export:heat', '%s：热源块掩码与 heatEl 不同', S(i).id);
    assert(isequal(logical(FE.active(:)), ~(FE.passiveSolid(:) | FE.passiveFluid(:))), 'r3_ml_export:active', '%s：活跃区不是两个固定区的补集', S(i).id);
    assert(isequal(FE.passiveFluid(:), buf), 'r3_ml_export:buffer', '%s：缓冲区随 k 变化', S(i).id);
    Xin(i, :, :) = reshape(r3MlInputs(p, FE), 1, 7, NEL);
    P(i, :) = [S(i).v, S(i).beta, S(i).k];
end
ids = {S.id};  sets = {S.set};  nelx = F0.nelx;  nely = F0.nely;  bufferMask = double(buf);
save(fullfile(outDir, 'r3_ml_inputs.mat'), 'ids', 'sets', 'P', 'Xin', 'bufferMask', 'nelx', 'nely', '-v7');

tr = strcmp(sets, 'train');
idsT = ids(tr);  PT = P(tr, :);  XT = Xin(tr, :, :);  Y = zeros(nnz(tr), NEL);
for i = 1:numel(idsT)
    L = load(fullfile('results','r3','data', [idsT{i} '_C0.mat']));
    assert(L.rec.converged, 'r3_ml_export:conv', '%s 未收敛，不应进训练集', idsT{i});
    Y(i, :) = L.rec.x(:).';
end
ids = idsT;  P = PT;  Xin = XT;  %#ok<NASGU>
save(fullfile(outDir, 'r3_ml_train.mat'), 'ids', 'P', 'Xin', 'Y', 'nelx', 'nely', '-v7');
fprintf('写出 %s（%d 个点的输入）与 r3_ml_train.mat（%d 个训练点）\n', outDir, N, numel(idsT));
end
