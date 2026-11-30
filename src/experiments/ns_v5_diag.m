function D = ns_v5_diag(varargin)
% ns_v5_diag  Diagnosis of the V5 failure (S line), registered nothing, decides
% nothing: V5 stays failed as registered.  The question is only WHY the inertia
% term changes the pressure drop of the explicit no-slip straight channel by
% 0.110% when V5 assumed it is exactly zero.
%
%   Hypothesis written before running: the Brezzi-Pitkaranta term -tau(grad q,
%   grad p) is not consistent at the inlet/outlet pressure nodes (for a linear p
%   its integral over a half support does not vanish), so the discrete Stokes
%   solution is not exactly x-invariant next to the openings; there du/dx ~= 0
%   and the convection term acts.  If so: (1) the NS-Stokes velocity difference
%   sits next to the openings, not along the channel; (2) the dp difference falls
%   with mesh refinement (tau ~ h^2).
%
%   Output: results/ns/V5_diag.mat and the printed tables.
p = inputParser;
p.addParameter('meshes', [96 144 192 288]);
p.addParameter('Re', 15.7);
p.addParameter('threads', 3);
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);
D = struct('meshes', q.meshes, 'Re', q.Re);
fprintf('\n=== V5 诊断：显式无滑移直通道，NS（Re %.1f）与 Stokes 的压降差随网格 ===\n', q.Re);
rel = zeros(size(q.meshes));
for i = 1:numel(q.meshes)
    nx = q.meshes(i);
    FE = abSetupThermofluid(reference_case(nx));
    rs = nsP1Design(FE, 'straight', false);
    FE.rhoF = 0;      [~,~,Us,~,dpS] = crispSolve(rs, FE);
    FE.rhoF = 9*q.Re; [~,~,Un,~,dpN] = crispSolve(rs, FE, @(r,F2) nsFlow(r, F2, struct('init','stokes')));
    rel(i) = (dpN - dpS)/dpS;
    % x-invariance of the Stokes solution: u on each node column vs the middle column
    nny = FE.nely + 1;  nnx = FE.nelx + 1;
    u = reshape(Us(1:3:end), nny, nnx);  un = reshape(Un(1:3:end), nny, nnx);
    du = max(abs(u - u(:, round(nnx/2))), [], 1) / max(abs(u(:)));        % per column
    dn = max(abs(un - u), [], 1) / max(abs(u(:)));                        % NS - Stokes per column
    xc = (0:nnx-1)/(nnx-1);
    edge = xc <= 0.05 | xc >= 0.95;
    fprintf(['  %3d×%-3d dp Stokes %.5f NS %.5f 相对差 %+.4f%% | Stokes 解的 x 不变性：开口 5%% 内最大偏差 %.2e，' ...
             '其余 %.2e | NS−Stokes 速度差：开口 5%% 内 %.2e，其余 %.2e\n'], nx, nx/2, dpS, dpN, 100*rel(i), ...
            max(du(edge)), max(du(~edge)), max(dn(edge)), max(dn(~edge)));
    D.rows(i) = struct('nelx',nx,'dpS',dpS,'dpN',dpN,'rel',rel(i),'xinvEdge',max(du(edge)),'xinvIn',max(du(~edge)), ...
                       'nsEdge',max(dn(edge)),'nsIn',max(dn(~edge)));
end
ord = log(abs(rel(1:end-1)./rel(2:end))) ./ log(q.meshes(2:end)./q.meshes(1:end-1));
fprintf('  压降差的观测阶：%s\n', sprintf('%.2f ', ord));
D.order = ord;
if ~exist(fullfile('results','ns'),'dir'); mkdir(fullfile('results','ns')); end
save(fullfile('results','ns','V5_diag.mat'), 'D');
end
