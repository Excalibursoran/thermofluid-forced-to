function ok = testStokes()
% testStokes  Correctness checks for the Stokes-Brinkman solver.
%
%   Research plan section 149 requires, before any data generation:
%   mass conservation, non-zero inlet flow, a correct outlet condition, and
%   design-derivative verification.
%
%   TWO LESSONS ARE BUILT INTO THIS FILE
%   ------------------------------------
%   1. Flux is integrated edge by edge with the trapezoidal rule over the WHOLE
%      boundary, not by summing nodal velocities on the inlet and outlet.  The
%      nodal sum is a rectangle rule that is exact only when the end nodes carry
%      zero velocity, and the outlet end nodes are released.  Taking the closed
%      boundary also exposes leakage through a wall, which an inlet-versus-outlet
%      comparison cannot see.
%
%   2. The global balance is NOT sufficient on its own.  Measured by
%      diagFluidChecks, it holds to machine precision (net/inlet ~ 1e-14) while
%      the worst element divergence reaches 0.25 at a mixed density.  A global
%      check can pass vacuously while incompressibility is violated cell by
%      cell — and mixed densities are exactly where training labels come from.
%      Local divergence is therefore checked as well, at a mixed design rather
%      than only at the easy fully-open one.

fprintf('\n=== testStokes ===\n');
ok = true;

cases = {'diffuser','double_pipe'};
for ic = 1:numel(cases)
    % physStokes implements the constant Stokes tau only and asserts it
    o = struct('nelx',48,'nely',24,'volfrac',0.35,'penal',3.0, ...
               'rmin',2.0,'ft',2,'signedGrad',true,'caseName',cases{ic},'stab','const');
    FE = abSetupStokes(o);
    rho = ones(FE.nely, FE.nelx);
    [J, g, ~, U] = physStokes(rho, FE);

    % ---- 1. finite objective, non-trivial flow ----
    umax = max(abs(U(1:3:end)));
    p1 = isfinite(J) && J > 0 && umax > 1e-6;

    % ---- 2. conservation: closed-boundary net flux AND local divergence ----
    [qin, qnet] = edgeFluxAll(U, FE);
    relMass = abs(qnet)/max(abs(qin), eps);

    rng(2,'twister');
    rMix = min(0.95, max(0.05, 0.5 + 0.2*randn(FE.nely, FE.nelx)));
    [~,~,~,Um] = physStokes(rMix, FE);
    [divRel, divMax] = localDiv(Um, FE);

    p2 = abs(qin) > 1e-6 && relMass < 1e-8 && divRel < 1e-2;

    % ---- 3. gradient sign: opening a cell must not raise dissipation ----
    % Tolerance is RELATIVE to the gradient magnitude.  An absolute threshold
    % flags round-off in the near-zero entries: on double_pipe the largest
    % positive value was 2.3e-7 against a magnitude of 0.29, in 2 of 800
    % elements, and that element ranked 799th by magnitude.
    gScale = max(abs(g(:)));
    p3 = max(g(:)) <= 1e-5 * gScale;

    % ---- 4. Taylor check of dJ/drho on a mixed design ----
    pdir = randn(FE.nely, FE.nelx); pdir = pdir/norm(pdir(:));
    [~, g0] = physStokes(rMix, FE);
    dAna = sum(sum(g0 .* pdir));
    hs = [1e-3 1e-4 1e-5]; rel = zeros(size(hs));
    for ih = 1:numel(hs)
        h = hs(ih);
        Jp = physStokes(min(1,max(0.01, rMix + h*pdir)), FE);
        Jm = physStokes(min(1,max(0.01, rMix - h*pdir)), FE);
        rel(ih) = abs((Jp-Jm)/(2*h) - dAna)/max(abs(dAna),eps);
    end
    p4 = min(rel) < 1e-5;

    pass = p1 && p2 && p3 && p4;
    ok = ok && pass;
    fprintf(['  %-12s J=%8.4f  净通量 %8.1e  局部散度 %8.1e (最大 %6.3f)' ...
             '  Taylor %.1e  %s\n'], ...
            cases{ic}, J, relMass, divRel, divMax, min(rel), tern(pass,'PASS','FAIL'));
    if ~p1; fprintf('     ! 目标或流场退化\n'); end
    if ~p2; fprintf('     ! 守恒未通过: 入口 %.3e  净通量比 %.2e  局部散度 %.2e\n', ...
                    qin, relMass, divRel); end
    if ~p3; fprintf('     ! 梯度出现显著正值 max = %.3e (幅值 %.3e)\n', max(g(:)), gScale); end
    if ~p4; fprintf('     ! Taylor 未收敛: %s\n', strjoin(compose('%.1e',rel),' ')); end
end

fprintf('=== %s ===\n\n', tern(ok,'ALL PASS','FAILURES PRESENT'));
end


%% ------------------------------------------------------------------------
function [qin, qnet] = edgeFluxAll(U, FE)
% Edge-based trapezoidal flux with outward normals over the whole boundary.
nny = FE.nely+1; nnx = FE.nelx+1; h = FE.h;
nd = @(i,j) (i-1)*nny + j;
E = zeros(0,5);                       % [nodeA nodeB nx ny isInlet]
for j = 1:nny-1; E(end+1,:) = [nd(1,j),   nd(1,j+1),   -1,  0, 1]; end %#ok<AGROW>
for j = 1:nny-1; E(end+1,:) = [nd(nnx,j), nd(nnx,j+1),  1,  0, 0]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,1),   nd(i+1,1),    0, -1, 0]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,nny), nd(i+1,nny),  0,  1, 0]; end %#ok<AGROW>

qin = 0; qnet = 0;
for e = 1:size(E,1)
    a = E(e,1); b = E(e,2); nx = E(e,3); ny = E(e,4);
    f = 0.5*h*((U(3*a-2)*nx + U(3*a-1)*ny) + (U(3*b-2)*nx + U(3*b-1)*ny));
    qnet = qnet + f;
    if E(e,5); qin = qin - f; end     % inflow counts as negative outward flux
end
end


%% ------------------------------------------------------------------------
function [dRel, dMax] = localDiv(U, FE)
% Element integrals of div u, normalised by a velocity-times-length scale.
g = 1/sqrt(3); gp = [-g -g; g -g; g g; -g g]; h = FE.h;
Ue = U(FE.edofMat);
dInt = zeros(FE.NEL,1); uMag = zeros(FE.NEL,1);
for q = 1:4
    xi = gp(q,1); eta = gp(q,2);
    N   = 0.25*[(1-xi)*(1-eta); (1+xi)*(1-eta); (1+xi)*(1+eta); (1-xi)*(1+eta)];
    dNr = 0.25*[-(1-eta), (1-eta), (1+eta), -(1+eta);
                -(1-xi ), -(1+xi ), (1+xi ),  (1-xi )];
    dN = dNr*(2/h); w = (h/2)^2;
    du = zeros(FE.NEL,1); um = zeros(FE.NEL,1);
    for a = 1:4
        du = du + dN(1,a)*Ue(:,3*a-2) + dN(2,a)*Ue(:,3*a-1);
        um = um + N(a)*sqrt(Ue(:,3*a-2).^2 + Ue(:,3*a-1).^2);
    end
    dInt = dInt + du*w; uMag = uMag + um*w;
end
sc   = max(sum(uMag)/h, eps);
dRel = norm(dInt)/sc;
dMax = max(abs(dInt))/max(max(uMag)/h, eps);
end

function s = tern(c,a,b); if c; s=a; else; s=b; end; end
