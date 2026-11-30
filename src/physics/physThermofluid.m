function [J, T, U, D] = physThermofluid(rho, FE, Uin)
% physThermofluid  Steady one-way coupled thermofluid state solve.
%
%   [J, T, U, D] = physThermofluid(rho, FE)
%   [J, T, U, D] = physThermofluid(rho, FE, Uin)   % S line: flow state given
%
%   Uin (v1.6.0-ns): a flow state computed elsewhere -- the Navier-Stokes solve
%   (nsSolve) -- so that the thermal solve and every diagnostic below run on it
%   unchanged.  Absent or empty: the Stokes solve below, bit-identical to before
%   (runAllTests).  One-way coupling is what makes this split exact.
%
%     J : objective  = cObj'*T: area-mean temperature RISE over the heat block (legacy: wall node mean)
%     T : temperature field, one value per node (rise above inlet)
%     U : flow state, 3 dof per node (u, v, p)
%     D : diagnostics -- heat balance, Peclet statistics, timings
%
%   Solve order is flow, then energy: the coupling is one-way (rho -> u,p -> T)
%   because properties are constant and there is no buoyancy, so the flow does
%   not need to know T.  No sensitivity here -- that is P2.
%
%   ADVECTION IS NON-SYMMETRIC.  The energy operator is NOT symmetrised, unlike
%   the flow operator and unlike the inherited pure-conduction solver, which
%   forced K = (K+K')/2.  Applying that here would silently discard exactly the
%   term this project is about.  Its adjoint is the transpose of the actual
%   discrete Jacobian including boundary handling and stabilisation -- it is NOT
%   obtained by reversing the velocity and reusing the same solver, even though
%   the formal continuous adjoint of the convective term does carry a sign flip.
%
%   SUPG.  tau is COMPUTED from the element Peclet number, not tuned.  Upstream
%   the pressure stabilisation had a free parameter and the objective moved
%   substantially when it was swept; here the doubly-asymptotic form ties tau to
%   local physics and mesh, so there is no knob to fit.

t0 = tic;
nelx = FE.nelx; nely = FE.nely; NEL = FE.NEL;

% ---------- flow ----------
if nargin >= 3 && ~isempty(Uin)
    U = Uin(:);
else
    K = brinkmanAssembly(rho, FE);  K = (K+K')/2;

    fd = FE.freedofs; dd = FE.fixeddofs;
    U = FE.uD;
    U(fd) = K(fd,fd) \ ( -K(fd,dd) * FE.uD(dd) );
end
t_flow = toc(t0);

% ---------- energy ----------
t1 = tic;
Ue = U(FE.edofMat);
uxN = Ue(:, [1 4 7 10]);            % nodal u of each element
uyN = Ue(:, [2 5 8 11]);            % nodal v

% design-dependent conductivity (linear mixture; penalisation is a P2 concern)
kE = FE.kSolid + (FE.kFluid - FE.kSolid) * rho(:);

% element speed and Peclet number -> SUPG parameter
sp = sqrt(mean(uxN,2).^2 + mean(uyN,2).^2);
alphaTh = kE / FE.rhoCp;
Pe  = sp * FE.h ./ (2*alphaTh);
tau = zeros(NEL,1);
% SUPG weights the advection operator only: the source term lacks its
% tau*(u.grad w)*Q part, so supg = true is not a consistent stabilisation.
% Harmless while Q sits in the solid heat block (u ~ 0).
if FE.supg
    act = sp > 1e-12;
    xi  = coth(Pe(act)) - 1./Pe(act);          % doubly asymptotic
    tau(act) = (FE.h ./ (2*sp(act))) .* xi;
end

% assemble advection + SUPG over Gauss points, vectorised across elements.
% 'cons' adds int w rhoCp T div(u), i.e. the operator becomes div(uT); see
% physThermofluidSens for why.  The two files must use the same form, which is why
% both read FE.advForm rather than deciding for themselves.
consForm = strcmp(FE.advForm, 'cons');
Ce = zeros(NEL,16);
for g = 1:4
    N  = FE.Nq(g,:);                 % 1x4
    dN = FE.dNq(:,:,g);              % 2x4
    uxq = uxN * N.';                 % NELx1
    uyq = uyN * N.';
    udN = uxq * dN(1,:) + uyq * dN(2,:);       % NELx4  = u . grad N_b
    w   = FE.wq(g);
    if consForm; divu = uxN*dN(1,:).' + uyN*dN(2,:).'; end

    for b = 1:4
        for a = 1:4
            col = (b-1)*4 + a;
            Ce(:,col) = Ce(:,col) + w*FE.rhoCp*N(a)*udN(:,b) ...
                                  + w*tau.*udN(:,a).*udN(:,b);
            if consForm
                Ce(:,col) = Ce(:,col) + (w*FE.rhoCp*N(a)*N(b))*divu;
            end
        end
    end
end

De = kE * FE.Kcond(:).';                       % diffusion, NELx16
sT = reshape((Ce + De).', 16*NEL, 1);
KT = sparse(FE.iT, FE.jT, sT);                 % deliberately NOT symmetrised

F = FE.Fheat;
tf = FE.tFree; tx = FE.tFixed;
T = FE.tD;
T(tf) = KT(tf,tf) \ ( F(tf) - KT(tf,tx)*FE.tD(tx) );
t_therm = toc(t1);

% ---------- objective ----------
J = FE.cObj.' * T;          % area-mean rise over the heat block (see abSetupThermofluid)

% ---------- diagnostics ----------
if nargout > 3
    D = struct();
    D.t_flow = t_flow;  D.t_therm = t_therm;

    % TWO Peclet numbers, and they answer different questions.  Conflating them
    % was a real mistake here: the element number came out at 0.12 and was read
    % as "advection does not matter", when it actually says "the mesh resolves
    % the advection" -- which is also why SUPG changed the answer by only 8e-05.
    %   element  Pe_h = |u| h / 2a   -> does the discretisation need stabilising
    %   global   Pe_L = |u| L / a    -> does advection matter physically at all
    fl = rho(:) > 0.9;
    if ~any(fl); fl = rho(:) >= median(rho(:)); end  % '>' is also empty on a uniform field
    D.PeElemMax = max(Pe);
    D.PeElemMed = median(Pe);
    D.PeElemFluid = median(Pe(fl));
    Lref = 1;
    D.PeGlobal = median(sp(fl)) * Lref / median(alphaTh(fl));
    D.speedMax = max(sp);  D.tauMax = max(tau);

    % HEAT BALANCE.  All heat enters through the source (FE.Qin).  It can leave two
    % ways, and an earlier version of this check counted only the first:
    %   - advection through the natural outlet (zero diffusive flux there)
    %   - CONDUCTION into the Dirichlet inlet, which is a heat sink held at T=0
    % With k_solid = 100 k_fluid, a mixed design builds conductive paths back to
    % the inlet, and omitting that term showed a 78.6% "imbalance" on a solve
    % that was in fact correct.
    %
    % SIGN OF THE INLET TERM -- A DEFECT FOUND DURING THE PORT.  R = KT*T - F at a
    % Dirichlet node is the boundary term  oint N_a k grad T . n, i.e. the heat
    % flowing INTO the domain there.  Summing all equations (partition of unity)
    % gives the exact discrete identity
    %     Qin = QoutAdv - divTerm - sum(R(inlet)),
    % which the inherited test used, correctly, for its PASS criterion.  But the
    % inherited "naive" balance was written  Qout = QoutAdv + sum(R(inlet)),  with
    % the inlet term's sign reversed.  It was only ever printed, never gated on --
    % which is how it survived -- yet it is exactly the physical-flux balance the
    % v1.0 plan puts a 1% gate on.  Here the conduction LEAVING through the inlet
    % is named explicitly and carries the right sign.
    R = KT*T - F;                       % nonzero only at constrained nodes
    D.Qin        = FE.Qin;
    D.QoutAdv    = advectedOut(T, U, FE);
    D.QcondInlet = -sum(R(FE.tFixed));  % conduction leaving through the inlet
    D.QoutPhys   = D.QoutAdv + D.QcondInlet;
    D.advFraction = D.QoutAdv / max(D.Qin, eps);

    % WITH THE ADVECTIVE FORM the physical-flux balance does not close exactly:
    % with w = 1,  int u.grad T = oint T u.n - int T div(u),  and the Q1/Q1
    % stabilised velocity is not pointwise divergence free, so
    %     (Qin - QoutPhys) / Qin  =  -divTerm / Qin      EXACTLY.
    % The v1.0 heat-balance gate is therefore a gate on the discrete divergence
    % error.  WITH THE CONSERVATIVE FORM the same sum telescopes to the boundary
    % flux whatever div(u) is, so this ratio should be machine zero; divTerm is
    % still reported, now as a measure of how far the velocity is from solenoidal
    % rather than as an error in the balance.
    D.divTerm = divLeak(T, U, FE);
    D.heatImbalancePhys = (D.Qin - D.QoutPhys) / max(abs(D.Qin), eps);   % signed
    D.heatImbalanceAcct = abs(D.Qin - (D.QoutPhys - D.divTerm)) / max(abs(D.Qin), eps);

    % OUTLET BACKFLOW.  The outlet thermal condition (zero diffusive flux) is an
    % outflow condition; if fluid re-enters there, carrying unknown temperature,
    % it no longer holds.  Outward normal at the right edge is +x.
    un = U(3*FE.outNodes(:)-2);
    D.outletMinUn  = min(un);
    D.backflowFrac = mean(un < -1e-12*max(abs(un)));

    % SOLID LEAKAGE.  Advection uses the constant rhoCp in every element, and the
    % Brinkman term only makes the solid velocity SMALL, not zero.  Two measures:
    % the speed ratio solid/fluid, and the advective heat transport integrated
    % over solid elements as a fraction of the heat input.
    so = rho(:) < 0.1;  fl9 = rho(:) > 0.9;
    D.speedRatioSolid = mean(sp(so)) / max(mean(sp(fl9)), eps);
    D.QadvSolidAbs = advInRegion(T, U, FE, so) / max(abs(D.Qin), eps);
    if ~any(so); D.speedRatioSolid = NaN; D.QadvSolidAbs = NaN; end

    D.Tmax = max(T);  D.Tmean = mean(T);
    D.TmaxHeat = max(T(FE.objNodes));
    D.massImbalance = netFlux(U, FE);
end
end


function Q = advectedOut(T, U, FE)
% Advected heat leaving the domain:  oint rhoCp T (u.n) dGamma.
%
% Integrated over the WHOLE boundary, not over the outlet node list.  Two earlier
% versions of this were wrong in ways worth recording, because both produced
% plausible numbers:
%
%   1. Trapezoidal rule.  T and u are each linear along an edge, so the integrand
%      is their PRODUCT and trapezoid is not exact for it.  (Mass balance came
%      out machine-exact because there the integrand is a single linear
%      function, where trapezoid happens to be exact -- which is exactly why the
%      mass check passing gave false confidence in the heat check.)
%
%   2. Summing only edges BETWEEN outlet nodes.  That misses the two edges where
%      the opening meets the wall: one of their nodes is on the outlet and does
%      carry flow.  On a 96x48 mesh those two edges out of sixteen carried 0.0104
%      of 0.3332 -- a 3% error that shrank at first order under refinement and so
%      looked like ordinary discretisation error rather than a missing term.
%
% Walls contribute nothing because u = 0 there, and the inlet contributes nothing
% because T = 0 there, so integrating everywhere is both correct and simpler than
% enumerating the openings -- and it stays correct if the geometry changes.
nny = FE.nely+1; nnx = FE.nelx+1; h = FE.h;
nd = @(i,j) (i-1)*nny + j;
E = zeros(0,4);
for j = 1:nny-1; E(end+1,:) = [nd(1,j),   nd(1,j+1),   -1, 0]; end %#ok<AGROW>
for j = 1:nny-1; E(end+1,:) = [nd(nnx,j), nd(nnx,j+1),  1, 0]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,1),   nd(i+1,1),    0,-1]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,nny), nd(i+1,nny),  0, 1]; end %#ok<AGROW>
Q = 0;
for e = 1:size(E,1)
    a = E(e,1); b = E(e,2); nx = E(e,3); ny = E(e,4);
    ua = U(3*a-2)*nx + U(3*a-1)*ny;
    ub = U(3*b-2)*nx + U(3*b-1)*ny;
    Q = Q + (h/6)*FE.rhoCp*( 2*T(a)*ua + T(a)*ub + T(b)*ua + 2*T(b)*ub );
end
end


function A = advInRegion(T, U, FE, mask)
% int over the masked elements of rhoCp |u . grad T| dOmega  (Gauss quadrature)
Ue = U(FE.edofMat(mask,:));
uxN = Ue(:, [1 4 7 10]);  uyN = Ue(:, [2 5 8 11]);
Te  = T(FE.tdof(mask,:));
A = 0;
for g = 1:4
    N  = FE.Nq(g,:);  dN = FE.dNq(:,:,g);
    uq = uxN*N.';  vq = uyN*N.';
    dTx = Te*dN(1,:).';  dTy = Te*dN(2,:).';
    A = A + FE.wq(g) * FE.rhoCp * sum(abs(uq.*dTx + vq.*dTy));
end
end


function L = divLeak(T, U, FE)
% int rhoCp * T_h * div(u_h) dOmega -- the amount by which a non-divergence-free
% discrete velocity breaks the discrete heat balance.
Ue = U(FE.edofMat);
uxN = Ue(:, [1 4 7 10]);  uyN = Ue(:, [2 5 8 11]);
Te  = T(FE.tdof);
L = 0;
for g = 1:4
    N  = FE.Nq(g,:);  dN = FE.dNq(:,:,g);
    divu = uxN * dN(1,:).' + uyN * dN(2,:).';     % NELx1
    Tq   = Te * N.';
    L = L + FE.wq(g) * FE.rhoCp * sum(Tq .* divu);
end
end


function s = netFlux(U, FE)
nny = FE.nely+1; nnx = FE.nelx+1; h = FE.h; nd = @(i,j) (i-1)*nny + j;
E = zeros(0,4);
for j = 1:nny-1; E(end+1,:) = [nd(1,j),   nd(1,j+1),   -1, 0]; end %#ok<AGROW>
for j = 1:nny-1; E(end+1,:) = [nd(nnx,j), nd(nnx,j+1),  1, 0]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,1),   nd(i+1,1),    0,-1]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,nny), nd(i+1,nny),  0, 1]; end %#ok<AGROW>
s = 0;
for e = 1:size(E,1)
    a=E(e,1); b=E(e,2); nx=E(e,3); ny=E(e,4);
    s = s + 0.5*h*((U(3*a-2)*nx+U(3*a-1)*ny)+(U(3*b-2)*nx+U(3*b-1)*ny));
end
end
