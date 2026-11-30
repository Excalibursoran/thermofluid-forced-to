function [J, g_rho, dp, g_dp, T, U, D] = physThermofluidSens(rho, FE, mode)
% physThermofluidSens  Coupled state solve plus the discrete coupled sensitivity.
%
%   [J, g_rho, dp, g_dp, T, U, D] = physThermofluidSens(rho, FE)
%   [~, ~, dp, g_dp, ~, U, D]      = physThermofluidSens(rho, FE, 'flowdp')
%
%   J      = mean temperature rise over the heated wall
%   g_rho  = dJ/drho, the SIGNED gradient
%   dp     = mean inlet pressure - mean outlet pressure
%   g_dp   = d(dp)/drho
%
%   SEQUENTIAL ADJOINT.  One-way coupling (rho -> u,p -> T) is what buys this.
%   With J = c'T, K_t(rho,U) T = F_t and K_f(rho) U = F_f:
%
%       dJ/drho_e = -lam_t' (dK_t/drho_e) T                     ... k(rho) path
%                   + lam_f' (dK_f/drho_e) U                    ... u(rho) path
%
%       lam_t = K_t^{-T} c            thermal adjoint
%       g_U   = d( lam_t' K_t(U) T )/dU     coupling source
%       lam_f = K_f^{-1} g_U          flow adjoint (K_f is symmetric)
%
%   Two things here are easy to get wrong and give a gradient that still points
%   roughly the right way:
%
%   1. K_t is NON-SYMMETRIC, so the thermal adjoint uses the TRANSPOSE.  Using
%      K_t itself runs, converges, and is wrong.  Note also that the transpose is
%      not obtained by reversing the velocity and reusing the same assembly --
%      the formal continuous adjoint of the convective term does carry a sign
%      flip, but the boundary treatment does not transform the same way.
%
%   2. Adding the flow and thermal sensitivities separately is wrong.  The
%      coupling term lam_f' (dK_f/drho) U is NOT the Stokes dissipation gradient;
%      it is driven by g_U, which comes from the thermal adjoint.  A "sum of the
%      two physics" gradient would look plausible and fail a Taylor test.
%
%   SUPG AND THE ADJOINT.  With FE.supg true the assembled operator contains a
%   stabilisation term whose tau depends on both u and k(rho), so a consistent
%   discrete adjoint needs those derivatives too.  They are NOT implemented here.
%   Rather than assume the omission is harmless, testThermofluidGrad measures it:
%   the Taylor test is run with SUPG off (where this adjoint is exact) and then
%   with SUPG on, and the difference is reported.  At the element Peclet numbers
%   of the cooling case SUPG changes the objective by about 8e-05, so the
%   expectation is that the inconsistency is small -- but expectation is not
%   evidence, which is why it is measured rather than argued.
%
%   MODE 'flowdp' (ROUTE A').  Two facts together motivate it.  Under mmaStep the
%   objective VALUE is never read, so a step needs only the objective gradient,
%   the constraint values and the constraint gradients.  And every surrogate
%   failure measured so far has been a CONSTRAINT failure, never an objective
%   one.  So one candidate method keeps the constraints exact and predicts only
%   the objective gradient.  The volume constraint is exact for free; the pressure
%   drop needs the flow state, and its gradient one extra back-substitution
%   against the same factorisation.
%
%   In 'flowdp' mode this function therefore computes the flow state, dp and
%   g_dp, and stops.  The thermal state, thermal adjoint, coupling source, flow
%   adjoint and objective gradient are all skipped.  J, g_rho and T are returned
%   as NaN so that any caller that uses them by mistake fails loudly instead of
%   optimising against zeros.
%
%   NO DUPLICATED PHYSICS.  Both modes run the SAME lines for the flow state and
%   the SAME nested functions for dp and g_dp, and testFlowDp asserts the two
%   modes return bit-identical U, dp and g_dp.  A separate "flow-only" function
%   would have been easier to write and is exactly how two implementations of
%   one quantity drift apart.

if nargin < 3 || isempty(mode); mode = 'full'; end
assert(any(strcmp(mode, {'full','flowdp'})), 'physThermofluidSens:mode', ...
       '未知模式 %s（可用 full / flowdp）', mode);
flowOnly = strcmp(mode, 'flowdp');

NEL = FE.NEL;

% ITEMISED TIMING.  Reported through D.t so that a cost study measures the
% COUPLED program rather than extrapolating from a pure-Stokes diagnostic, which
% is what the earlier "adjoint is 8.5% of a solve" figure did.  tic/toc costs a
% few microseconds against millisecond-scale blocks, so the instrumentation does
% not materially change what it measures; the residual between the sum of the
% parts and the total is reported rather than absorbed.
TM = struct();  tAll = tic;

%% ---------------- flow state ----------------
ta = tic;
[Kf, alpha, dalpha, tauP, dtau] = brinkmanAssembly(rho, FE);  Kf = (Kf+Kf')/2;
% TEST-ONLY SWITCHES, default absent.  They drop one gradient term each so that
% testFullChain can show the term matters: a check that only ever passes proves
% nothing about the term it is supposed to be checking.
if isfield(FE,'dbgNoDtau') && FE.dbgNoDtau; dtau = zeros(size(dtau)); end
TM.asmFlow = toc(ta);

fd = FE.freedofs; dd = FE.fixeddofs;
ta = tic;
dKf = decomposition(Kf(fd,fd), 'ldl');        % symmetric; reused by the adjoint
TM.factFlow = toc(ta);

ta = tic;
U = FE.uD;
U(fd) = dKf \ ( -Kf(fd,dd) * FE.uD(dd) );
TM.solveFlow = toc(ta);

Ue = U(FE.edofMat);      % element velocity dofs; used by both dp and the thermal part

%% ---------------- ROUTE A': flow state + pressure drop only ----------------
if flowOnly
    dp = pressureDropValue();
    ta = tic;
    g_dp = pressureDropGrad();
    TM.gradDp = toc(ta);
    J = NaN;  g_rho = nan(FE.nely, FE.nelx);  T = nan(FE.nnodes, 1);
    if nargout > 6
        TM.total = toc(tAll);
        D = struct('mode', mode, 't', timingSummary());
    end
    return;
end

ta = tic;
%% ---------------- thermal state ----------------
uxN = Ue(:, [1 4 7 10]);  uyN = Ue(:, [2 5 8 11]);
kE  = FE.kSolid + (FE.kFluid - FE.kSolid) * rho(:);
dkE = (FE.kFluid - FE.kSolid);                 % scalar, linear mixture

sp  = sqrt(mean(uxN,2).^2 + mean(uyN,2).^2);
alphaTh = kE / FE.rhoCp;
Pe  = sp * FE.h ./ (2*alphaTh);
tau = zeros(NEL,1);
% SUPG: the source term lacks its stabilisation part here too (see physThermofluid).
if FE.supg
    act = sp > 1e-12;
    tau(act) = (FE.h ./ (2*sp(act))) .* (coth(Pe(act)) - 1./Pe(act));
end

% ADVECTION FORM.  'adv' is  int w rhoCp u.grad T ; 'cons' adds  int w rhoCp T div(u),
% making the element operator the discretisation of div(uT).  Summed with w = 1
% the conservative form telescopes to the boundary flux WHATEVER div(u) is, so the
% global energy balance closes exactly -- which the advective form cannot do when
% the Q1/Q1 velocity is not pointwise divergence free (P1: -27.6% on a grey design).
% The extra term does not depend on rho, so dK_t/drho is unchanged, but it DOES
% depend on u, so the coupling source below gains a matching term.
consForm = strcmp(FE.advForm, 'cons');
Ce = zeros(NEL,16);
for g = 1:4
    N = FE.Nq(g,:);  dN = FE.dNq(:,:,g);  w = FE.wq(g);
    udN = (uxN*N.')*dN(1,:) + (uyN*N.')*dN(2,:);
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
De = kE * FE.Kcond(:).';
Kt = sparse(FE.iT, FE.jT, reshape((Ce+De).', 16*NEL, 1));
TM.asmTherm = toc(ta);
ta = tic;

F  = FE.Fheat;
tf = FE.tFree; tx = FE.tFixed;
T  = FE.tD;
T(tf) = Kt(tf,tf) \ ( F(tf) - Kt(tf,tx)*FE.tD(tx) );
TM.solveTherm = toc(ta);

% Objective as a linear functional J = cObj' T.  In the volume-source problem
% cObj holds the area weights of the heat block (J = its area-mean rise); in the
% legacy wall mode it is 1/n on the heated wall nodes, i.e. the old node mean.
% The SAME vector is the right-hand side of the thermal adjoint below, so the
% value and its gradient cannot disagree about what J is.
J = FE.cObj.' * T;

%% ---------------- pressure drop (the pumping-cost constraint) ----------------
% dp = <p>_inlet - <p>_outlet, a linear functional cp' U (section averages in the
% volume problem, node means in legacy mode -- see abSetupThermofluid).
% Its gradient needs one more adjoint, but against the SAME factorisation, so it
% costs a back-substitution rather than a solve.  The constraint needs both a
% value AND a gradient: a surrogate protocol that predicts only the temperature
% gradient cannot enforce it, which is why it is computed here and not bolted on
% in the optimiser.
dp = pressureDropValue();

if nargout < 2
    if nargout > 6; D = diagnostics(); end
    return;
end

ta = tic;
%% ---------------- thermal adjoint  (TRANSPOSE) ----------------
c = FE.cObj;                                   % dJ/dT, same vector as the value
lamT = zeros(FE.nnodes,1);
lamT(tf) = Kt(tf,tf).' \ c(tf);                % note the transpose
TM.adjTherm = toc(ta);
ta = tic;

%% ---------------- coupling source g_U ----------------
% lam' C T = sum_g w rhoCp * lam_q * (u_q . grad T_q), so
%   d/du_c^x = sum_g w rhoCp lam_q N_g(c) dTdx_q
% Only the advection block depends on u here; the SUPG contribution to this
% derivative is the omission documented in the header.
lamE = lamT(FE.tdof);  Te = T(FE.tdof);
gUx = zeros(NEL,4);  gUy = zeros(NEL,4);
for g = 1:4
    N = FE.Nq(g,:);  dN = FE.dNq(:,:,g);  w = FE.wq(g);
    lamq = lamE * N.';                          % NELx1
    dTx  = Te * dN(1,:).';
    dTy  = Te * dN(2,:).';
    gUx = gUx + (w*FE.rhoCp) * (lamq .* dTx) * N;
    gUy = gUy + (w*FE.rhoCp) * (lamq .* dTy) * N;
    if consForm && ~(isfield(FE,'dbgNoConsCoupling') && FE.dbgNoConsCoupling)
        % d/du_c of  int rhoCp lam T div(u)  =  int rhoCp lam T dN_c/dx
        % (the dbg switch drops it so testFullChain can show the term matters)
        Tq  = Te * N.';
        gUx = gUx + (w*FE.rhoCp) * (lamq .* Tq) * dN(1,:);
        gUy = gUy + (w*FE.rhoCp) * (lamq .* Tq) * dN(2,:);
    end
end
gU = zeros(FE.ndof,1);
gU = gU + accumarray(reshape(FE.edofMat(:,[1 4 7 10]),[],1), gUx(:), [FE.ndof 1]);
gU = gU + accumarray(reshape(FE.edofMat(:,[2 5 8 11]),[],1), gUy(:), [FE.ndof 1]);
TM.coupSrc = toc(ta);
ta = tic;

%% ---------------- flow adjoint ----------------
lamF = zeros(FE.ndof,1);
lamF(fd) = dKf \ gU(fd);                        % back-substitution, factor reused
TM.adjFlow = toc(ta);
ta = tic;

%% ---------------- assemble the gradient ----------------
% k(rho) path: -lam_t' (dKt/drho_e) T  with dKt/drho_e = dk * Kcond
termK = -dkE * sum((lamE * FE.Kcond) .* Te, 2);

% u(rho) path: +lam_f' (dKf/drho_e) U.  With the Darcy-Stokes stabilisation the
% operator has TWO design-dependent pieces,
%     dKf/drho_e = dalpha_e * Kmass + dtau_e * Kstab0,
% and dropping the second one leaves a gradient that still points roughly the
% right way -- which is why testFullChain checks it with the term removed too.
% In 'const' mode dtau is exactly zero and this reduces to the old expression.
LFe   = lamF(FE.edofMat);
termU = dalpha .* sum((LFe * FE.Kmass) .* Ue, 2) ...
      + dtau   .* sum((LFe * FE.Kstab0) .* Ue, 2);

g_rho = reshape(termK + termU, FE.nely, FE.nelx);
TM.grad = toc(ta);

%% ---------------- pressure-drop gradient ----------------
ta = tic;
if nargout > 3
    g_dp = pressureDropGrad();
end
TM.gradDp = toc(ta);

if nargout > 6; D = diagnostics(); end

%% ---------------- nested ----------------
    function dpOut = pressureDropValue()
        % The one definition of dp, shared by both modes: FE.cp from the setup.
        dpOut = FE.cp' * U;
    end

    function gdpOut = pressureDropGrad()
        % d(dp)/drho_e = -mu' (dKf/drho_e) U   with   mu = Kf^{-1} cp
        % Sign note: the state derivative is dU/drho = -Kf^{-1}(dKf/drho)U, so the
        % minus sign belongs here and NOT in the objective's coupling term, where
        % the two minus signs already cancelled.  Getting this wrong flips the
        % constraint gradient, which an optimiser will happily follow away from
        % feasibility.
        muG = zeros(FE.ndof,1);
        muG(fd) = dKf \ FE.cp(fd);
        MUeG = muG(FE.edofMat);
        gdpOut = reshape(-( dalpha .* sum((MUeG * FE.Kmass) .* Ue, 2) ...
                          + dtau   .* sum((MUeG * FE.Kstab0) .* Ue, 2) ), ...
                         FE.nely, FE.nelx);
    end

    function t = timingSummary()
        % Sum of the named parts, and the residual against the measured total.
        nm = {'asmFlow','factFlow','solveFlow','asmTherm','solveTherm', ...
              'adjTherm','coupSrc','adjFlow','grad','gradDp'};
        s = 0;
        for ii = 1:numel(nm)
            if isfield(TM, nm{ii}); s = s + TM.(nm{ii}); end
        end
        t = TM;  t.parts = s;  t.residual = TM.total - s;
        t.residFrac = t.residual / max(TM.total, eps);
    end

    function D = diagnostics()
        D = struct();
        D.mode = mode;

        % Itemised cost of the COUPLED program.  The residual between the sum of
        % the named parts and the measured total is REPORTED, not absorbed: a
        % residual that is not small means real work sits outside every named
        % block, and quoting the blocks as though they were the whole cost would
        % then understate it.  The earlier "adjoint is 8.5% of a solve" figure
        % came from a pure-Stokes diagnostic and never had this check.
        TM.total = toc(tAll);
        D.t = timingSummary();

        fl = rho(:) > 0.9;
        if ~any(fl); fl = rho(:) >= median(rho(:)); end   % 均匀场时 '>' 也为空
        D.PeElemFluid = median(Pe(fl));
        % Watched along a trajectory, not just at the start: as the design
        % consolidates the flow into narrow channels the local velocity rises,
        % so the ELEMENT Peclet number rises too.  With Pe_h = |u|h/(2a) as defined
        % above, Galerkin stays free of oscillations only while Pe_h < 1 (this
        % comment said "about 2" until 2026-09-19, the threshold of the other
        % convention Pe = |u|h/a).  Past it the discretisation needs SUPG, and this
        % adjoint is inconsistent when SUPG is on -- so the optimisation is only
        % trustworthy while this stays below 1.  P3 reached 0.93.
        D.PeElemMax = max(Pe);
        D.PeGlobal = median(sp(fl)) / median(alphaTh(fl));
        D.Tmax = max(T);  D.speedMax = max(sp);
        D.termK = sum(abs(termKsafe()));
        D.termU = sum(abs(termUsafe()));
        D.couplingShare = D.termU / max(D.termK + D.termU, eps);
    end
    function v = termKsafe(); if exist('termK','var'); v = termK; else; v = 0; end; end
    function v = termUsafe(); if exist('termU','var'); v = termU; else; v = 0; end; end
end
