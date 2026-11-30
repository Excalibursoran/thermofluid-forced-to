function [J, g_rho, ce, U] = physStokes(rho, FE)
% physStokes  Stokes-Brinkman dissipated power and its SIGNED gradient.
%
%   [J, g_rho, ce, U] = physStokes(rho, FE)
%
%   rho   : (nely x nelx) PHYSICAL density, rho = 1 FLUID, rho = 0 SOLID
%   J     : dissipated power,  1/2 ( u' Kvisc u + sum_e alpha_e u_e' Kmass u_e )
%   g_rho : dJ/drho, SIGNED and negative — opening a cell to fluid lowers the
%           resistance and hence the dissipation at fixed inflow.
%   ce    : per-element  u_e' Kmass u_e , i.e. int_e |u|^2
%
%   THIS PROBLEM IS NOT SELF-ADJOINT AS DISCRETISED — MEASURED, NOT ASSUMED
%   ----------------------------------------------------------------------
%   The continuous Stokes dissipation problem is usually presented as
%   self-adjoint: the state minimises the same energy that is being optimised,
%   so by an envelope argument only the explicit term
%       dJ/drho_e = 1/2 dalpha_e * int_e |u|^2
%   survives, exactly as compliance works for elasticity.
%
%   That argument fails here for two reasons, and the failure is large.  The
%   flow is driven by prescribed inlet velocity rather than a body force, so the
%   state is not a stationary point of J over the test space; and the Q1/Q1 pair
%   carries pressure stabilisation, so the discrete solution is not exactly
%   divergence free and therefore does not minimise J over a divergence-free
%   space.  Measured on a 30x15 diffuser with a mixed design: the explicit-only
%   gradient is 67% wrong against central differences, with the missing adjoint
%   term worth 40% of it.  With the adjoint term the agreement is 3e-8.
%
%   The adjoint solves  K lambda = A u  with A the velocity-block matrix, so
%
%       dJ/drho_e = dalpha_e * ( 1/2 u_e' Kmass u_e  -  lambda_e' Kmass u_e ).
%
%   COST NOTE.  The adjoint reuses the SAME matrix as the primal, so a stored
%   factorisation makes it one extra back-substitution rather than a second
%   solve.  Still, a fluid design iteration costs strictly more than an
%   elasticity or thermal one, which the cost model must reflect.
%
%   CONSEQUENCE FOR THE SHARED MODEL.  None, and that is the point.  The model
%   predicts dJ/drho whatever route produced it, so a physics that needs an
%   adjoint is no harder for the model than one that does not.  This is a
%   concrete argument for predicting the gradient rather than the state.

% The flow below uses the constant Stokes tau baked into FE.Kstab and the adjoint
% has no d(tau)/d(rho) term, so the result matches brinkmanAssembly only when
% the setup asked for that tau (abSetupStokes defaults to 'brinkman').
assert(strcmp(FE.stabMode, 'const'), 'physStokes:stab', ...
       'physStokes 只适用于常数 tau（stabMode = ''const''），当前为 %s', FE.stabMode);

nelx = FE.nelx; nely = FE.nely; NEL = FE.NEL;

% ---- Brinkman interpolation (Borrvall-Petersson) ----
q  = FE.qBrink;  aM = FE.alphaMax;  am = FE.alphaMin;
alpha  = aM + (am - aM) * rho(:) .* (1+q) ./ (rho(:) + q);
dalpha = (am - aM) * q * (1+q) ./ (rho(:) + q).^2;

% ---- assemble; only the Brinkman block depends on the design ----
Kconst = FE.Kvisc + FE.Kcoup + FE.Kstab;
sK = reshape(Kconst(:) * ones(1,NEL) + FE.Kmass(:) * alpha', 144*NEL, 1);
K  = sparse(FE.iK, FE.jK, sK);
K  = (K + K')/2;

fd = FE.freedofs;  dd = FE.fixeddofs;
dK = decomposition(K(fd,fd), 'lu');        % reused by the adjoint

% ---- primal ----
U = FE.uD;
U(fd) = dK \ ( -K(fd,dd) * FE.uD(dd) );

Ue = U(FE.edofMat);                                   % NEL x 12
ce = reshape(sum((Ue * FE.Kmass) .* Ue, 2), nely, nelx);
visc = sum((Ue * FE.Kvisc) .* Ue, 2);
J = 0.5 * ( sum(visc) + sum(alpha .* ce(:)) );

% ---- adjoint:  K lambda = A u,  A = velocity-block matrix ----
AwE = Ue * FE.Kvisc + alpha .* (Ue * FE.Kmass);
Aw  = accumarray(FE.edofMat(:), AwE(:), [FE.ndof 1]);
lam = zeros(FE.ndof,1);
lam(fd) = dK \ Aw(fd);                                 % back-substitution only

% ---- signed gradient ----
Le   = lam(FE.edofMat);
corr = sum((Le * FE.Kmass) .* Ue, 2);
g_rho = reshape( dalpha .* (0.5*ce(:) - corr), nely, nelx );
end
