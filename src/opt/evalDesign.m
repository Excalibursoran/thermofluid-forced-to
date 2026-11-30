function E = evalDesign(x, FE, o, wantDiag)
% evalDesign  THE evaluation of a design, used by the optimisation loop, by
% polishToFeasible and by the tests.  There is no second copy of this chain.
%
%   E = evalDesign(x, FE, o)
%   E = evalDesign(x, FE, o, true)     % also return the solver diagnostics E.D
%
%   x  [NEL x 1]  design variables; passive entries are reset here
%   o  problem definition (reference_case): volfrac, dpMax
%
%   E.J  E.dp  E.V       objective, pressure drop, ACTIVE-region fluid fraction
%   E.g   [2 x 1]        [g_V; g_p] = [V/volfrac - 1; dp/dpMax - 1]   (order fixed)
%   E.df0 [NEL x 1]      dJ/dx
%   E.dg  [2 x NEL]      d[g_V; g_p]/dx
%   E.x  E.rho  E.grey   design (passive reset), projected density, grey fraction
%   E.D                  solver diagnostics when asked for (else [])
%
%   WHY ONE FUNCTION.  The ported polishToFeasible still evaluated the frozen
%   project's chain: no projection, the volume averaged over EVERY element
%   (heat block and buffers included), and a constant volume gradient.  With
%   projection on, the volume gradient depends on x, and the fixed regions are
%   not design -- so each of those three would have given wrong constraint values
%   without raising an error.  The chain below is exactly the one testFullChain
%   verifies by finite differences:  x -> abFilter -> physThermofluidSens ->
%   abFilterGrad.

if nargin < 4 || isempty(wantDiag); wantDiag = false; end
tc = tic;
x = setPassive(x(:), FE);
rho = abFilter(x, FE);
tChain = toc(tc);
tp = tic;
if wantDiag
    [J, gJr, dp, gdr, ~, ~, D] = physThermofluidSens(rho, FE);
else
    [J, gJr, dp, gdr] = physThermofluidSens(rho, FE);
    D = [];
end
tPhys = toc(tp);
tc = tic;
gVr = zeros(FE.NEL, 1);  gVr(FE.active) = 1/FE.nActive;
gJx = abFilterGrad(gJr, FE, x);
gdx = abFilterGrad(gdr, FE, x);
gVx = abFilterGrad(gVr, FE, x);
V = mean(rho(FE.active));
tChain = tChain + toc(tc);

E = struct();
E.x = x;  E.rho = rho;
E.J = J;  E.dp = dp;  E.V = V;
E.g   = [V/o.volfrac - 1 ; dp/o.dpMax - 1];
E.df0 = gJx;
E.dg  = [gVx.'/o.volfrac ; gdx.'/o.dpMax];
ra = rho(FE.active);
E.grey = mean(min(ra, 1 - ra) > 0.05);       % same metric as p1_projection
E.D = D;
% added for P4 (values above unchanged): the physics sensitivities in rho-space,
% which the cheap predictors store and extrapolate, and the wall time split
% between the solve and the filter/projection chain
E.gJr = gJr(:);  E.gdr = gdr(:);
E.tPhys = tPhys;  E.tChain = tChain;
end
