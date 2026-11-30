function [J, T, U, D, dp, S] = nsThermo(rho, FE, opt)
% nsThermo  State solve with Navier-Stokes flow: nsSolve, then the UNCHANGED
% thermal solve and diagnostics of physThermofluid on that velocity.
%
%   [J, T, U, D, dp, S] = nsThermo(rho, FE)          % FE.rhoF sets the inertia
%   [J, T, U, D, dp, S] = nsThermo(rho, FE, opt)     % opt passed to nsSolve
%
%   D gains D.ReCellMax (nsCellRe) and D.ns (the solver record S without the
%   factorisation).  Errors if the flow solve did not converge: a thermal field
%   on an unconverged velocity is not a result.
if nargin < 3; opt = struct(); end
[U, S] = nsSolve(rho, FE, opt);
assert(S.converged, 'nsThermo:noConv', 'NS 未收敛（%s，%d 次迭代，r = %.2e）', S.fail, S.nIt, S.rFinal);
[J, T, U, D] = physThermofluid(rho, FE, U);
dp = FE.cp' * U;
D.ReCellMax = nsCellRe(U, rho, FE, S.rhoF);   % the rhoF nsSolve used (0 when FE has none)
D.ns = rmfield(S, 'M');
end
