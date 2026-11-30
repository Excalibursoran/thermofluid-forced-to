function [J, T, U, D, dp] = crispSolve(rho, FE, flowFun)
% crispSolve  The same problem with an EXPLICIT no-slip wall instead of Brinkman.
%
%   [J, T, U, D, dp] = crispSolve(rho, FE)
%   [J, T, U, D, dp] = crispSolve(rho, FE, flowFun)   % S line
%
%   flowFun (v1.6.0-ns): a handle U = flowFun(rhoBin, FE2) that solves the flow on
%   the locked mesh -- the Navier-Stokes solve -- so the explicit-wall reference
%   is built by exactly these lines whatever the flow model.  Absent: Stokes,
%   unchanged.
%
%   The design is thresholded at 0.5.  Every node belonging to a solid element
%   has u = v = 0 imposed, so the fluid region is the union of the fluid elements
%   and its boundary is a real no-slip wall (a staircase one, on this mesh).
%   Inlet and outlet nodes keep their own conditions; the parabolic inlet profile
%   is zero at the opening ends anyway, so no node is asked for two values.
%
%   WHY IT EXISTS.  A density method never has walls: the Brinkman term only makes
%   the solid velocity small.  How small is a modelling choice (alpha_max), and
%   P0 already measured the consequence -- the sharp straight channel has
%   dp = 221.3 where an ideal no-slip channel of the same width has
%   12 mu U_m L / D^2 = 288, i.e. 23% lower, because the Brinkman boundary layer
%   sqrt(mu/alpha_max) is 3.8% of the opening height.  This function is the
%   reference that turns that into a measured error rather than an argument, and
%   it is also what P3 re-analyses a thresholded design with.
%
%   The thermal problem is unchanged: conduction in the solid, advection where
%   there is flow, same k(gamma).

solidEl = rho(:) < 0.5;
nodesSolid = unique(FE.nodeMat(solidEl,:));
lock = setdiff(nodesSolid(:), [FE.inNodes(:); FE.outNodes(:)]);

FE2 = FE;
isD = FE.isD;  uD = FE.uD;
isD(3*lock-2) = true;  uD(3*lock-2) = 0;
isD(3*lock-1) = true;  uD(3*lock-1) = 0;
FE2.isD = isD;  FE2.uD = uD;
FE2.fixeddofs = find(isD)';
FE2.freedofs  = find(~isD)';

rhoBin = reshape(double(~solidEl), FE.nely, FE.nelx);
if nargin >= 3 && ~isempty(flowFun)
    [J, T, U, D] = physThermofluid(rhoBin, FE2, flowFun(rhoBin, FE2));
else
    [J, T, U, D] = physThermofluid(rhoBin, FE2);
end
dp = FE.cp' * U;
D.nLocked = numel(lock);
end
