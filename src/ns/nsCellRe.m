function [ReMax, Reh] = nsCellRe(U, rho, FE, rhoF)
% nsCellRe  Element Reynolds number Re_h = rho_f |u_e| h / (2 mu), maximum over
% FLUID elements (rho >= 0.5) -- the registered rule V8 (S line): Galerkin
% convection is free of node-to-node wiggles while Re_h <= 1.
%
%   [ReMax, Reh] = nsCellRe(U, rho, FE)          % rho_f from FE.rhoF
%   [ReMax, Reh] = nsCellRe(U, rho, FE, rhoF)
%
%   |u_e| is the speed of the element-mean nodal velocity, the same quantity the
%   thermal Peclet diagnostic uses (physThermofluid: sp), so Re_h and Pe_h are
%   read off one velocity measure.
if nargin < 4 || isempty(rhoF); rhoF = FE.rhoF; end
Ue = U(FE.edofMat);
sp = sqrt(mean(Ue(:,[1 4 7 10]),2).^2 + mean(Ue(:,[2 5 8 11]),2).^2);
Reh = rhoF * sp * FE.h / (2*FE.mu);
fl = rho(:) >= 0.5;
if any(fl); ReMax = max(Reh(fl)); else; ReMax = 0; end
end
