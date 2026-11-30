function x = setPassive(x, FE)
% setPassive  Hold the design variables of the fixed regions at their values:
% 0 in the heat-source block (solid), 1 in the inlet/outlet buffers (fluid).
%
%   x = setPassive(x, FE)
%
%   The optimiser only ever updates x(FE.active).  The passive entries still
%   enter the filtered density of their active neighbours, so they must carry
%   the physical value of the region, not whatever an initial design put there.

x = x(:);
if isfield(FE,'passiveSolid')
    x(FE.passiveSolid) = 0;
    x(FE.passiveFluid) = 1;
end
end
