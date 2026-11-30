function [rho, rhoTilde] = abFilter(x, FE)
% abFilter  The design-to-physical-density map, rho = P( proj( F x ) ).
%
%   [rho, rhoTilde] = abFilter(x, FE)      x: NEL-vector or nely x nelx
%
%   F     density filter: ft = 1 -> identity, ft = 2 -> diag(Hs)^-1 H
%   proj  smooth Heaviside (tanh), sharpness FE.beta, threshold FE.eta.
%         FE.beta = 0 disables it and the map is the plain filter.
%   P     passive overwrite: rho = 0 on FE.passiveSolid, 1 on FE.passiveFluid
%
%   WHY A PROJECTION IS HERE AT ALL.  P1.4 chose alpha_max = 1e6 so that the
%   Brinkman solid imitates a wall to within 1.4-2.4% in pressure drop.  At that
%   hardness the filter's grey band is no longer cosmetic: the SAME channel,
%   filtered, has a pressure drop 50% above its thresholded realisation, because
%   grey cells are nearly impermeable.  A design representation that disagrees
%   with its own crisp geometry by half cannot support the P3 acceptance
%   ("the crisp design still satisfies the constraints").  The projection is the
%   standard remedy; P1.6 chooses beta and the radius by a registered rule.
%
%   The overwrite comes last, so passive elements are exactly 0 or 1 whatever the
%   filter and projection do around them.  abFilterGrad must mirror every step
%   here -- the two files change together.

if FE.ft == 1
    rhoTilde = x(:);
else
    rhoTilde = FE.H * x(:) ./ FE.Hs;
end

if isfield(FE,'beta') && FE.beta > 0
    b = FE.beta;  e = FE.eta;
    r = (tanh(b*e) + tanh(b*(rhoTilde - e))) / (tanh(b*e) + tanh(b*(1-e)));
else
    r = rhoTilde;
end

if isfield(FE,'passiveSolid')
    r(FE.passiveSolid) = 0;
    r(FE.passiveFluid) = 1;
end
rho = reshape(r, FE.nely, FE.nelx);
end
