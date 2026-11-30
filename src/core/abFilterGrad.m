function gx = abFilterGrad(grho, FE, x)
% abFilterGrad  Chain rule through abFilter: d f(rho(x))/dx from df/drho.
%
%   gx = abFilterGrad(grho, FE)        % no projection (FE.beta = 0)
%   gx = abFilterGrad(grho, FE, x)     % projection on: x is needed for drho/drhoTilde
%
%   rho = P( proj( F x ) ), so
%       gx = F' * ( mask .* proj'(F x) .* grho ),      F' = H diag(Hs)^-1
%   H is symmetric (its weights depend only on distance).  On passive elements
%   rho is a constant, so the mask zeroes them -- writing the chain inline as
%   H*(g./Hs), the way the frozen project did, would credit the heat block with
%   sensitivity it cannot have and push it into the neighbouring design
%   variables.  Every gradient in this project goes through this function and
%   testFullChain checks it by finite differences with the passive regions and
%   the projection present.

g = grho(:);
if isfield(FE,'passiveSolid')
    g(FE.passiveSolid | FE.passiveFluid) = 0;
end

if isfield(FE,'beta') && FE.beta > 0
    assert(nargin >= 3 && ~isempty(x), 'abFilterGrad:needX', ...
           '投影开启时必须传入设计变量 x（需要 dρ̄/dρ̃）');
    if FE.ft == 1
        rt = x(:);
    else
        rt = FE.H * x(:) ./ FE.Hs;
    end
    b = FE.beta;  e = FE.eta;
    dpr = b*(1 - tanh(b*(rt - e)).^2) / (tanh(b*e) + tanh(b*(1-e)));
    g = g .* dpr;
end

if FE.ft == 1
    gx = g;
else
    gx = FE.H * (g ./ FE.Hs);
end
end
