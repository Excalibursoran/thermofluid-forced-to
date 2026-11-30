function [Kf, alpha, dalpha, tau, dtau] = brinkmanAssembly(rho, FE)
% brinkmanAssembly  The flow matrix and the two design-dependent coefficients.
%
%   [Kf, alpha, dalpha, tau, dtau] = brinkmanAssembly(rho, FE)
%
%   One place builds the flow operator, so the state solve and the sensitivity
%   cannot drift apart -- the failure mode that duplicated physics always ends in.
%
%   alpha(gamma) = aMax + (aMin - aMax) gamma (1+q)/(gamma+q)      Brinkman friction
%
%   tau, the pressure stabilisation, depends on the mode:
%     'const'     tau = h^2/(12 mu)                  (Stokes; what the frozen
%                 project used, kept so testPortRegression stays bit-identical)
%     'brinkman'  tau_e = h^2/(12 mu + alpha_e h^2)  (Darcy-Stokes)
%
%   WHY 'brinkman' EXISTS.  With alpha_max = 1e6 -- the value P1.4 needed for the
%   solid to act like a wall -- a constant tau leaves the discrete velocity far
%   from divergence free wherever the design is grey.  The heat-balance error is
%   exactly -int rhoCp T div(u), and it came out at -55% of the heat input on a
%   mixed design, which is where every optimisation starts.  tau_e -> 1/alpha_e
%   where the Brinkman term dominates, which is the standard Darcy-Stokes choice.
%
%   CONSEQUENCE FOR THE ADJOINT: tau is now design dependent, so
%       dKf/dgamma_e = dalpha_e * Kmass + dtau_e * Kstab0
%   and the second term must appear in the flow adjoint and the dp gradient.
%   In 'const' mode dtau is exactly zero, so those expressions reduce to the old
%   ones bit for bit.

NEL = FE.NEL;
q = FE.qBrink;  aM = FE.alphaMax;  am = FE.alphaMin;
alpha  = aM + (am-aM)*rho(:).*(1+q)./(rho(:)+q);
dalpha = (am-aM)*q*(1+q)./(rho(:)+q).^2;

switch FE.stabMode
    case 'const'
        tau  = FE.tauConst*ones(NEL,1);
        dtau = zeros(NEL,1);
        % the legacy assembly, unchanged: tau is inside FE.Kstab
        Kc = FE.Kvisc + FE.Kcoup + FE.Kstab;
        sK = reshape(Kc(:)*ones(1,NEL) + FE.Kmass(:)*alpha', 144*NEL, 1);
    case 'brinkman'
        den  = 12*FE.mu + alpha*FE.h^2;
        tau  = FE.h^2 ./ den;
        dtau = -(FE.h^4 ./ den.^2) .* dalpha;
        Kc = FE.Kvisc + FE.Kcoup;
        sK = reshape(Kc(:)*ones(1,NEL) + FE.Kmass(:)*alpha' + FE.Kstab0(:)*tau', ...
                     144*NEL, 1);
    otherwise
        error('brinkmanAssembly:mode', '未知稳定化模式 %s', FE.stabMode);
end
Kf = sparse(FE.iK, FE.jK, sK);
end
