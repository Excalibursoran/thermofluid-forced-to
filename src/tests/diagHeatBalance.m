function diagHeatBalance()
% diagHeatBalance  Which term in the heat balance is actually wrong?
%
%   The discrete identity should hold to machine precision:
%
%       1' KT T = rhoCp * int u.grad T          (diffusion and SUPG rows sum to 0)
%               = rhoCp * [ oint T u.n  -  int T div u ]
%       1' KT T = sum(F) + sum(R at Dirichlet nodes)
%
%   so  Qin = QoutAdv - divTerm - QoutInlet  exactly.  It does not: about 3% at
%   96x48, falling roughly first order with h.  Two wrong explanations have
%   already been tried and discarded (a missing inlet-conduction term, then a
%   trapezoidal rule applied to a product of two linear functions -- that one was
%   real and fixed a 1.56 discrepancy down to 1.4e-02).  Rather than reason about
%   the remainder, each term is evaluated separately so the faulty one is named.

fprintf('\n=== 热平衡逐项定位 ===\n\n');

for nn = [48 96]
    o = struct('nelx',2*nn,'nely',nn,'volfrac',0.35,'penal',3.0,'rmin',2.0, ...
               'ft',2,'signedGrad',true,'caseName','cooling', ...
               'kFluid',0.01,'kSolid',1.0,'rhoCp',1.0,'qWall',1.0, ...
               'heatSpan',[1/3 2/3],'supg',true);
    FE = abSetupThermofluid(o);
    rho = ones(FE.nely, FE.nelx);

    [KT, T, U, F] = rebuild(rho, FE);

    lhs   = sum(KT*T);                       % 1' KT T
    Rvec = KT*T - F;
    rhs   = sum(F) + sum(Rvec(FE.tFixed));
    intUgradT = volUgradT(T, U, FE);
    surfTun   = surfFlux(T, U, FE);
    divT      = volTdivU(T, U, FE);

    fprintf('%dx%d\n', 2*nn, nn);
    fprintf('  1''*KT*T                 = %+.8e\n', lhs);
    fprintf('  sum(F) + 反力           = %+.8e   差 %.2e  <- 按构造应为 0\n', ...
            rhs, abs(lhs-rhs)/max(abs(lhs),eps));
    fprintf('  rhoCp*∫u·∇T (体积分)    = %+.8e   与 1''KT T 差 %.2e\n', ...
            intUgradT, abs(lhs-intUgradT)/max(abs(lhs),eps));
    fprintf('  ∮T u·n − ∫T div u       = %+.8e   与体积分差 %.2e\n', ...
            surfTun - divT, abs(intUgradT-(surfTun-divT))/max(abs(intUgradT),eps));
    fprintf('    其中 ∮T u·n = %+.8e，∫T div u = %+.8e\n\n', surfTun, divT);
end

fprintf(['判读：第一处不为零的差就是出错的地方。\n' ...
         '  1''KT T 与 ∫u·∇T 不符 -> 组装（对流/扩散/SUPG 行和）有问题\n' ...
         '  体积分与面积分-散度不符 -> 边界积分或散度项算错\n\n']);
end


function [KT, T, U, F] = rebuild(rho, FE)
q = FE.qBrink; aM = FE.alphaMax; am = FE.alphaMin; NEL = FE.NEL;
alpha = aM + (am-aM)*rho(:).*(1+q)./(rho(:)+q);
Kc = FE.Kvisc + FE.Kcoup + FE.Kstab;
sK = reshape(Kc(:)*ones(1,NEL) + FE.Kmass(:)*alpha', 144*NEL, 1);
K  = sparse(FE.iK, FE.jK, sK);  K = (K+K')/2;
U = FE.uD;  U(FE.freedofs) = K(FE.freedofs,FE.freedofs) \ ...
        ( -K(FE.freedofs,FE.fixeddofs) * FE.uD(FE.fixeddofs) );

Ue = U(FE.edofMat);  uxN = Ue(:,[1 4 7 10]);  uyN = Ue(:,[2 5 8 11]);
kE = FE.kSolid + (FE.kFluid - FE.kSolid) * rho(:);
sp = sqrt(mean(uxN,2).^2 + mean(uyN,2).^2);
Pe = sp * FE.h ./ (2*kE/FE.rhoCp);
tau = zeros(NEL,1);
if FE.supg
    a = sp > 1e-12;
    tau(a) = (FE.h./(2*sp(a))) .* (coth(Pe(a)) - 1./Pe(a));
end
Ce = zeros(NEL,16);
for g = 1:4
    N = FE.Nq(g,:); dN = FE.dNq(:,:,g); w = FE.wq(g);
    udN = (uxN*N.')*dN(1,:) + (uyN*N.')*dN(2,:);
    for b = 1:4; for a = 1:4
        Ce(:,(b-1)*4+a) = Ce(:,(b-1)*4+a) + w*FE.rhoCp*N(a)*udN(:,b) ...
                                          + w*tau.*udN(:,a).*udN(:,b);
    end; end
end
De = kE * FE.Kcond(:).';
KT = sparse(FE.iT, FE.jT, reshape((Ce+De).', 16*NEL, 1));
F  = FE.Fheat;
T  = FE.tD;
T(FE.tFree) = KT(FE.tFree,FE.tFree) \ ( F(FE.tFree) - KT(FE.tFree,FE.tFixed)*FE.tD(FE.tFixed) );
end


function v = volUgradT(T, U, FE)
Ue = U(FE.edofMat); uxN = Ue(:,[1 4 7 10]); uyN = Ue(:,[2 5 8 11]);
Te = T(FE.tdof);  v = 0;
for g = 1:4
    N = FE.Nq(g,:); dN = FE.dNq(:,:,g);
    gT = Te*dN(1,:).' ; gTy = Te*dN(2,:).';
    v = v + FE.wq(g)*FE.rhoCp*sum( (uxN*N.').*gT + (uyN*N.').*gTy );
end
end


function v = volTdivU(T, U, FE)
Ue = U(FE.edofMat); uxN = Ue(:,[1 4 7 10]); uyN = Ue(:,[2 5 8 11]);
Te = T(FE.tdof); v = 0;
for g = 1:4
    N = FE.Nq(g,:); dN = FE.dNq(:,:,g);
    v = v + FE.wq(g)*FE.rhoCp*sum( (Te*N.') .* (uxN*dN(1,:).' + uyN*dN(2,:).') );
end
end


function s = surfFlux(T, U, FE)
% oint T u.n over the WHOLE boundary, not just the outlet -- if a wall node has
% a nonzero normal velocity this picks it up, which the outlet-only version
% could not.
nny = FE.nely+1; nnx = FE.nelx+1; h = FE.h; nd = @(i,j) (i-1)*nny + j;
E = zeros(0,4);
for j = 1:nny-1; E(end+1,:) = [nd(1,j),   nd(1,j+1),   -1, 0]; end %#ok<AGROW>
for j = 1:nny-1; E(end+1,:) = [nd(nnx,j), nd(nnx,j+1),  1, 0]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,1),   nd(i+1,1),    0,-1]; end %#ok<AGROW>
for i = 1:nnx-1; E(end+1,:) = [nd(i,nny), nd(i+1,nny),  0, 1]; end %#ok<AGROW>
s = 0;
for e = 1:size(E,1)
    a=E(e,1); b=E(e,2); nx=E(e,3); ny=E(e,4);
    ua = U(3*a-2)*nx + U(3*a-1)*ny;
    ub = U(3*b-2)*nx + U(3*b-1)*ny;
    s = s + (h/6)*FE.rhoCp*( 2*T(a)*ua + T(a)*ub + T(b)*ua + 2*T(b)*ub );
end
end
