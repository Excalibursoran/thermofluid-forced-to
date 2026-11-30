function testNS()
% testNS  The Navier-Stokes additions of the S line (v1.6.0-ns), fast checks.
%
%   The registered verification V1-V10 runs in ns_s1_verify on the reference
%   mesh; this test only guards the code paths so a later edit cannot break them
%   silently.  48x24 snapshot designs (testFlowDp's), Re-like rho_f = 141.3.
%
%   1. nsQuad reproduces the thermal setup's Gauss data bit for bit.
%   2. physThermofluid with the flow state GIVEN equals the default path bit for
%      bit when the given state is the default path's own (the S-line hook must
%      not change the thermal solve).
%   3. rho_f = 0: nsSolve (LU, Newton) equals the Stokes solve (LDL) to 1e-12.
%   4. Jacobian: Taylor remainder slope 2; with the c(du, u) term dropped,
%      slope 1 (the check that can fail).
%   5. Chord (matrix from another design) and Newton reach the same pressure
%      drop to 1e-9, both converged; inertia changes dp (two-sided).

fprintf('\n=== testNS ===\n');
pass = true;
[FE, designs, names] = snapshotDesigns('volume');

%% 1. quadrature
[N, dN, w] = nsQuad(FE.h);
ok = isequal(N, FE.Nq) && isequal(dN, FE.dNq) && isequal(w, FE.wq);
fprintf('  1 nsQuad 与 abSetupThermofluid 的高斯数据逐位相同: %s\n', vd(ok));
pass = pass && ok;

for i = 1:numel(designs)
    rho = designs{i};
    %% 2. given flow state == default path
    [J0, T0, U0] = physThermofluid(rho, FE);
    [J1, T1, U1] = physThermofluid(rho, FE, U0);
    ok2 = isequal(J0,J1) && isequal(T0,T1) && isequal(U0,U1);
    %% 3. Re -> 0
    FE.rhoF = 0;
    [Un, Sn] = nsSolve(rho, FE);
    e3 = blockDiff(Un, U0);
    ok3 = Sn.converged && e3 <= 1e-12;
    fprintf('  %-8s 2 给定流场=默认路径: %s | 3 rho_f=0 与 Stokes 分块相对差 %.1e（%d 次迭代）: %s\n', ...
            names{i}, vd(ok2), e3, Sn.nIt, vd(ok3));
    pass = pass && ok2 && ok3;
end

%% 4. Jacobian Taylor test, both ways
rho = designs{3};  FE.rhoF = 141.3;
A = brinkmanAssembly(rho, FE);  A = (A+A')/2;
[~, ~, U] = physThermofluid(rho, FE);
fd = FE.freedofs(:);
rng(1, 'twister');
W = zeros(FE.ndof,1);  W(fd) = randn(numel(fd),1);
isP = false(FE.ndof,1);  isP(3:3:end) = true;
W(~isP) = W(~isP) * norm(U(~isP))/norm(W(~isP));
W(isP)  = W(isP)  * norm(U(isP)) /norm(W(isP));
for drop = [false true]
    FE.dbgNoConvA = drop;
    [c0, C] = nsConvection(U, FE);
    R0 = A*U + FE.rhoF*c0;  JW = A*W + FE.rhoF*(C*W);
    ep = 10.^-(1:3);  e = zeros(size(ep));
    for k = 1:numel(ep)
        Rk = A*(U+ep(k)*W) + FE.rhoF*nsConvection(U+ep(k)*W, FE);
        d = Rk - R0 - ep(k)*JW;  e(k) = norm(d(fd));
    end
    s = polyfit(log10(ep), log10(e), 1);  s = s(1);
    if ~drop
        ok4 = s >= 1.9 && s <= 2.1;
        fprintf('  4 雅可比 Taylor 余项斜率 %.3f（应 ≈ 2）: %s\n', s, vd(ok4));
    else
        ok4 = s >= 0.9 && s <= 1.1;
        fprintf('  4 去掉 c(du,u) 项后斜率 %.3f（应 ≈ 1，证明该项被检验到）: %s\n', s, vd(ok4));
    end
    pass = pass && ok4;
end
FE = rmfield(FE, 'dbgNoConvA');

%% 5. chord vs Newton, and inertia matters
[Ua, Sa] = nsSolve(designs{1}, FE, struct('init','stokes'));    %#ok<ASGLU>
[~, Sb] = nsSolve(designs{3}, FE, struct('init','stokes'));
[~, Sc] = nsSolve(designs{3}, FE, struct('init','given','U0',Ua,'mode','chord','M',Sa.M,'ensureAdj',true));
rel = abs(Sb.dp - Sc.dp)/abs(Sb.dp);
FE0 = FE;  FE0.rhoF = 0;
[~, S0] = nsSolve(designs{3}, FE0);
inert = abs(Sb.dp - S0.dp)/abs(S0.dp);
ok5 = Sb.converged && Sc.converged && rel <= 1e-9 && Sb.adjReady && Sc.adjReady && inert > 1e-6;
fprintf(['  5 弦（他设计的矩阵）与牛顿压降相对差 %.1e，弦 %d 次迭代 / %d 次分解 / 伴随补分解 %d；' ...
         '惯性使压降变化 %.2e: %s\n'], rel, Sc.nIt, Sc.nFact, Sc.adjExtra, inert, vd(ok5));
pass = pass && ok5;

fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testNS:fail','NS 检验未通过'); end
end

function e = blockDiff(Ua, Ub)
isP = false(numel(Ua),1);  isP(3:3:end) = true;
e = max(norm(Ua(~isP)-Ub(~isP))/norm(Ub(~isP)), norm(Ua(isP)-Ub(isP))/norm(Ub(isP)));
end
function s = vd(ok);  if ok; s = 'PASS'; else; s = 'FAIL'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
