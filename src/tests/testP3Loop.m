function testP3Loop()
% testP3Loop  The P3 layer on top of the P2-verified physics: evaluation,
% optimality measure, loop bookkeeping, polishing, crisp re-analysis, geometry.
%
%   The physics gradients were verified in P2.  What can still go wrong is in
%   the layer the optimiser sees: the active-only indexing, the normalisation of
%   the constraints by volfrac and dpMax, their order [g_V, g_p], the KKT
%   measure, and the bookkeeping of the loop.  Each is checked here against an
%   independent computation, and the KKT measure also two-sided (it must be zero
%   at a constructed KKT point and must NOT be zero when a condition is broken).

fprintf('\n=== testP3Loop ===\n');
pass = true;
o  = reference_case(96);
FE = abSetupThermofluid(o);
act = find(FE.active);

%% 1. evalDesign: values against an independent computation, gradients by FD
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)/FE.nelx;  Y = (Jj-0.5)/FE.nely;
s = 0.45 + 0.3*sin(3*pi*X).*cos(2*pi*Y);
x0 = setPassive(min(0.9, max(0.1, s(:))), FE);
E = evalDesign(x0, FE, o);
rho = abFilter(setPassive(x0, FE), FE);
[Jr, ~, dpr] = physThermofluidSens(rho, FE);
Vr = mean(rho(FE.active));
okVal = E.J == Jr && E.dp == dpr && E.V == Vr && ...
        E.g(1) == Vr/o.volfrac - 1 && E.g(2) == dpr/o.dpMax - 1;
fprintf('  evalDesign 数值与独立计算逐位相同，约束顺序 [g_V, g_p]：%s\n', vd(okVal));
pass = pass && okVal;

rng(7,'twister');
d = zeros(FE.NEL,1);  d(act) = randn(numel(act),1);  d = d/norm(d);
t = 1e-3;
Ep = evalDesign(x0 + t*d, FE, o);  Em = evalDesign(x0 - t*d, FE, o);
fdJ = (Ep.J - Em.J)/(2*t);            anJ = E.df0.'*d;
fdg = (Ep.g - Em.g)/(2*t);            ang = E.dg*d;
eJ = abs(fdJ - anJ)/abs(anJ);  eg = abs(fdg - ang)./abs(ang);
okFD = eJ < 1e-5 && all(eg < 1e-5);
fprintf('  中心差分（只动活跃分量）相对误差：J %.1e  g_V %.1e  g_p %.1e   %s\n', eJ, eg(1), eg(2), vd(okFD));
pass = pass && okFD;

%% 2. kktResidual: zero at a constructed KKT point, and two-sided
rng(3,'twister');
n = 6;  dg = randn(2, n);  lam = [0.7; 0.2];
xa = 0.5*ones(n,1);
df0 = -(dg.'*lam);
e0 = kktResidual(xa, df0, dg, lam, 1e-6);
xa2 = xa;  xa2(1) = 0;  df2 = df0;  df2(1) = df0(1) + 0.3;     % at lower bound, l > 0: allowed
e1 = kktResidual(xa2, df2, dg, lam, 1e-6);
df3 = df0;  df3(1) = df0(1) - 0.3;                              % same bound, l < 0: violation
e2 = kktResidual(xa2, df3, dg, lam, 1e-6);
e3 = kktResidual(xa, df0 + 0.1, dg, lam, 1e-6);                 % interior, not stationary
e4 = kktResidual(xa, 10*(df0 + 0.1), dg, 10*lam, 1e-6);        % scaling invariance
okK = e0 < 1e-14 && e1 < 1e-14 && e2 > 1e-3 && e3 > 1e-3 && abs(e4 - e3) < 1e-12;
fprintf('  KKT：构造的 KKT 点 %.1e | 下界且 l>0 %.1e | 下界且 l<0 %.2f | 内部非驻点 %.2f | 缩放不变 %s   %s\n', ...
        e0, e1, e2, e3, vd(abs(e4-e3) < 1e-12), vd(okK));
pass = pass && okK;

%% 3. fullOrderRun bookkeeping: 3 steps from the straight channel
xs = simpleChannel(FE, 'straight');
Rr = fullOrderRun(xs, FE, o, struct('maxIter',3,'verbose',0,'label','t'));
E1 = evalDesign(xs, FE, o);
okLoop = Rr.kEnd == 3 && numel(Rr.hist.J) == 3 && ~any(isnan(Rr.hist.kkt)) && ...
         Rr.hist.J(1) == E1.J && Rr.hist.gV(1) == E1.g(1) && Rr.hist.gp(1) == E1.g(2) && ...
         all(Rr.x(FE.passiveSolid) == 0) && all(Rr.x(FE.passiveFluid) == 1) && ...
         isequal(Rr.x, setPassive(Rr.x, FE)) && ~Rr.converged;
fprintf('  循环记账：3 步，首步值与独立求值相同，被动分量未动，未误报收敛：%s\n', vd(okLoop));
pass = pass && okLoop;

%% 4. polishToFeasible on a feasible design returns it after one solve
[xp, ~, out] = polishToFeasible(xs, [], FE, o, Rr.opt.mma, 5, 1e-3, 1);
okPol = out.ok && out.nPol == 1 && isequal(xp, setPassive(xs, FE)) && out.cV == E1.g(1);
fprintf('  打磨：可行设计一次求解即返回，数值来自本身求解：%s\n', vd(okPol));
pass = pass && okPol;

%% 5. crisp re-analysis: same geometry on both meshes, known values on the straight channel
FEf = abSetupThermofluid(reference_case(192));
C = crispReanalysis(E1.rho, FE, FEf, o);
okC = C.V == C.Vf && isequal(C.b(:), setPassive(xs, FE)) && ...
      abs(C.coarse.dp - 284.9627163) < 1e-4 && C.coarse.mass < 1e-6 && abs(C.fine.heat) < 1e-10;
fprintf(['  清晰复算：两网格体积相同 %s，阈值化恰为锐边直通道 %s，96 上 dp %.4f（P1：284.9627），' ...
         '192 上 dp %.3f、J %.5f：%s\n'], vd(C.V == C.Vf), vd(isequal(C.b(:), setPassive(xs, FE))), ...
        C.coarse.dp, C.fine.dp, C.fine.J, vd(okC));
pass = pass && okC;
Cv = crispReanalysis(E1.rho, FE, FEf, o, 'vol');
okCv = abs(Cv.V - E1.V) <= 1/FE.nActive;
fprintf('  保体积阈值：清晰体积 %.5f vs 表示体积 %.5f（差 ≤ 一个单元）：%s\n', Cv.V, E1.V, vd(okCv));
pass = pass && okCv;

%% 6. geometry of the reference families
P = reshape(FE.passiveSolid, FE.nely, FE.nelx);
rows = find(any(P, 2));  cols = find(any(P, 1));
okBlock = isequal(rows(:).', 1:FE.nely/8) && isequal(cols(:).', FE.nelx/3+1:2*FE.nelx/3);
D = FE.nely*FE.h/3;
xr = reshape(simpleChannel(FE, 'raised', struct('w',D,'r',1)), FE.nely, FE.nelx);
topRow = find(any(xr(:, FE.nelx/2+(-2:2)) > 0.5, 2), 1);
okTouch = topRow == FE.nely/8 + 1;
fprintf('  热源块位于顶部中央（行 1..%d，列 %d..%d）%s；r = 1 的抬升通道恰贴块底（首行 %d）%s\n', ...
        FE.nely/8, FE.nelx/3+1, 2*FE.nelx/3, vd(okBlock), topRow, vd(okTouch));
pass = pass && okBlock && okTouch;

fprintf('=== %s ===\n\n', tern(pass, 'ALL PASS', 'FAIL'));
if ~pass; error('testP3Loop:fail', 'P3 层检验未通过'); end
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = '**FAIL**'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
