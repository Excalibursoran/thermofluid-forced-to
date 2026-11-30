function R = testFullChain()
% testFullChain  P2: the gradient the optimiser actually uses, end to end.
%
%   R = testFullChain()   also returns every residual it computed, so that
%   p2_taylor_export can save and plot exactly the numbers this test judged
%   (a second copy of the computation could drift from the one that is tested).
%
%   The chain is  x -> filter -> projection -> passive overwrite -> rho -> J, dp, V.
%   Perturbing rho directly would check dJ/drho and stop there; the optimiser works
%   in x, so what has to be right is dJ/dx through every one of those steps.
%
%   BOTH RESIDUAL FORMS, as the frozen project's correction C7 requires:
%       raw       |F(x+td) - F(x) - t<g,d>|        expected slope 2
%       relative  the same divided by |t<g,d>|     expected slope 1
%   plus a central-difference directional derivative, whose relative error gives
%   the v1.0 P2 criterion (<= 1e-3 somewhere in the usable step range).
%
%   THREE THINGS THIS PROJECT ADDED, each checked here and each checked TWO-SIDED,
%   because a test that only ever passes proves nothing about the term it covers:
%     1. passive regions      -- their physical density is exactly 0 or 1 whatever
%                                the neighbours do, and setPassive erases any move
%     2. d(tau)/d(gamma)      -- the Darcy-Stokes stabilisation is design dependent
%     3. the conservative advection coupling term in g_U
%   For 2 and 3 the term is dropped via a debug switch and the slope must DEGRADE.
%
%   Perturbations stay inside [0,1] so no clipping changes the function under test.

fprintf('\n=== testFullChain (P2 全链梯度) ===\n');
pass = true;
R = struct('chain',{{}},'passive',[],'twoSided',[],'pass',false);

designs = {'均匀','解析光滑','约束附近'};
for di = 1:numel(designs)
    fprintf('\n--- 设计：%s ---\n', designs{di});
    [FE, x0] = mkCase(designs{di});
    for dir = 1:2
        [okc, dat] = chainTest(FE, x0, dir);
        dat.design = designs{di};
        R.chain{end+1} = dat;
        pass = okc && pass;
    end
end

%% ---------- passive regions: exactly fixed, and unreachable by the optimiser ---
% NOTE ON WHAT IS **NOT** CLAIMED.  dJ/dx at a passive entry is NOT zero: x there
% still enters the filtered density of its active neighbours, so changing it would
% change J.  An earlier version of this test asserted that gradient was zero and
% failed, correctly.  What must hold is that the physical density of a passive
% element is exactly its fixed value whatever the neighbours do, and that
% setPassive returns any design to those values, so the optimiser can never move
% them.  The finite-difference checks above perturb ACTIVE entries only, which is
% exactly the map the optimiser uses.
fprintf('\n--- 被动区：物理密度精确固定，且优化器无法移动 ---\n');
[FE, x0] = mkCase('解析光滑');
rng(11,'twister');
xr = rand(FE.NEL,1);                                   % an arbitrary design
rhoR = abFilter(setPassive(xr, FE), FE);
okFix = all(rhoR(FE.passiveSolid) == 0) && all(rhoR(FE.passiveFluid) == 1);
xr2 = xr;  xr2(FE.passiveSolid) = 0.7;  xr2(FE.passiveFluid) = 0.2;
okIdem = isequal(setPassive(xr2, FE), setPassive(xr, FE));
rho0 = abFilter(x0, FE);
okGrey = ~any(rho0(FE.passiveSolid) ~= 0) && ~any(rho0(FE.passiveFluid) ~= 1);
fprintf('  任意设计下被动密度恰为 0/1：%s | setPassive 幂等且抹去改动：%s | 参考设计同样：%s\n', ...
        vd(okFix), vd(okIdem), vd(okGrey));
pass = pass && okFix && okIdem && okGrey;
R.passive = struct('fix',okFix,'idem',okIdem,'grey',okGrey);

%% ---------- two-sided: the two new gradient terms must matter ----------
fprintf('\n--- 新增梯度项：去掉后 Taylor 必须变差 ---\n');
[FE, x0] = mkCase('解析光滑');
sFull = taylorSlope(FE, x0, 3);
FEa = FE;  FEa.dbgNoDtau = true;            sNoTau  = taylorSlope(FEa, x0, 3);
FEb = FE;  FEb.dbgNoConsCoupling = true;    sNoCons = taylorSlope(FEb, x0, 3);
okTau  = sFull > 1.7 && sNoTau  < 1.4;
okCons = sFull > 1.7 && sNoCons < 1.4;
fprintf('  完整 %.2f | 去 d(tau) %.2f（须 < 1.4）%s | 去守恒耦合项 %.2f（须 < 1.4）%s\n', ...
        sFull, sNoTau, vd(okTau), sNoCons, vd(okCons));
pass = pass && okTau && okCons;
R.twoSided = struct('full',sFull,'noTau',sNoTau,'noCons',sNoCons);
R.pass = pass;

fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testFullChain:fail','全链梯度检验未通过'); end
end


%% ------------------------------------------------------------------------
function [ok, dat] = chainTest(FE, x0, dirSeed)
N = FE.NEL;
rng(100+dirSeed,'twister');
d = randn(N,1);  d(~FE.active) = 0;        % only active variables move
d = d/norm(d);
room = min([x0(FE.active)./max(-d(FE.active),eps); ...
            (1-x0(FE.active))./max(d(FE.active),eps)]);
if 1e-2 > 0.5*room; d = d * (0.5*room/1e-2); end

rho0 = abFilter(x0, FE);
[J0, gJr, dp0, gdr] = physThermofluidSens(rho0, FE);
gJx = abFilterGrad(gJr, FE, x0);
gdx = abFilterGrad(gdr, FE, x0);
gVr = ones(N,1)/FE.nActive;  gVr(~FE.active) = 0;
gVx = abFilterGrad(gVr, FE, x0);
V0  = mean(rho0(FE.active));
sJ = gJx.'*d;  sD = gdx.'*d;  sV = gVx.'*d;

% STEP RANGE.  J is only weakly sensitive to a random direction here (dJ ~ 1e-3
% against J ~ 7), so its quadratic remainder reaches the solver's round-off floor
% -- about 2e-12 absolute -- by t = 1e-4.  Fitting a slope through points sitting
% on that floor gave 1.02 and read as a wrong gradient; the fit needs steps where
% the remainder is still above the floor.  The two smallest steps are kept in the
% printout so the floor is visible rather than hidden.
ts = [1e-2 3e-3 1e-3 3e-4 1e-4];
n = numel(ts);
rJ = zeros(1,n); eJ = rJ; cJ = rJ;  rD = rJ; eD = rJ; cD = rJ;  rV = rJ; eV = rJ; cV = rJ;
for i = 1:n
    t = ts(i);
    xp = setPassive(x0 + t*d, FE);  xm = setPassive(x0 - t*d, FE);
    assert(all(xp>=0 & xp<=1 & xm>=0 & xm<=1), '扰动越界，会触发裁剪');
    rp = abFilter(xp, FE);  rm = abFilter(xm, FE);
    [Jp,~,dpp] = physThermofluidSens(rp, FE);
    [Jm,~,dpm] = physThermofluidSens(rm, FE);
    Vp = mean(rp(FE.active));  Vm = mean(rm(FE.active));
    rJ(i) = abs(Jp-J0-t*sJ);   eJ(i) = rJ(i)/max(abs(t*sJ),eps);  cJ(i) = abs((Jp-Jm)/(2*t)-sJ)/max(abs(sJ),eps);
    rD(i) = abs(dpp-dp0-t*sD); eD(i) = rD(i)/max(abs(t*sD),eps);  cD(i) = abs((dpp-dpm)/(2*t)-sD)/max(abs(sD),eps);
    rV(i) = abs(Vp-V0-t*sV);   eV(i) = rV(i)/max(abs(t*sV),eps);  cV(i) = abs((Vp-Vm)/(2*t)-sV)/max(abs(sV),eps);
end
ok = report(sprintf('方向 %d · J ', dirSeed), ts, rJ, eJ, cJ, sJ) & ...
     report(sprintf('方向 %d · dp', dirSeed), ts, rD, eD, cD, sD) & ...
     report(sprintf('方向 %d · V ', dirSeed), ts, rV, eV, cV, sV);
dat = struct('dir',dirSeed,'ts',ts,'sJ',sJ,'sD',sD,'sV',sV, ...
             'rJ',rJ,'eJ',eJ,'cJ',cJ,'rD',rD,'eD',eD,'cD',cD,'rV',rV,'eV',eV,'cV',cV);
end

function ok = report(name, ts, raw, rel, cd, slope)
n = 3;
pRaw = polyfit(log(ts(1:n)), log(max(raw(1:n),realmin)), 1);
pRel = polyfit(log(ts(1:n)), log(max(rel(1:n),realmin)), 1);
okRaw = pRaw(1) > 1.7 && pRaw(1) < 2.3;
okRel = pRel(1) > 0.8 && pRel(1) < 1.2;
okCd  = min(cd) < 1e-3;                 % v1.0 P2: relative error of the derivative
ok = okRaw && okRel && okCd;
fprintf('  %s 方向导数 %+.4e | 斜率 原始 %.2f 相对 %.2f | 中心差分最小 %.1e | %s\n', ...
        name, slope, pRaw(1), pRel(1), min(cd), vd(ok));
if ~ok
    fprintf('     原始余项 %s\n', strjoin(compose('%.2e', raw), ' '));
    fprintf('     相对余项 %s\n', strjoin(compose('%.2e', rel), ' '));
end
end

function s = taylorSlope(FE, x0, dirSeed)
% raw-residual slope for J alone, used by the two-sided term checks
N = FE.NEL;
rng(100+dirSeed,'twister');
d = randn(N,1);  d(~FE.active) = 0;  d = d/norm(d);
rho0 = abFilter(x0, FE);
[J0, gJr] = physThermofluidSens(rho0, FE);
sJ = abFilterGrad(gJr, FE, x0).'*d;
ts = [1e-2 3e-3 1e-3];
r = zeros(1,3);
for i = 1:3
    Jp = physThermofluidSens(abFilter(setPassive(x0 + ts(i)*d, FE), FE), FE);
    r(i) = abs(Jp - J0 - ts(i)*sJ);
end
p = polyfit(log(ts), log(max(r,realmin)), 1);
s = p(1);
end

function [FE, x0] = mkCase(kind)
o = reference_case(96);
FE = abSetupThermofluid(o);
N = FE.NEL;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)/FE.nelx;  Y = (Jj-0.5)/FE.nely;
switch kind
    case '均匀'
        x0 = 0.45*ones(N,1);
    case '解析光滑'
        s = 0.5 + 0.3*sin(3*pi*X).*cos(2*pi*Y);
        x0 = min(0.9, max(0.1, s(:)));
    case '约束附近'
        % filtered volume sitting essentially on the limit, where the optimiser
        % spends its time and where a gradient error matters most
        s = 0.2 + 0.5*(X < 0.5);
        x0 = min(0.9, max(0.1, s(:)));
        r = abFilter(setPassive(x0, FE), FE);
        x0 = x0 * (o.volfrac/mean(r(FE.active)));
        x0 = min(0.9, max(0.1, x0));
end
x0 = setPassive(x0, FE);
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = '**FAIL**'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
