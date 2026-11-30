function R = p1_verification(varargin)
% p1_verification  P1: is the state solve trustworthy on THIS problem?
%
%   R = p1_verification()
%
%   Criteria were registered in docs/preregistration.md before this ran.
%   Sections follow the v1.0 plan's P1 list:
%     A  straight channel: profile, dp against the analytic value, mass balance;
%        pure-conduction limit
%     B  heat balance from PHYSICAL boundary fluxes only (the v1.0 1% gate)
%     C  mesh study with the physical filter radius and openings held fixed
%     D  solid leakage and the choice of alpha_max against a no-slip reference
%     E  outlet backflow
%
%   The two test designs are defined in PHYSICAL coordinates, so every mesh gets
%   the same geometry: a straight band across the openings, and a channel whose
%   centreline is a sine of amplitude H/10.  Both are filtered before use, which
%   is the representation the optimiser works in.

p = inputParser;
p.addParameter('meshes', [96 144 192]);
p.addParameter('alphas', [2.5e4 2.5e5 2.5e6]);
p.addParameter('outDir', fullfile('results','P1'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
R = struct();

fprintf('\n########## P1 · 物理验证 ##########\n');

%% ================= A. straight channel and the conduction limit ==========
fprintf('\n=== A1. 直通道：速度剖面、压降、质量守恒（96x48）===\n');
o = reference_case(96);  FE = abSetupThermofluid(o);
W = FE.nelx*FE.h;  H = FE.nely*FE.h;  D = H/3;  Um = 2/3;
rhoS = design(FE,'straight',false);      % sharp
rhoF = design(FE,'straight',true);       % filtered
[~, ~, Ub, Db] = physThermofluid(rhoF, FE);
[~, ~, dpB] = physThermofluidSens(rhoF, FE);
[Jc, ~, Uc, Dc, dpC] = crispSolve(rhoS, FE);
dpPois = 12*o.mu*Um*W/D^2;

% velocity profile across the channel at mid-length
col = FE.nelx/2 + 1;  nny = FE.nely+1;
nodes = (col-1)*nny + (1:nny);
uB = Ub(3*nodes-2).';  uC = Uc(3*nodes-2).';   % rows, like yy
yy = ((1:nny)-1)*FE.h;                         % from the top
ctr = abs(yy - H/2) <= D/2 + 1e-12;
sPo = (yy(ctr) - (H/2 - D/2))/D;
uPo = 6*Um*sPo.*(1-sPo);                       % Poiseuille with mean Um (peak 1)
eC = max(abs(uC(ctr) - uPo))/max(uPo);
eB = max(abs(uB(ctr) - uPo))/max(uPo);
fprintf('  压降：Brinkman(滤波) %.2f | 无滑移(锐边) %.2f | 解析泊肃叶 %.2f\n', dpB, dpC, dpPois);
fprintf('  无滑移 vs 解析：相对差 %.2f%%（离散与出入口效应）\n', 100*abs(dpC-dpPois)/dpPois);
fprintf('  Brinkman vs 无滑移：相对差 %+.1f%%  <- Brinkman 壁面的"软度"\n', 100*(dpB-dpC)/dpC);
fprintf('  中段速度剖面 vs 泊肃叶：无滑移解 %.2f%% | Brinkman 解 %.2f%%\n', 100*eC, 100*eB);
mOK = abs(Db.massImbalance)/ (Um*D) < 1e-6;
fprintf('  质量不平衡（归一化到入口流量）%.2e   %s\n', abs(Db.massImbalance)/(Um*D), vd(mOK));
R.A1 = struct('dpB',dpB,'dpC',dpC,'dpPois',dpPois,'profErr',eC, ...
              'massRel',abs(Db.massImbalance)/(Um*D));

fprintf('\n=== A2. 纯导热极限（rhoCp = 0：无对流，热只能传回入口）===\n');
fprintf('%10s %14s %14s %12s\n','网格','J','入口导热/Qin','偏差');
R.A2 = struct('nelx',{},'J',{},'ratio',{});
for nx = q.meshes
    FEc = abSetupThermofluid(reference_case(nx));  FEc.rhoCp = 0;
    rc = design(FEc,'straight',true);
    [Jc0, ~, ~, Dc0] = physThermofluid(rc, FEc);
    ratio = Dc0.QcondInlet / Dc0.Qin;
    fprintf('%7dx%-3d %14.6f %14.10f %12.1e\n', nx, nx/2, Jc0, ratio, abs(ratio-1));
    R.A2(end+1) = struct('nelx',nx,'J',Jc0,'ratio',ratio);
end
okCond = all(abs([R.A2.ratio]-1) < 1e-10);
fprintf('  入口导热应等于全部热输入：%s\n', vd(okCond));

%% ================= B. heat balance from physical fluxes ==================
fprintf('\n=== B. 物理通量热收支（= −散度项/Qin），v1.0 门槛 1%% ===\n');
fprintf('%10s %14s %14s %14s\n','网格','直通道','弯通道','混合设计');
R.B = struct('nelx',{},'straight',{},'curved',{},'mixed',{});
for nx = q.meshes
    FEi = abSetupThermofluid(reference_case(nx));
    v = zeros(1,3);  kinds = {'straight','curved','mixed'};
    for k = 1:3
        [~,~,~,Di] = physThermofluid(design(FEi,kinds{k},true), FEi);
        v(k) = Di.heatImbalancePhys;
    end
    fprintf('%7dx%-3d %13.2f%% %13.2f%% %13.2f%%\n', nx, nx/2, 100*v(1), 100*v(2), 100*v(3));
    R.B(end+1) = struct('nelx',nx,'straight',v(1),'curved',v(2),'mixed',v(3));
end
i96 = find([R.B.nelx]==96,1);
okB = abs(R.B(i96).straight) <= 0.01 && abs(R.B(i96).curved) <= 0.01;
fprintf('  96x48 上两个近二值设计 ≤ 1%%：%s（混合设计只报告，不设门槛）\n', vd(okB));

%% ================= C. mesh study =========================================
fprintf('\n=== C. 网格研究（物理滤波半径与开口固定）===\n');
for kind = {'straight','curved'}
    fprintf('  --- %s ---\n', kind{1});
    fprintf('%10s %12s %12s %12s %12s %10s\n','网格','J','dp','热源块Tmax','全域Tmin','单元Pe');
    JJ = []; DD = []; TT = []; TN = [];
    for nx = q.meshes
        FEi = abSetupThermofluid(reference_case(nx));
        rr = design(FEi, kind{1}, true);
        [Ji,Ti,~,Di] = physThermofluid(rr, FEi);
        [~,~,dpi] = physThermofluidSens(rr, FEi);
        fprintf('%7dx%-3d %12.6f %12.3f %12.6f %+12.2e %10.3f\n', nx, nx/2, Ji, dpi, ...
                Di.TmaxHeat, min(Ti), Di.PeElemMax);
        JJ(end+1) = Ji; DD(end+1) = dpi; TT(end+1) = Di.TmaxHeat; TN(end+1) = min(Ti); %#ok<AGROW>
    end
    dJ = abs(JJ(end)-JJ(end-1))/JJ(end);  dD = abs(DD(end)-DD(end-1))/DD(end);
    dT = abs(TT(end)-TT(end-1))/TT(end);
    fprintf('  最细两档相对变化：J %.2f%%  dp %.2f%%   %s\n', 100*dJ, 100*dD, ...
            vd(dJ <= 0.02 && dD <= 0.02));
    % v1.0 P1 asks for the hot-spot mesh change separately (reported, no gate), and
    % for over/undershoot: T is the rise above the inlet, so min(T) < 0 would be an
    % undershoot below the inlet temperature (Galerkin without SUPG can do that
    % once the element Peclet number passes ~1).
    fprintf('  热点 Tmax：96→144 %.2f%%，最细两档 %.2f%%（只报告）| 全域 min(T) %s（< 0 即下冲）\n', ...
            100*abs(TT(2)-TT(1))/TT(2), 100*dT, strjoin(compose('%+.1e', TN), ' / '));
    R.C.(kind{1}) = struct('J',JJ,'dp',DD,'dJ',dJ,'ddp',dD,'TmaxHeat',TT,'dTmax',dT,'Tmin',TN);
end

%% ================= D. leakage and alpha_max ==============================
% Superseded by p1_alpha.  The comparison written here first (FILTERED Brinkman
% against SHARP no-slip) mixed the Brinkman wall with the design representation
% and was not even monotone in alpha_max; p1_alpha compares like with like and
% applies the registered rule.  Nothing is recomputed here so that the flawed
% table cannot be quoted by accident.
fprintf('\n=== D. 固体漏流与 α_max ===\n');
fprintf('  见 p1_alpha（同几何对比）与 p1_projection（灰带与投影）。\n');
fprintf('  本节原先的对比口径有缺陷（滤波解对锐边无滑移解），已作废，不再重算。\n');
%% ================= E. backflow ===========================================
fprintf('\n=== E. 出口回流（所有测试设计，96x48）===\n');
FE = abSetupThermofluid(reference_case(96));
for kind = {'straight','curved','mixed'}
    [~,~,~,Di] = physThermofluid(design(FE,kind{1},true), FE);
    fprintf('  %-10s 最小法向速度 %+.3e   回流节点占比 %.0f%%\n', ...
            kind{1}, Di.outletMinUn, 100*Di.backflowFrac);
    R.E.(kind{1}) = struct('minUn',Di.outletMinUn,'frac',Di.backflowFrac);
end

save(fullfile(q.outDir,'verification.mat'),'R','q');
fprintf('\nsaved -> %s\n\n', fullfile(q.outDir,'verification.mat'));
end


%% ------------------------------------------------------------------------
function rho = design(FE, kind, filt)
% test designs in PHYSICAL coordinates, so every mesh gets the same geometry
h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;              % Y measured DOWN from the top
switch kind
    case 'straight'
        x = double(abs(Y - Hh/2) <= Hh/6);
    case 'curved'
        yc = Hh/2 + (Hh/10)*sin(2*pi*X/W);
        x = double(abs(Y - yc) <= Hh/6);
    case 'mixed'
        x = min(0.98, max(0.02, 0.5 + 0.4*sin(3*pi*X/W).*cos(2*pi*Y/Hh)));
end
x = setPassive(x(:), FE);
if filt
    rho = abFilter(x, FE);                    % what the optimiser represents
else
    rho = reshape(x, FE.nely, FE.nelx);       % sharp, passive values already set
end
end

function s = vd(ok); if ok; s = 'PASS'; else; s = '**FAIL**'; end; end
