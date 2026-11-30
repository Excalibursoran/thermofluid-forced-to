function P = p0_reference(varargin)
% p0_reference  P0: freeze-time checks of the problem definition, the straight-
% channel pressure-drop reference, and the non-dimensional groups.
%
%   P = p0_reference()
%   P = p0_reference('beta', 2)      % dpMax = beta * dp(straight channel)
%
%   1. GEOMETRY IS THE SAME PROBLEM ON EVERY MESH.  For nelx in {48,96,144,192}
%      the heat block, the buffers and the openings must be represented exactly
%      (no snapping warning), the total power must equal heatPower, the objective
%      weights must integrate to one, and the section-average weights of dp must
%      sum to +1 / -1.  These are the invariants that make a mesh study a mesh
%      study.
%
%   2. STRAIGHT-CHANNEL REFERENCE (v1.0, P0).  The simplest feasible design: fluid
%      in the band of the openings across the whole width.  Its pressure drop
%      sets the scale for the constraint: dpMax = beta * dp_straight, with beta
%      stated in advance (2).  It is evaluated with the design filter applied,
%      because that is the representation the optimiser works in; the sharp
%      unfiltered band is reported alongside.
%
%   3. NON-DIMENSIONAL GROUPS.  Pe on the opening and on the width, conductivity
%      ratio, and what Re the same Pe implies for a few coolants (Re = Pe/Pr).
%      The Stokes model assumes Re small; which coolants satisfy that is the
%      applicability statement the plan asks for.

p = inputParser;
p.addParameter('beta', 2);
p.addParameter('meshes', [96 144 192]);
p.addParameter('outDir', fullfile('results','P0'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

fprintf('\n########## P0 · 参考工况 ##########\n');

%% ---------- 1. geometry invariants on every mesh ----------
fprintf('\n=== 1. 各网格上几何是否是同一个问题 ===\n');
fprintf('%8s %8s %8s %10s %12s %12s %12s %10s\n', '网格','rmin','热源元','缓冲列', ...
        '总功率误差','Σ cObj - 1','Σ cp(入口)','告警');
P = struct();  P.geo = struct('nelx',{},'ok',{});
for nx = q.meshes
    lastwarn('');
    o = reference_case(nx);
    FE = abSetupThermofluid(o);
    [msg, ~] = lastwarn();
    eHeat = abs(FE.Qin - o.heatPower)/o.heatPower;
    eObj  = abs(sum(FE.cObj) - 1);
    sIn   = sum(FE.cp(FE.cp > 0));
    okHeat = numel(FE.heatEl) == (nx/3)*(nx/2/8);
    okBuf  = FE.bufCols == nx/24;
    ok = isempty(msg) && eHeat < 1e-13 && eObj < 1e-13 && abs(sIn-1) < 1e-13 && okHeat && okBuf;
    fprintf('%5dx%-3d %8.2f %8d %10d %12.1e %12.1e %12.6f %10s\n', nx, nx/2, o.rmin, ...
            numel(FE.heatEl), FE.bufCols, eHeat, eObj, sIn, tern(isempty(msg),'无','**有**'));
    P.geo(end+1) = struct('nelx',nx,'ok',ok);
end

%% ---------- 2. straight-channel reference ----------
fprintf('\n=== 2. 直通道参考（开口所在的中间三分之一带，贯穿全宽）===\n');
fprintf('%8s %12s %12s %12s %12s %12s %10s\n', '网格','dp(滤波)','dp(锐边)', ...
        'J(滤波)','V活跃','物理热收支','回流');
P.straight = struct('nelx',{},'dpF',{},'dpS',{},'J',{},'V',{},'D',{});
for nx = q.meshes
    FE = abSetupThermofluid(reference_case(nx));
    band = false(FE.nely, FE.nelx);
    band((FE.nely/3+1):(2*FE.nely/3), :) = true;
    x = setPassive(double(band(:)), FE);
    rhoF = abFilter(x, FE);                       % what the optimiser represents
    rhoS = reshape(x, FE.nely, FE.nelx);          % sharp band
    rhoS(FE.passiveSolid) = 0;  rhoS(FE.passiveFluid) = 1;
    [JF, ~, ~, DF] = physThermofluid(rhoF, FE);
    [~, ~, dpF] = physThermofluidSens(rhoF, FE);
    [~, ~, dpS] = physThermofluidSens(rhoS, FE);
    V = mean(rhoF(FE.active));
    fprintf('%5dx%-3d %12.3f %12.3f %12.5f %12.4f %+11.2e %10.2f\n', nx, nx/2, dpF, dpS, ...
            JF, V, DF.heatImbalancePhys, DF.backflowFrac);
    P.straight(end+1) = struct('nelx',nx,'dpF',dpF,'dpS',dpS,'J',JF,'V',V,'D',DF);
end
i96 = find([P.straight.nelx] == 96, 1);
dpRef = P.straight(i96).dpF;
P.dpRef = dpRef;  P.beta = q.beta;  P.dpMax = q.beta * dpRef;
fprintf('\n参考网格 96x48：直通道（滤波）dp = %.3f  ->  dpMax = %.1f × %.3f = %.3f\n', ...
        dpRef, q.beta, dpRef, P.dpMax);
fprintf('直通道活跃区流体分数 %.4f（上限 %.2f）：%s\n', P.straight(i96).V, ...
        reference_case().volfrac, tern(P.straight(i96).V <= reference_case().volfrac, ...
        '可行 —— 至少一套可行初始流道成立', '**超出体积上限**'));

%% ---------- 3. non-dimensional groups ----------
o = reference_case();
FE = abSetupThermofluid(o);
W = FE.nelx*FE.h;  Hh = FE.nely*FE.h;  D = Hh/3;     % width, height, opening
Um = 2/3;                                            % mean of the parabola, peak 1
alpha = o.kFluid/o.rhoCp;
P.PeD = Um*D/alpha;  P.PeW = Um*W/alpha;  P.kRatio = o.kSolid/o.kFluid;
P.Qflow = Um*D;
fprintf('\n=== 3. 无量纲数 ===\n');
fprintf('  区域 %.3g × %.3g，开口高 D = %.4g，入口平均速度 %.4g，单位厚度流量 %.4g\n', ...
        W, Hh, D, Um, P.Qflow);
fprintf('  Pe_D = U_m D / a_f = %.2f     Pe_W = U_m W / a_f = %.1f     k_s/k_f = %.1f\n', ...
        P.PeD, P.PeW, P.kRatio);
fprintf('  二维中单一通道的 Re = 单位厚度流量 / ν，与通道宽窄无关；分流后每支更小。\n');
cool = {'水 20°C', 7.0; '乙二醇水溶液 50%', 30; '介电冷却液', 60; '空气', 0.71};
fprintf('  同一 Pe_D 对应的 Re_D = Pe_D / Pr：\n');
P.Re = struct('fluid',{},'Pr',{},'Re',{});
for i = 1:size(cool,1)
    Re = P.PeD/cool{i,2};
    fprintf('     %-16s Pr = %5.2f   Re_D = %6.2f   %s\n', cool{i,1}, cool{i,2}, Re, ...
            tern(Re <= 1, 'Stokes 近似成立', tern(Re <= 5, '惯性开始可见，须单列说明', '**Stokes 不成立**')));
    P.Re(end+1) = struct('fluid',cool{i,1},'Pr',cool{i,2},'Re',Re);
end

save(fullfile(q.outDir,'p0_reference.mat'),'P','q');
fprintf('\nsaved -> %s\n\n', fullfile(q.outDir,'p0_reference.mat'));
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
