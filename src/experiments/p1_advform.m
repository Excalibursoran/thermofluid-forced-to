function R = p1_advform(varargin)
% p1_advform  Advective vs conservative advection: does the energy balance close,
% and does the SOLUTION change?
%
%   R = p1_advform()
%
%   Registered in docs/preregistration.md before running:
%     A1  conservative form closes the physical balance to machine precision on
%         EVERY design and mesh (<= 1e-10)
%     A2  near-binary designs: J changes by <= 2% (the solution is the same
%         problem, only the bookkeeping differed)
%     A3  the grey design: J changes by > 2% (otherwise the -27.6% imbalance was
%         only bookkeeping and never entered the solution)
%
%   A3 is the interesting one either way.  If J barely moves on the grey design,
%   the divergence error was a diagnostic artefact; if it moves a lot, the
%   advective form was solving a measurably different energy equation there.

p = inputParser;
p.addParameter('meshes', [96 144 192]);
p.addParameter('outDir', fullfile('results','P1'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

fprintf('\n########## P1.2 后备 · 对流形式：u·∇T vs ∇·(uT) ##########\n');
fprintf('%8s %10s %13s %13s %12s %12s %10s\n', '网格','设计','热收支(adv)', ...
        '热收支(cons)','J(adv)','J(cons)','J 变化');
R = struct('nelx',{},'kind',{},'imbA',{},'imbC',{},'JA',{},'JC',{},'dJ',{});
for nx = q.meshes
    for kind = {'straight','curved','mixed'}
        oA = reference_case(nx);  oA.advForm = 'adv';
        oC = reference_case(nx);  oC.advForm = 'cons';
        FEA = abSetupThermofluid(oA);  FEC = abSetupThermofluid(oC);
        rr = mkDesign(FEA, kind{1});
        [JA,~,~,DA] = physThermofluid(rr, FEA);
        [JC,~,~,DC] = physThermofluid(rr, FEC);
        dJ = (JC-JA)/JA;
        fprintf('%5dx%-3d %10s %12.2e %12.2e %12.6f %12.6f %9.2f%%\n', nx, nx/2, ...
                kind{1}, DA.heatImbalancePhys, DC.heatImbalancePhys, JA, JC, 100*dJ);
        R(end+1) = struct('nelx',nx,'kind',kind{1},'imbA',DA.heatImbalancePhys, ...
                          'imbC',DC.heatImbalancePhys,'JA',JA,'JC',JC,'dJ',dJ); %#ok<AGROW>
    end
end

fprintf('\n预登记判定：\n');
a1 = all(abs([R.imbC]) <= 1e-10);
nb = ~strcmp({R.kind},'mixed');
a2 = all(abs([R(nb).dJ]) <= 0.02);
a3 = all(abs([R(~nb).dJ]) > 0.02);
fprintf('  A1 守恒形式在所有设计与网格上闭合到 1e-10：%s（最大 %.1e）\n', ...
        tf(a1), max(abs([R.imbC])));
fprintf('  A2 近二值设计 J 变化 ≤ 2%%：%s（最大 %.2f%%）\n', tf(a2), 100*max(abs([R(nb).dJ])));
fprintf('  A3 灰设计 J 变化 > 2%%：%s（实际 %s）\n', tf(a3), ...
        strjoin(compose('%.2f%%', 100*[R(~nb).dJ]), ' / '));
if ~a3
    fprintf(['  -> 灰设计上 J 几乎不变，说明 −27.6%% 主要是核算口径，未进入解；\n' ...
             '     守恒形式仍值得采用（它让收支成为可用的验收量），但不应宣称它"修正了解"。\n']);
end
save(fullfile(q.outDir,'advform.mat'),'R','q');
fprintf('\nsaved -> %s\n\n', fullfile(q.outDir,'advform.mat'));
end

function rho = mkDesign(FE, kind)
h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;
switch kind
    case 'straight'; x = double(abs(Y - Hh/2) <= Hh/6);
    case 'curved';   x = double(abs(Y - (Hh/2 + (Hh/10)*sin(2*pi*X/W))) <= Hh/6);
    case 'mixed';    x = min(0.98, max(0.02, 0.5 + 0.4*sin(3*pi*X/W).*cos(2*pi*Y/Hh)));
end
rho = abFilter(setPassive(x(:), FE), FE);
end

function s = tf(b); if b; s = 'PASS'; else; s = '**FAIL**'; end; end
