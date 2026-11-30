function R = p1_alpha(varargin)
% p1_alpha  P1.4 redone: how hard is the Brinkman wall, and what does the filter
% do on top of it?
%
%   R = p1_alpha()
%
%   WHAT WAS WRONG WITH THE FIRST ATTEMPT.  p1_verification section D compared a
%   FILTERED Brinkman solve against a SHARP no-slip solve.  Those are two
%   different geometries, so the difference mixed two effects, and the mixture
%   was not even monotone: raising alpha_max moved dp from -32% to +74% of the
%   reference, because in a filtered design the grey band at the channel edge
%   becomes almost solid when alpha_max is large, narrowing the channel.  That
%   says nothing about how well Brinkman imitates a wall.
%
%   The registered criterion (docs/preregistration.md, P1.4) is unchanged; the
%   COMPARISON is fixed to be like-for-like, and the two effects are separated:
%
%     Brinkman softness   dp(Brinkman, sharp)  vs  dp(no-slip, sharp)
%     filter narrowing    dp(Brinkman, filtered) vs dp(Brinkman, sharp)
%     what P3 will face   dp(Brinkman, filtered) vs dp(no-slip, thresholded)
%
%   Only the first one may choose alpha_max: it is the only one that isolates the
%   modelling parameter from the design representation.

p = inputParser;
p.addParameter('alphas', [2.5e4 1e5 2.5e5 1e6 2.5e6 1e7]);
p.addParameter('nelx', 96);
p.addParameter('outDir', fullfile('results','P1'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

fprintf('\n########## P1.4（重做）· Brinkman 壁面的软硬，与滤波灰带 ##########\n');
fprintf('同几何对比才能定 α_max：锐边 Brinkman vs 锐边无滑移\n');

R = struct('kind',{},'alpha',{},'dpBs',{},'dpCs',{},'dpBf',{},'dpCt',{}, ...
           'JBs',{},'JCs',{},'eDp',{},'eJ',{},'sr',{},'qa',{},'eFilt',{},'eP3',{});
for kind = {'straight','curved'}
    fprintf('\n=== %s ===\n', kind{1});
    fprintf('%9s %11s %11s %10s %10s %11s %11s %11s %11s\n', 'α_max', ...
            'dp 锐边B','dp 锐边无滑','Δp 误差','J 误差','固体/流体','固体对流', ...
            '滤波效应','P3 缺口');
    for al = q.alphas
        o = reference_case(q.nelx);  o.alphaMax = al;  o.alphaMin = al*1e-8;
        FE = abSetupThermofluid(o);
        rs = mkDesign(FE, kind{1}, false);        % sharp
        rf = mkDesign(FE, kind{1}, true);         % filtered
        rt = double(rf >= 0.5);                   % filtered, then thresholded
        rt(FE.passiveSolid) = 0;  rt(FE.passiveFluid) = 1;

        [JBs,~,~,DBs] = physThermofluid(rs, FE);
        [~,~,dpBs]    = physThermofluidSens(rs, FE);
        [~,~,dpBf]    = physThermofluidSens(rf, FE);
        [JCs,~,~,~,dpCs] = crispSolve(rs, FE);
        [~,~,~,~,dpCt]   = crispSolve(rt, FE);

        eDp = (dpBs-dpCs)/dpCs;   eJ = (JBs-JCs)/JCs;
        eFilt = (dpBf-dpBs)/dpBs; eP3 = (dpBf-dpCt)/dpCt;
        fprintf('%9.1e %11.2f %11.2f %9.1f%% %9.2f%% %11.2e %10.2f%% %10.1f%% %10.1f%%\n', ...
                al, dpBs, dpCs, 100*eDp, 100*eJ, DBs.speedRatioSolid, ...
                100*DBs.QadvSolidAbs, 100*eFilt, 100*eP3);
        R(end+1) = struct('kind',kind{1},'alpha',al,'dpBs',dpBs,'dpCs',dpCs, ...
                          'dpBf',dpBf,'dpCt',dpCt,'JBs',JBs,'JCs',JCs, ...
                          'eDp',eDp,'eJ',eJ,'sr',DBs.speedRatioSolid, ...
                          'qa',DBs.QadvSolidAbs,'eFilt',eFilt,'eP3',eP3); %#ok<AGROW>
    end
end

%% ---------- the registered rule, applied to the like-for-like columns ----
fprintf(['\n预登记规则（未改）：取满足 |Δp 误差| ≤ 5%%、|J 误差| ≤ 1%%、' ...
         '固体对流 ≤ 1%% 的最小 α_max，两个设计都要满足。\n']);
pick = NaN;
for al = q.alphas
    ii = [R.alpha] == al;
    if all(abs([R(ii).eDp]) <= 0.05) && all(abs([R(ii).eJ]) <= 0.01) && all([R(ii).qa] <= 0.01)
        pick = al;  break;
    end
end
if isnan(pick)
    fprintf('-> **没有候选满足**：α_max 不在 P1 冻结，P3 的复算以无滑移为准\n');
else
    fprintf('-> 选定 α_max = %.1e\n', pick);
    ii = [R.alpha] == pick;
    fprintf('   该值下：Δp 误差 %s，J 误差 %s，固体对流 %s\n', ...
            pct([R(ii).eDp]), pct([R(ii).eJ]), pct([R(ii).qa]));
    fprintf('   滤波灰带另使 Δp 变化 %s；P3 复算缺口 %s（这两项不由 α_max 决定）\n', ...
            pct([R(ii).eFilt]), pct([R(ii).eP3]));
end
R(1).pick = pick;   %#ok<STRNU>

save(fullfile(q.outDir,'alpha_choice.mat'),'R','q','pick');
fprintf('\nsaved -> %s\n\n', fullfile(q.outDir,'alpha_choice.mat'));
end


function rho = mkDesign(FE, kind, filt)
h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;
switch kind
    case 'straight'; x = double(abs(Y - Hh/2) <= Hh/6);
    case 'curved';   x = double(abs(Y - (Hh/2 + (Hh/10)*sin(2*pi*X/W))) <= Hh/6);
end
x = setPassive(x(:), FE);
if filt; rho = abFilter(x, FE); else; rho = reshape(x, FE.nely, FE.nelx); end
end

function s = pct(v)
s = strjoin(compose('%+.1f%%', 100*v(:).'), ' / ');
end
