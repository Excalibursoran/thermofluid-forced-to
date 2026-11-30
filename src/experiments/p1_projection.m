function R = p1_projection(varargin)
% p1_projection  P1.6: can the design representation express a channel whose
% pressure drop matches its own crisp geometry?
%
%   R = p1_projection()
%
%   With alpha_max = 1e6 (chosen in P1.4) the Brinkman solid imitates a wall to
%   within 1.4-2.4% in dp.  At that hardness the filter's grey band dominates the
%   error instead: the same channel, filtered, has dp about 50% above its
%   thresholded realisation.  This sweeps the projection sharpness beta and the
%   filter radius and applies the rule registered in docs/preregistration.md:
%
%     |dp(filtered+projected, Brinkman) - dp(thresholded, no-slip)| / ref <= 10%
%     |J error| <= 3%
%     smallest beta first, then the LARGER radius.
%
%   Both test designs must satisfy it.  If none does, that is reported as a
%   limitation of the definition -- the thresholds are not to be relaxed.

p = inputParser;
p.addParameter('betas', [0 4 8 16 32]);
p.addParameter('radii', [1/32 1/48]);       % as a fraction of the domain width
p.addParameter('nelx', 96);
p.addParameter('alphaMax', 1e6);
p.addParameter('outDir', fullfile('results','P1'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

fprintf('\n########## P1.6 · 设计表示：滤波灰带与投影 ##########\n');
fprintf('α_max = %.1e（P1.4 选定）；参照 = 阈值化后的显式无滑移解\n', q.alphaMax);
fprintf('%8s %7s %10s %12s %12s %10s %10s %9s\n', ...
        '半径','β','设计','dp(滤波投影)','dp(阈值无滑移)','dp 误差','J 误差','灰度');

R = struct('rfrac',{},'beta',{},'kind',{},'dpF',{},'dpC',{},'eDp',{},'eJ',{},'grey',{});
for rf = q.radii
    for b = q.betas
        for kind = {'straight','curved'}
            o = reference_case(q.nelx);
            o.alphaMax = q.alphaMax;  o.alphaMin = q.alphaMax*1e-8;
            o.rmin = rf*q.nelx;  o.beta = b;
            FE = abSetupThermofluid(o);
            x  = setPassive(sharpDesign(FE, kind{1}), FE);
            rhoF = abFilter(x, FE);
            rhoT = double(rhoF >= 0.5);
            rhoT(FE.passiveSolid) = 0;  rhoT(FE.passiveFluid) = 1;

            [JF,~,~,~]      = physThermofluid(rhoF, FE);
            [~,~,dpF]       = physThermofluidSens(rhoF, FE);
            [JC,~,~,~,dpC]  = crispSolve(rhoT, FE);
            eDp = (dpF-dpC)/dpC;  eJ = (JF-JC)/JC;
            grey = mean(min(rhoF(FE.active), 1-rhoF(FE.active)) > 0.05);
            fprintf('%8s %7g %10s %12.2f %12.2f %9.1f%% %9.2f%% %8.1f%%\n', ...
                    sprintf('W/%d',round(1/rf)), b, kind{1}, dpF, dpC, ...
                    100*eDp, 100*eJ, 100*grey);
            R(end+1) = struct('rfrac',rf,'beta',b,'kind',kind{1},'dpF',dpF, ...
                              'dpC',dpC,'eDp',eDp,'eJ',eJ,'grey',grey); %#ok<AGROW>
        end
    end
end

%% ---------- the registered rule ----------
fprintf('\n规则：|dp 误差| ≤ 10%% 且 |J 误差| ≤ 3%%（两个设计都满足）；先取最小 β，再取较大半径\n');
pick = [];
for b = q.betas
    for rf = sort(q.radii, 'descend')          % larger radius first
        ii = [R.beta]==b & [R.rfrac]==rf;
        if all(abs([R(ii).eDp]) <= 0.10) && all(abs([R(ii).eJ]) <= 0.03)
            pick = struct('beta',b,'rfrac',rf);  break;
        end
    end
    if ~isempty(pick); break; end
end
if isempty(pick)
    fprintf('-> **没有组合满足**：作为定义层面的限制报告，回到 α_max 重新权衡\n');
else
    ii = [R.beta]==pick.beta & [R.rfrac]==pick.rfrac;
    fprintf('-> 选定 β = %g，滤波半径 W/%d：dp 误差 %s，J 误差 %s，灰度 %s\n', ...
            pick.beta, round(1/pick.rfrac), pct([R(ii).eDp]), pct([R(ii).eJ]), ...
            pct([R(ii).grey]));
end
save(fullfile(q.outDir,'projection_choice.mat'),'R','q','pick');
fprintf('\nsaved -> %s\n\n', fullfile(q.outDir,'projection_choice.mat'));
end

function x = sharpDesign(FE, kind)
h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;
switch kind
    case 'straight'; x = double(abs(Y - Hh/2) <= Hh/6);
    case 'curved';   x = double(abs(Y - (Hh/2 + (Hh/10)*sin(2*pi*X/W))) <= Hh/6);
end
x = x(:);
end

function s = pct(v); s = strjoin(compose('%+.1f%%', 100*v(:).'), ' / '); end
