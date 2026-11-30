function T = p3_report(varargin)
% p3_report  Collect P3: simple channels + the four full-order runs -> comparison
% table, figures, and results/P3/full_order.mat.
%
%   T = p3_report()
%
%   Comparison basis (registered): crisp re-analysis on 192x96 with an explicit
%   no-slip wall.  A design is "crisp-feasible" when g_V (crisp) and g_p (crisp,
%   192) are both <= 1e-3.
%
%   POST-HOC, LABELLED AS SUCH: "S2+" is the raised channel with r = 1 whose width
%   is bisected until its represented dp sits on the limit.  The registered S2
%   grid picked a member at the edge of the grid (r = 1, w = 0.9D), so a slightly
%   stronger simple design exists between the grid points.  It is reported to
%   show how much the grid spacing matters to the comparison; it does not replace
%   the registered S2.

p = inputParser;
p.addParameter('outDir', fullfile('results','P3'));
p.parse(varargin{:}); q = p.Results;
figDir = fullfile(q.outDir, 'figs');
if ~exist(figDir,'dir'); mkdir(figDir); end

o   = reference_case(96);
FE  = abSetupThermofluid(o);
FEf = abSetupThermofluid(reference_case(192));
Sm  = load(fullfile(q.outDir,'simple_channels.mat'));  S = Sm.S;

%% ---- post-hoc S2+: raised channel, r = 1, width on the dp limit ----
D = FE.nely*FE.h/3;
lo = 0.8;  hi = 0.9;                                 % g_p(0.8) > 0 > g_p(0.9) from the scan
for it = 1:12
    mid = 0.5*(lo + hi);
    E = evalDesign(simpleChannel(FE,'raised',struct('w',mid*D,'r',1)), FE, o);
    if E.g(2) > 0; lo = mid; else; hi = mid; end
end
xP = simpleChannel(FE,'raised',struct('w',hi*D,'r',1));
EP = evalDesign(xP, FE, o);
CP = crispReanalysis(EP.rho, FE, FEf, o);
S2p = struct('wf',hi,'J',EP.J,'V',EP.V,'dp',EP.dp,'g',EP.g,'grey',EP.grey,'x',xP,'crisp',CP);
fprintf('\nS2+（事后，非登记）：r = 1，w/D = %.4f（Δp 贴限）：J %.5f  g [%+.2e %+.2e] | 清晰192 J %.5f dp %.2f\n', ...
        hi, EP.J, EP.g, CP.fine.J, CP.fine.dp);

%% ---- rows of the table ----
rows = {};
add = @(name, kind, Jr, dpr, Vr, gr, grey, C, extra) ...
    struct('name',name,'kind',kind,'Jrep',Jr,'dprep',dpr,'Vrep',Vr,'grep',gr,'grey',grey, ...
           'Vc',C.V,'gVc',C.gV,'Jc96',C.coarse.J,'dpc96',C.coarse.dp,'Jc',C.fine.J,'dpc',C.fine.dp, ...
           'gpc',C.fine.gp,'TmaxC',C.fine.TmaxHeat,'heatC',C.fine.heat,'massC',C.fine.mass, ...
           'backC',C.fine.backflow,'PeC',C.fine.PeMax,'extra',extra);
rows{end+1} = add('S1 straight','simple',S.straight.J,S.straight.dp,S.straight.V,S.straight.g, ...
                  S.straight.grey,S.straight.crisp,struct());
rows{end+1} = add(sprintf('S2 raised w=%.1fD r=%.2g',S.raised.p.wf,S.raised.p.r),'simple', ...
                  S.raised.J,S.raised.dp,S.raised.V,S.raised.g,S.raised.grey,S.raised.crisp,struct());
rows{end+1} = add(sprintf('S3 branch wl=%.1fD wu=%.1fD r=%.2g (infeasible family)', ...
                  S.branch.p.wlf,S.branch.p.wuf,S.branch.p.r),'simple',S.branch.J,S.branch.dp, ...
                  S.branch.V,S.branch.g,S.branch.grey,S.branch.crisp,struct());
rows{end+1} = add(sprintf('S2+ raised w=%.3fD r=1 (post hoc)',hi),'simple-posthoc',EP.J,EP.dp,EP.V, ...
                  EP.g,EP.grey,CP,struct());
labels = {'I1','I2','I3','I4'};
startName = {'uniform 0.35','straight','raised (S2)','branch (S3)'};
runs = cell(1,4);
for i = 1:4
    f = fullfile(q.outDir, sprintf('run_%s.mat', labels{i}));
    if ~exist(f,'file'); fprintf('  缺少 %s，跳过\n', f); continue; end
    Rm = load(f);  R = Rm.R;  runs{i} = R;
    ex = struct('status',R.status,'kEnd',R.kEnd,'nSolveTotal',R.nSolveTotal, ...
                'polish',R.polish.nPol*R.polish.used,'kkt',R.final.kkt,'stepRms',R.final.stepRms, ...
                'c',R.final.c,'dualCap',R.nDualCap,'gates',R.gates,'G3',R.G3,'tRun',R.tRun);
    rows{end+1} = add(sprintf('TO from %s (%s)', labels{i}, startName{i}),'TO', R.finalEval.J, ...
                      R.finalEval.dp, R.finalEval.V, R.finalEval.g, R.finalEval.grey, R.crisp, ex); %#ok<AGROW>
end
T = [rows{:}];

%% ---- print ----
fprintf('\n########## P3 · 比较（清晰 192x96 为准） ##########\n');
fprintf('%-46s %8s %8s %7s %8s %8s %7s %9s %9s %6s %6s\n', '设计','J表示','J清晰', 'ΔJ', ...
        'dp表示','dp清晰','V清晰','g_V清晰','g_p清晰','Tmax','Pe');
for r = T
    fprintf('%-46s %8.4f %8.4f %+6.2f%% %8.1f %8.1f %7.4f %+9.2e %+9.2e %6.3f %6.3f%s\n', r.name, ...
            r.Jrep, r.Jc, 100*(r.Jrep - r.Jc)/r.Jc, r.dprep, r.dpc, r.Vc, r.gVc, r.gpc, r.TmaxC, r.PeC, ...
            tern(r.gVc <= 1e-3 && r.gpc <= 1e-3, '', '  清晰不可行'));
end
iTO = find(strcmp({T.kind},'TO'));
if ~isempty(iTO)
    fprintf('\n收敛与记账：\n');
    for i = iTO
        e = T(i).extra;
        fprintf(['  %-30s %-16s k=%4d  总求解 %4d（打磨 %d）  ε_KKT %.2e  rms 步长 %.1e  ' ...
                 'C1C2C3 %d%d%d  对偶封顶 %d  P1 门槛 %s  G3 %s  %.0f s\n'], T(i).name, e.status, ...
                e.kEnd, e.nSolveTotal, e.polish, e.kkt, e.stepRms, e.c, e.dualCap, ...
                tern(e.gates.pass,'PASS','FAIL'), tern(e.G3,'PASS','FAIL'), e.tRun);
        R = runs{str2double(T(i).name(10))};
        if ~isempty(R.crispVol)
            Cv = R.crispVol;
            okV = Cv.gV <= 1e-3 && Cv.fine.gp <= 1e-3;
            fprintf(['      登记的补救（保体积阈值 %.3f）：V %.4f g_V %+.2e | 192: J %.4f dp %.1f g_p %+.2e ' ...
                     '-> %s；0.5 阈值多出的流体单元 %d 个\n'], Cv.thr, Cv.V, Cv.gV, Cv.fine.J, Cv.fine.dp, ...
                    Cv.fine.gp, tern(okV,'PASS','FAIL'), round((R.crisp.V - Cv.V)*FE.nActive));
        end
    end
    feasSimple = find(strncmp({T.kind},'simple',6) & [T.gVc] <= 1e-3 & [T.gpc] <= 1e-3);
    feasTO = iTO([T(iTO).gVc] <= 1e-3 & [T(iTO).gpc] <= 1e-3);
    regSimple = feasSimple(strcmp({T(feasSimple).kind},'simple'));
    [JsBest, k1] = min([T(regSimple).Jc]);
    fprintf('\n最强登记简单流道（清晰可行）：%s，J清晰 %.4f\n', T(regSimple(k1)).name, JsBest);
    if ~isempty(feasTO)
        [JtBest, k2] = min([T(feasTO).Jc]);
        fprintf('最好的优化设计（清晰可行）：%s，J清晰 %.4f -> 相对最强登记简单流道 %+.1f%%\n', ...
                T(feasTO(k2)).name, JtBest, 100*(JtBest - JsBest)/JsBest);
        iP = find(strcmp({T.kind},'simple-posthoc'));
        if T(iP).gVc <= 1e-3 && T(iP).gpc <= 1e-3
            fprintf('                   相对事后 S2+（J清晰 %.4f）%+.1f%%\n', T(iP).Jc, ...
                    100*(JtBest - T(iP).Jc)/T(iP).Jc);
        end
        Jall = [T(iTO).Jc];
        fprintf('四个初始设计的终态清晰 J：%s（极差 %.1e）\n', strjoin(compose('%.5f', Jall), ' / '), ...
                (max(Jall) - min(Jall))/min(Jall));
        % are they the same design?  element-wise, crisp and represented
        have = find(~cellfun(@isempty, runs));
        fprintf('终态设计两两比较（清晰几何不同的单元数 | 表示密度最大差）：\n');
        for a = have
            for c = have(have > a)
                nb = nnz(runs{a}.crisp.b ~= runs{c}.crisp.b);
                dr = max(abs(runs{a}.rhoFinal(:) - runs{c}.rhoFinal(:)));
                fprintf('  %s-%s：%3d 个单元 | %.2e\n', labels{a}, labels{c}, nb, dr);
            end
        end
    end
end

%% ---- figures ----
figFields(T(strncmp({T.kind},'simple',6)), S, S2p, runs, FE, FEf, figDir, 'simple');
if ~isempty(iTO); figFields(T(iTO), S, S2p, runs, FE, FEf, figDir, 'TO'); end
if any(~cellfun(@isempty, runs)); figHist(runs, labels, startName, figDir); end

%% ---- aggregate ----
Tsave = T;
runsLite = runs;
for i = 1:numel(runsLite)
    if isempty(runsLite{i}); continue; end
    runsLite{i}.crisp.coarse = rmfield(runsLite{i}.crisp.coarse, {'T','U'});
    runsLite{i}.crisp.fine   = rmfield(runsLite{i}.crisp.fine, {'T','U'});
    if ~isempty(runsLite{i}.crispVol)
        runsLite{i}.crispVol.coarse = rmfield(runsLite{i}.crispVol.coarse, {'T','U'});
        runsLite{i}.crispVol.fine   = rmfield(runsLite{i}.crispVol.fine, {'T','U'});
    end
end
meta = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
              'basis', 'crisp no-slip re-analysis on 192x96 (2x2 subdivision of the thresholded 96x48 design)', ...
              'rule', 'docs/preregistration.md P3 (2026-09-19 09:37:23)', ...
              'posthoc', 'S2+ is post hoc and labelled; it does not replace the registered S2');
save(fullfile(q.outDir,'full_order.mat'), 'Tsave', 'runsLite', 'S2p', 'meta');
fprintf('\nsaved -> %s\n', fullfile(q.outDir,'full_order.mat'));
end

%% ------------------------------------------------------------------------
function figFields(rows, S, S2p, runs, FE, FEf, figDir, tag)
n = numel(rows);
f = figure('Visible','off','Color','w','Position',[50 50 1500 250*n+60]);
for i = 1:n
    r = rows(i);
    [rho, Cf] = pickFields(r, S, S2p, runs, FE);
    nny = FEf.nely + 1;  nnx = FEf.nelx + 1;
    sp = reshape(hypot(Cf.U(1:3:end), Cf.U(2:3:end)), nny, nnx);
    Tt = reshape(Cf.T, nny, nnx);
    ax = subplot(n, 3, 3*i-2);  imagesc(ax, 1 - rho);  axis(ax,'image','off');  colormap(ax, gray);
    caxis(ax, [0 1]);
    title(ax, sprintf('%s\nfluid (black), represented', r.name), 'FontWeight','normal','FontSize',9,'Interpreter','none');
    ax = subplot(n, 3, 3*i-1);  imagesc(ax, sp);  axis(ax,'image','off');  colormap(ax, parula);  colorbar(ax);
    title(ax, sprintf('|u|, crisp 192x96, \\Deltap = %.0f', r.dpc), 'FontWeight','normal','FontSize',9);
    ax = subplot(n, 3, 3*i);    imagesc(ax, Tt);  axis(ax,'image','off');  colormap(ax, hot);  colorbar(ax);
    title(ax, sprintf('T rise, crisp 192x96, J = %.3f', r.Jc), 'FontWeight','normal','FontSize',9);
end
fn = fullfile(figDir, sprintf('fields_%s.png', tag));
try; exportgraphics(f, fn, 'Resolution', 150); catch; print(f, fn, '-dpng', '-r150'); end
close(f);
fprintf('figure -> %s\n', fn);
end

function [rho, Cf] = pickFields(r, S, S2p, runs, FE)
if startsWith(r.name, 'S1');      m = S.straight;
elseif startsWith(r.name, 'S2+'); m = S2p;
elseif startsWith(r.name, 'S2');  m = S.raised;
elseif startsWith(r.name, 'S3');  m = S.branch;
else
    k = str2double(r.name(10));    % 'TO from Ik'
    R = runs{k};
    rho = R.rhoFinal;  Cf = R.crisp.fine;  return;
end
rho = abFilter(setPassive(m.x, FE), FE);        % the represented density, as for TO rows
Cf = m.crisp.fine;
end

function figHist(runs, labels, startName, figDir)
f = figure('Visible','off','Color','w','Position',[50 50 1500 900]);
names = {'objective J (represented)','violation max(0, g_V, g_p)','\epsilon_{KKT}','rms step'};
lines = [NaN 1e-3 1e-2 1e-3];
for p = 1:4
    ax = subplot(2,2,p); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    for i = 1:numel(runs)
        R = runs{i}; if isempty(R); continue; end
        H = R.hist;  k = (1:numel(H.J)).';
        switch p
            case 1; y = H.J;
            case 2; y = max(0, max(H.gV, H.gp)); y(y == 0) = NaN;
            case 3; y = H.kkt;
            case 4; y = H.stepRms;
        end
        plot(ax, k, y, 'LineWidth', 1.1, 'DisplayName', sprintf('%s (%s)', labels{i}, startName{i}));
    end
    if p > 1; set(ax,'YScale','log'); end
    if ~isnan(lines(p)); yline(ax, lines(p), 'k--', 'registered threshold', 'LabelHorizontalAlignment','left'); end
    xlabel(ax, 'true solves');  title(ax, names{p}, 'FontWeight','normal');
    if p == 1; legend(ax, 'Location','northeast'); end
end
fn = fullfile(figDir, 'history.png');
try; exportgraphics(f, fn, 'Resolution', 150); catch; print(f, fn, '-dpng', '-r150'); end
close(f);
fprintf('figure -> %s\n', fn);
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
