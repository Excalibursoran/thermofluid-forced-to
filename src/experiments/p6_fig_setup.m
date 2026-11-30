function p6_fig_setup(varargin)
% p6_fig_setup  P6 paper figure: the problem set-up, drawn from the SAME setup the
% solver uses (abSetupThermofluid), not from hand-typed coordinates -- so the
% figure cannot disagree with the model.
%
%   p6_fig_setup()     -> results/P6/fig_setup.png and .pdf

p = inputParser;
p.addParameter('outDir', fullfile('results','P6'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

o  = reference_case(96);
FE = abSetupThermofluid(o);
W = FE.nelx*FE.h;  Hh = FE.nely*FE.h;  D = Hh/3;
P = reshape(FE.passiveSolid, FE.nely, FE.nelx);   % heat block
B = reshape(FE.passiveFluid, FE.nely, FE.nelx);   % buffers
[r, c] = find(P);  hb = [min(c)-1, max(c), min(r)-1, max(r)]*FE.h;      % x0 x1 y0 y1 (y down)
[r, c] = find(B);  bufW = (max(c(c < FE.nelx/2)))*FE.h;
bufY = [min(r)-1, max(r)]*FE.h;

f = figure('Visible','off','Color','w','Position',[100 100 900 520]);
ax = axes(f); hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
Y = @(y) Hh - y;                                   % draw with y up
cDes = [0.93 0.95 0.97];  cHeat = [0.85 0.33 0.10];  cBuf = [0.30 0.60 0.90];
rectangle(ax,'Position',[0 0 W Hh],'FaceColor',cDes,'EdgeColor','k','LineWidth',1.2);
rectangle(ax,'Position',[hb(1) Y(hb(4)) hb(2)-hb(1) hb(4)-hb(3)],'FaceColor',cHeat,'EdgeColor','none');
rectangle(ax,'Position',[0 Y(bufY(2)) bufW bufY(2)-bufY(1)],'FaceColor',cBuf,'EdgeColor','none');
rectangle(ax,'Position',[W-bufW Y(bufY(2)) bufW bufY(2)-bufY(1)],'FaceColor',cBuf,'EdgeColor','none');
% inlet profile (parabolic, peak 1) and outlet
yy = linspace(bufY(1), bufY(2), 9);  s = (yy - bufY(1))/D;  u = 4*s.*(1-s);
for i = 2:numel(yy)-1
    quiver(ax, -0.12*u(i) - 0.02, Y(yy(i)), 0.12*u(i), 0, 0, 'Color', cBuf, 'LineWidth', 1.1, 'MaxHeadSize', 0.9);
end
for i = 2:numel(yy)-1
    quiver(ax, W + 0.02, Y(yy(i)), 0.12*u(i), 0, 0, 'Color', cBuf, 'LineWidth', 1.1, 'MaxHeadSize', 0.9);
end
% openings on the walls
plot(ax, [0 0], [Y(bufY(1)) Y(bufY(2))], 'Color', cBuf, 'LineWidth', 3);
plot(ax, [W W], [Y(bufY(1)) Y(bufY(2))], 'Color', cBuf, 'LineWidth', 3);
% labels
text(ax, (hb(1)+hb(2))/2, Y((hb(3)+hb(4))/2), 'heat source', 'Color', 'w', ...
     'HorizontalAlignment','center','FontSize',9,'FontWeight','bold');
text(ax, (hb(1)+hb(2))/2, Y(hb(4)) - 0.022, 'fixed solid, uniform volumetric heating, total power 1/3', ...
     'HorizontalAlignment','center','FontSize',8,'Color',cHeat);
text(ax, W/2, Y(0.33*Hh + 0.12), 'design region  \gamma \in [0,1]  (\gamma = 1 fluid)', ...
     'HorizontalAlignment','center','FontSize',10);
text(ax, -0.15, Y(Hh/2), {'inlet','u = 4s(1-s)','T = 0'}, 'HorizontalAlignment','right','FontSize',9);
text(ax, W + 0.17, Y(Hh/2), {'outlet','zero traction','\partial_n T = 0'}, 'HorizontalAlignment','left','FontSize',9);
text(ax, bufW + 0.012, Y(bufY(2)) + 0.012, 'fixed fluid buffers', 'HorizontalAlignment','left', ...
     'VerticalAlignment','top','FontSize',8,'Color',cBuf);
text(ax, W/2, -0.035, 'walls: no slip, adiabatic', 'HorizontalAlignment','center','FontSize',9);
% dimensions and the optimisation problem (MATLAB's TeX knows \leq, not \le)
text(ax, W/2, Hh + 0.035, sprintf('W = %.0f,  H = %.1f,  openings D = H/3,  heat block W/3 x H/8', W, Hh), ...
     'HorizontalAlignment','center','FontSize',9);
text(ax, W/2, -0.085, 'minimise  J = mean temperature rise over the heat block', ...
     'HorizontalAlignment','center','FontSize',9);
text(ax, W/2, -0.125, sprintf(['subject to  V_f / V_{max} - 1 \\leq 0  (V_{max} = %.2f of the design region),   ' ...
     '\\Deltap / \\Deltap_{max} - 1 \\leq 0  (\\Deltap_{max} = %.1f)'], o.volfrac, o.dpMax), ...
     'HorizontalAlignment','center','FontSize',9);
xlim(ax, [-0.42 W+0.42]);  ylim(ax, [-0.16 Hh+0.07]);
fn = fullfile(q.outDir, 'fig_setup');
try
    exportgraphics(f, [fn '.png'], 'Resolution', 200);
    exportgraphics(f, [fn '.pdf'], 'ContentType', 'vector');
catch
    print(f, [fn '.png'], '-dpng', '-r200');  print(f, [fn '.pdf'], '-dpdf');
end
close(f);
fprintf('figure -> %s.png / .pdf\n', fn);
end
