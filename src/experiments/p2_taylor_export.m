function R = p2_taylor_export(varargin)
% p2_taylor_export  Save and plot the P2 Taylor checks (v1.0 P2 deliverables:
% results/P2/taylor_checks.mat and a Taylor figure).
%
%   R = p2_taylor_export()
%
%   The numbers are NOT recomputed here.  They are the ones testFullChain itself
%   computed and judged -- it returns them -- so the saved file and the figure
%   cannot disagree with the test that passed.

p = inputParser;
p.addParameter('outDir', fullfile('results','P2'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end

R = testFullChain();
assert(R.pass, 'p2_taylor_export:fail', 'testFullChain 未通过，不导出');

% slopes over the fitting range the test uses (first three steps)
n = 3;
for i = 1:numel(R.chain)
    c = R.chain{i};
    fit = @(r) polyfit(log(c.ts(1:n)), log(max(r(1:n),realmin)), 1);
    pJ = fit(c.rJ); pD = fit(c.rD); pV = fit(c.rV);
    R.chain{i}.slopeRaw = [pJ(1) pD(1) pV(1)];
    R.chain{i}.cdMin    = [min(c.cJ) min(c.cD) min(c.cV)];
end
meta = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
              'source', 'testFullChain (src/tests/testFullChain.m)', ...
              'fitRange', 'first three steps, t = 1e-2 .. 1e-3');
save(fullfile(q.outDir,'taylor_checks.mat'), 'R', 'meta');

% ---- figure: raw remainder |F(x+td) - F(x) - t<g,d>| against t ----
f = figure('Visible','off','Color','w','Position',[100 100 1200 380]);
names = {'Objective J','Pressure drop \Deltap','Fluid volume V'};
fields = {'rJ','rD','rV'};
mk = {'o','s','^'};  ls = {'-','--'};
for k = 1:3
    ax = subplot(1,3,k); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    set(ax,'XScale','log','YScale','log');
    hs = gobjects(0);  lab = {};
    for i = 1:numel(R.chain)
        c = R.chain{i};
        di = ceil(i/2);  dd = c.dir;
        h = loglog(ax, c.ts, c.(fields{k}), [mk{di} ls{dd}], 'LineWidth', 1.2, 'MarkerSize', 5);
        if k == 1
            hs(end+1) = h; %#ok<AGROW>
            lab{end+1} = sprintf('design %d, direction %d', di, dd); %#ok<AGROW>
        end
    end
    % slope-2 reference anchored at the largest step of the first series
    c1 = R.chain{1};  y0 = max(c1.(fields{k})(1), realmin);
    loglog(ax, c1.ts, y0*(c1.ts/c1.ts(1)).^2, 'k:', 'LineWidth', 1.5);
    text(ax, c1.ts(2), y0*(c1.ts(2)/c1.ts(1))^2, '  slope 2', 'FontSize', 9);
    xlabel(ax, 'step t');  ylabel(ax, 'raw Taylor remainder');
    title(ax, names{k}, 'FontWeight', 'normal');
    if k == 1; legend(ax, hs, lab, 'Location', 'southeast', 'FontSize', 7); end
end
sgtitle(f, sprintf(['Full-chain gradient check (x \\rightarrow filter \\rightarrow projection ' ...
                    '\\rightarrow passive \\rightarrow \\rho), 96\\times48; ' ...
                    'fit on t = 10^{-2}..10^{-3}; smaller steps show the round-off floor']), ...
        'FontSize', 10);
fn = fullfile(q.outDir, 'taylor.png');
try
    exportgraphics(f, fn, 'Resolution', 200);
catch
    print(f, fn, '-dpng', '-r200');
end
close(f);
fprintf('saved -> %s\n       -> %s\n', fullfile(q.outDir,'taylor_checks.mat'), fn);
end
