function R = run_minimal(varargin)
%RUN_MINIMAL Run the thermofluid topology-optimization model.
% Edit the USER SETTINGS section below, then run R = run_minimal.
% Example: R = run_minimal('maxIter', 400, 'verbose', 20)

%% USER SETTINGS — edit these values
% Mesh: nely = nelx/2; nelx must be >= 96 and divisible by 48.
nelx = 96;
rmin = [];                         % [] keeps the reference physical filter radius W/48

% Flow layout: cooling, diffuser, pipe_bend, double_pipe, or random.
% random parameterizes left/right openings; fractions are measured from the top.
% Keep each centre +/- half-width within [0,1]; boundary laws stay fixed.
caseName = 'cooling';
prm = struct('inCentre',0.50,'inHalf',1/6, ...
             'outCentre',0.50,'outHalf',1/6);
flowScale = 1.0;                   % multiplier on the prescribed inlet velocity

% Constant fluid/solid properties (rhoCp = density x specific heat).
mu = 1.0;
rhoCp = 1.0;
kFluid = 0.01;
kSolid = 0.03;
alphaMax = 1e6;
alphaMin = 1e-2;
qBrink = 0.1;

% Heat source: volume is the current baseline; wall is legacy regression mode.
% heatBox = [xLeft xRight yTop yBottom], as domain fractions; y is measured down.
heatMode = 'volume';
heatBox = [1/3 2/3 0 1/8];
heatPower = 1/3;
heatSpan = [1/3 2/3];             % used by legacy wall mode
qWall = 1.0;                      % used by legacy wall mode
bufDepth = 1/24;                  % fluid buffer depth as fraction of domain width

% Design and optimization settings.
volfrac = 0.35;
dpMax = [];                       % [] keeps reference limit; set for changed flow cases
move = 0.1;
penal = 3.0;
beta = 4;
eta = 0.5;
maxIter = 400;
verbose = 20;

%% Solver setup
projectRoot = fileparts(mfilename('fullpath'));
addpath(projectRoot);
init_project;

% Start from the frozen reference case and apply settings above.
o = reference_case(nelx);
if ~isempty(rmin); o.rmin = rmin; end
o.caseName = caseName;
o.flowScale = flowScale;
o.mu = mu;
o.rhoCp = rhoCp;
o.kFluid = kFluid;
o.kSolid = kSolid;
o.alphaMax = alphaMax;
o.alphaMin = alphaMin;
o.qBrink = qBrink;
o.heatMode = heatMode;
o.heatBox = heatBox;
o.heatPower = heatPower;
o.heatSpan = heatSpan;
o.qWall = qWall;
o.bufDepth = bufDepth;
o.volfrac = volfrac;
o.move = move;
o.penal = penal;
o.beta = beta;
o.eta = eta;
if strcmpi(caseName,'random'); o.prm = prm; end
if ~isempty(dpMax); o.dpMax = dpMax; end

p = inputParser;
p.addParameter('maxIter', maxIter, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1 && mod(x,1) == 0);
p.addParameter('verbose', verbose, @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0 && mod(x,1) == 0);
p.parse(varargin{:});
q = p.Results;

FE = abSetupThermofluid(o);
x0 = setPassive(o.volfrac * ones(FE.NEL,1), FE);
opt = struct('maxIter', q.maxIter, 'verbose', q.verbose, 'label', 'minimal');
R = fullOrderRun(x0, FE, o, opt);

fprintf('Status: %s | converged: %d | iterations: %d\n', R.status, R.converged, R.kEnd);
fprintf('J %.6f | dp %.6f | V %.6f | g [%.3e, %.3e]\n', ...
    R.final.J, R.final.dp, R.final.V, R.final.g(1), R.final.g(2));

fig = figure('Color','w','Name','Minimal thermofluid TO');
imagesc(1 - reshape(R.rho, FE.nely, FE.nelx));
axis image off; colormap(gray); caxis([0 1]);
title('Fluid (black), represented design');

outDir = fullfile(projectRoot, 'results', 'minimal');
if ~exist(outDir, 'dir'); mkdir(outDir); end
exportgraphics(fig, fullfile(outDir, 'design.png'), 'Resolution', 150);
save(fullfile(outDir, 'run_minimal.mat'), 'R', 'o', 'opt');
fprintf('Saved results to %s\n', outDir);
end
