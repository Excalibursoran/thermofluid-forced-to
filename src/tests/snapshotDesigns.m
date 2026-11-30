function [FE, designs, names] = snapshotDesigns(mode)
% snapshotDesigns  Fixed designs shared by the regression and equivalence tests.
%
%   [FE, designs, names] = snapshotDesigns('wall')     % legacy problem, 48x24
%   [FE, designs, names] = snapshotDesigns('volume')   % this project's problem
%
%   'wall' reproduces EXACTLY the setup and designs the frozen Thermofluid
%   project used to record results/regression/phys_snapshot_Thermofluid.mat, so
%   the port can be checked against it.  'volume' uses the same three design
%   shapes on this project's problem (volume source, passive block and buffers).
%   A uniform field, a seeded random field, and a smooth near-binary channel.

if nargin < 1; mode = 'wall'; end
o = struct('nelx',48,'nely',24,'volfrac',0.35,'penal',3.0,'rmin',1.5, ...
           'ft',2,'signedGrad',true,'caseName','cooling', ...
           'kFluid',0.01,'kSolid',0.03,'rhoCp',1.0,'qWall',1.0, ...
           'heatSpan',[1/3 2/3],'supg',false,'heatMode',mode);
% the legacy problem also used the Stokes stabilisation constant; the regression
% is against results recorded with it, so it must be requested explicitly
if strcmp(mode,'wall'); o.stab = 'const'; end
FE = abSetupThermofluid(o);
ny = FE.nely;  nx = FE.nelx;

rng(7,'twister');
[X, Y] = meshgrid(linspace(0,1,nx), linspace(0,1,ny));
chan = 0.5 + 0.5*tanh(12*(0.18 - abs(Y - 0.5 - 0.15*sin(2*pi*X))));

designs = { 0.35*ones(ny,nx), ...
            min(1, max(0, 0.35 + 0.2*(2*rand(ny,nx)-1))), ...
            min(1, max(1e-3, chan)) };
names   = {'uniform', 'random', 'channel'};

if strcmp(mode,'volume')
    % the physics only ever sees filtered-and-overwritten densities
    for i = 1:numel(designs)
        designs{i} = abFilter(setPassive(designs{i}(:), FE), FE);
    end
end
end
