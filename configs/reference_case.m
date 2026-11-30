function o = reference_case(nelx)
% reference_case  The frozen problem definition (docs/problem_definition.md).
%
%   o = reference_case()        % 96 x 48, the reference mesh
%   o = reference_case(nelx)    % nelx in {48, 96, 144, 192}; nely = nelx/2
%
%   Every experiment in this project starts from this function.  Change a value
%   here only with a CHANGELOG entry that says why, because every stored result
%   was produced under it.  configs/reference_case.mat holds the same values
%   together with the source hashes they were frozen with.
%
%   WHY THESE MESHES.  The inlet and outlet are the middle third of the side walls
%   (nely divisible by 3), the heat block is the top eighth of the height (by 8),
%   and the buffers are 1/24 of the width (nelx by 24).  Only meshes satisfying all
%   three represent the SAME geometry; any other would solve a slightly different
%   problem, which is the mistake that once made five meshes solve five problems.
%
%   FILTER RADIUS IS PHYSICAL.  rmin = nelx/48 elements, i.e. a radius of 1/48 of
%   the domain width on every mesh.  P1.6 chose it together with the projection;
%   at 48x24 that would be 1 element (no filtering at all), so the mesh study runs
%   72 / 96 / 144 / 192 (rmin 1.5 / 2 / 3 / 4).  The frozen project kept rmin fixed
%   in ELEMENT units, so its four meshes were four different problems.
%
%   PROJECTION.  tanh Heaviside, beta = 4, eta = 0.5, applied after the filter.
%   Without it the filtered channel's pressure drop sits ~50% above its own crisp
%   geometry at this alpha_max (P1.6), and P3's "the crisp design still satisfies
%   the constraints" could not be reached.

if nargin < 1 || isempty(nelx); nelx = 96; end
% nelx/24 : buffers.  nely = nelx/2 must take /3 (openings) and /8 (heat block),
% so nelx must be divisible by 48.  72x36 fails on the heat block (36/8 = 4.5) --
% it was tried, produced a snapping warning, and is excluded here rather than by
% a warning nobody reads.
assert(mod(nelx,48) == 0, 'reference_case:mesh', ...
       'nelx 须为 48 的倍数：开口 1/3、热源 1/8、缓冲区 1/24 才能在两个方向上精确表示');
nely = nelx/2;
assert(nelx/48 >= 1.5 - 1e-12, 'reference_case:rmin', ...
       'nelx = %d 时 rmin = %.2f < 1.5，滤波退化为恒等；网格档位从 96 起', nelx, nelx/48);

o = struct();
o.nelx = nelx;  o.nely = nely;
o.caseName = 'cooling';          % inlet / outlet: middle third of left / right walls
o.heatMode = 'volume';
o.heatBox  = [1/3 2/3 0 1/8];    % top-centre block: x in [1/3,2/3] W, top 1/8 of H
o.heatPower = 1/3;               % total power per unit depth (= the legacy q*L)
o.bufDepth = 1/24;               % fluid buffers at inlet and outlet, 1/24 of W deep

% phases (non-dimensional; see problem_definition.md for the physical reading)
o.mu = 1.0;  o.rhoCp = 1.0;
o.kFluid = 0.01;  o.kSolid = 0.03;          % k_s/k_f = 3
o.alphaMax = 1e6;  o.alphaMin = 1e-2;  o.qBrink = 0.1;   % alphaMax chosen in P1.4 (registered rule)

% design parametrisation
o.ft = 2;  o.rmin = nelx/48;  o.signedGrad = true;  o.penal = 3.0;
o.beta = 4;  o.eta = 0.5;      % tanh projection, chosen in P1.6 (registered rule)
o.volfrac = 0.35;                % max FLUID fraction of the ACTIVE design region
o.supg = false;                  % adjoint lacks d(tau); element Pe is monitored
o.stab = 'brinkman';             % tau_e = h^2/(12 mu + alpha_e h^2)  (P1.2)
o.advForm = 'cons';              % div(uT): global energy balance closes exactly (P1.2)

% constraints and optimiser (P3 uses these; dpMax is fixed in P0.5 from the
% straight-channel reference and must not be empty when an optimisation runs)
o.dpMax = 2*308.9026813;        % = 617.8053626 = 2 x dp(straight channel as represented,
                                 % 96x48, frozen numerics; results/P0/p0_reference.mat).
                                 % Typed as 617.806 until 2026-09-19 (rounding slip).
o.move = 0.1;
o.cPen = [1e3; 1e3];             % EQUAL pricing; the unequal R1 pricing flipped
                                 % sign between cells (correction C23)
o.tol = 1e-4;                    % feasibility; P3's v1.0 gate is 1e-3
end
