function FE = abSetupThermofluid(o)
% abSetupThermofluid  Mesh, boundary conditions, fixed regions and operators for
% the steady, constant-property, forced-convection cooling problem.
%
%   FE = abSetupThermofluid(o)
%
%   Builds on abSetupStokes (verified flow setup, fraction-based openings) and
%   adds the thermal side, the fixed (passive) regions and the functionals.
%
%   PHYSICS  (2D, steady, constant properties per phase, ONE-WAY coupling)
%       flow      -grad p + mu lap u - alpha(gamma) u = 0,   div u = 0
%       energy    rhoCp (u . grad T) - div( k(gamma) grad T ) = Q
%   gamma = 1 is FLUID, gamma = 0 is SOLID (the code calls it rho).  One-way:
%   u does not depend on T (no buoyancy, no temperature-dependent properties),
%   which is what makes the adjoint solvable in sequence.
%
%   HEAT SOURCE  (o.heatMode)
%     'volume'  (default, problem definition v1.0 section 3)
%        A uniform volumetric source Q in a FIXED SOLID block that the optimiser
%        cannot touch.  Total power P per unit depth is held fixed; Q = P/|Omega_h|.
%        Objective: area-mean temperature rise over the block,
%            J = (1/|Omega_h|) int_{Omega_h} T dOmega  =  cObj' * T,
%        with cObj built from int N_a dOmega = h^2/4 per element node, so the
%        discrete J is exactly the area mean of the bilinear T field.
%        The block being passive is what stops the optimiser from lowering the
%        temperature by deleting the material that makes the heat.
%     'wall'  (legacy, the Thermofluid project's definition)
%        A prescribed flux on part of the top wall; objective = node mean over
%        the heated wall.  Kept ONLY so the port can be regression-checked
%        against the frozen project's snapshot.
%
%   FIXED REGIONS.  FE.passiveSolid / FE.passiveFluid / FE.active (logical, one
%   entry per element, element e = (column-1)*nely + row, row 1 = top).  abFilter
%   overwrites the physical density there after filtering, and abFilterGrad
%   zeroes the gradient there, so a passive element never moves.  Fluid buffers
%   sit at the inlet and outlet so the optimiser cannot block an opening.
%
%   PRESSURE DROP.  dp = <p>_inlet - <p>_outlet, each a SECTION average.  Q1
%   pressure is linear along an edge, so trapezoidal weights are exact.  The
%   same vector FE.cp defines the value and its gradient.
%
%   TEMPERATURE IS A RISE: the inlet is held at T = 0.  All other boundaries are
%   adiabatic except the natural (outflow) outlet.
%
%   SUPG IS OFF BY DEFAULT.  The discrete adjoint does not include d(tau); with
%   SUPG on, a Taylor test gives slope 0.55 instead of 2.  Element Peclet is
%   monitored in every solve instead.

if ~isfield(o,'caseName') || isempty(o.caseName); o.caseName = 'cooling'; end
if ~isfield(o,'kFluid')   || isempty(o.kFluid);   o.kFluid   = 0.01;  end
if ~isfield(o,'kSolid')   || isempty(o.kSolid);   o.kSolid   = 0.03;  end
if ~isfield(o,'rhoCp')    || isempty(o.rhoCp);    o.rhoCp    = 1.00;  end
if ~isfield(o,'supg')     || isempty(o.supg);     o.supg     = false; end
% projection (tanh Heaviside) applied after the density filter; beta = 0 is off
if ~isfield(o,'beta')     || isempty(o.beta);     o.beta     = 0;     end
if ~isfield(o,'advForm')  || isempty(o.advForm);  o.advForm  = 'adv'; end
if ~isfield(o,'eta')      || isempty(o.eta);      o.eta      = 0.5;   end
if ~isfield(o,'heatMode') || isempty(o.heatMode); o.heatMode = 'volume'; end
% volume-mode geometry, as fractions: [xLeft xRight yTop yBottom], y measured
% DOWN from the top wall (row 1 = top), matching the element numbering
if ~isfield(o,'heatBox')  || isempty(o.heatBox);  o.heatBox  = [1/3 2/3 0 1/8]; end
if ~isfield(o,'heatPower')|| isempty(o.heatPower);o.heatPower= 1/3;   end
if ~isfield(o,'bufDepth') || isempty(o.bufDepth); o.bufDepth = 1/24;  end
% legacy wall mode
if ~isfield(o,'qWall')    || isempty(o.qWall);    o.qWall    = 1.00;  end
if ~isfield(o,'heatSpan') || isempty(o.heatSpan); o.heatSpan = [1/3 2/3]; end

FE = abSetupStokes(o);                      % flow side, verified upstream

% FLOW RATE (P5, option C).  The inlet profile is the only non-zero Dirichlet
% velocity (walls and the pressure pin are zero), so scaling uD scales the flow
% rate exactly; for Stokes flow U and dp then scale by the same factor while the
% thermal problem sees Pe x m.  Default 1 leaves every earlier result bit-identical.
if ~isfield(o,'flowScale') || isempty(o.flowScale); o.flowScale = 1; end
FE.flowScale = o.flowScale;
if o.flowScale ~= 1
    FE.uD = o.flowScale * FE.uD;
end

FE.kFluid = o.kFluid;  FE.kSolid = o.kSolid;
FE.rhoCp  = o.rhoCp;   FE.supg   = o.supg;
FE.beta   = o.beta;    FE.eta    = o.eta;
FE.advForm = lower(o.advForm);   % 'adv' = u.grad T（旧）, 'cons' = div(uT)（全局守恒）
FE.heatMode = lower(o.heatMode);

nelx = FE.nelx; nely = FE.nely; nny = nely + 1; nnx = nelx + 1;
FE.nnodes = nnx*nny;
FE.tdof   = FE.nodeMat;                     % [NEL x 4] one T dof per node
FE.iT = reshape(kron(FE.tdof, ones(4,1))', 16*FE.NEL, 1);
FE.jT = reshape(kron(FE.tdof, ones(1,4))', 16*FE.NEL, 1);

% ---- element operators ------------------------------------------------------
% Diffusion per unit conductivity (mesh-size independent in 2D).
FE.Kcond = 1/6 * [ 4 -1 -2 -1
                  -1  4 -1 -2
                  -2 -1  4 -1
                  -1 -2 -1  4 ];
% Gauss data, same node order and (xi,eta) frame as abSetupStokes: local 1..4 =
% top-left, top-right, bottom-right, bottom-left, eta increasing DOWNWARD.
g = 1/sqrt(3);
gp = [-g -g; g -g; g g; -g g];
FE.wq = (FE.h/2)^2 * ones(1,4);
FE.Nq  = zeros(4,4);
FE.dNq = zeros(2,4,4);
for q = 1:4
    xi = gp(q,1); eta = gp(q,2);
    FE.Nq(q,:) = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
    dNr = 0.25*[ -(1-eta),  (1-eta), (1+eta), -(1+eta)
                 -(1-xi),  -(1+xi),  (1+xi),   (1-xi) ];
    FE.dNq(:,:,q) = dNr * (2/FE.h);
end

nd  = @(i,j) (i-1)*nny + j;                 % node: column i, row j (1 = top)
el  = @(i,j) (i-1)*nely + j;                % element: column i, row j (1 = top)

% ---- thermal boundary conditions: inlet Dirichlet T = 0 ---------------------
FE.tFixed = FE.inNodes(:)';
FE.tD     = zeros(FE.nnodes, 1);
FE.tFree  = setdiff(1:FE.nnodes, FE.tFixed);

% ---- fixed regions -----------------------------------------------------------
FE.passiveSolid = false(FE.NEL,1);
FE.passiveFluid = false(FE.NEL,1);

switch FE.heatMode
    case 'volume'
        % heat source block, snapped to element boundaries
        ci = snap(o.heatBox(1:2), nelx, '热源块（x）');
        rj = snap(o.heatBox(3:4), nely, '热源块（y）');
        cols = (ci(1)+1):ci(2);  rows = (rj(1)+1):rj(2);
        assert(~isempty(cols) && ~isempty(rows), 'abSetupThermofluid:emptyHeat', '热源块为空');
        [CC, RR] = meshgrid(cols, rows);
        heatEl = arrayfun(el, CC(:), RR(:));
        FE.heatEl = heatEl(:);
        FE.passiveSolid(FE.heatEl) = true;
        FE.heatArea = numel(FE.heatEl) * FE.h^2;
        Qv = o.heatPower / FE.heatArea;             % uniform volumetric source
        FE.Qv = Qv;
        % consistent load and objective weights: int N_a dOmega = h^2/4 per node
        FE.Fheat = zeros(FE.nnodes,1);
        FE.cObj  = zeros(FE.nnodes,1);
        nodes4 = FE.tdof(FE.heatEl, :);
        for a = 1:4
            FE.Fheat = FE.Fheat + accumarray(nodes4(:,a), Qv*FE.h^2/4, [FE.nnodes 1]);
            FE.cObj  = FE.cObj  + accumarray(nodes4(:,a), (FE.h^2/4)/FE.heatArea, [FE.nnodes 1]);
        end
        FE.Qin = Qv * FE.heatArea;                  % = heatPower when the box is exact
        FE.objNodes = unique(nodes4(:));            % for reporting only

        % fluid buffers at the openings, across the opening rows
        nb = snap([0 o.bufDepth], nelx, '缓冲区深度');  nb = nb(2);
        inRowsEl  = elementRowsOf(FE.inNodes,  nny);
        outRowsEl = elementRowsOf(FE.outNodes, nny);
        for i = 1:nb
            FE.passiveFluid(arrayfun(@(j) el(i, j), inRowsEl))           = true;
            FE.passiveFluid(arrayfun(@(j) el(nelx-i+1, j), outRowsEl))   = true;
        end
        assert(~any(FE.passiveFluid & FE.passiveSolid), 'abSetupThermofluid:overlap', ...
               '热源块与缓冲区重叠');
        FE.bufCols = nb;
        FE.dpDef = 'section';

    case 'wall'
        a = o.heatSpan(1)*nelx;  b = o.heatSpan(2)*nelx;
        if abs(a-round(a)) > 1e-9 || abs(b-round(b)) > 1e-9
            warning('abSetupThermofluid:inexactHeater', '加热段无法精确表示，已量化到单元边界');
        end
        hCols = (round(a)+1) : (round(b)+1);
        FE.heatNodes = arrayfun(@(i) nd(i,1), hCols);
        FE.heatLen   = (numel(hCols)-1) * FE.h;
        FE.Fheat = zeros(FE.nnodes,1);
        for e = 1:numel(hCols)-1
            n1 = nd(hCols(e),1);  n2 = nd(hCols(e+1),1);
            FE.Fheat(n1) = FE.Fheat(n1) + o.qWall*FE.h/2;
            FE.Fheat(n2) = FE.Fheat(n2) + o.qWall*FE.h/2;
        end
        FE.Qin = o.qWall * FE.heatLen;
        FE.objNodes = FE.heatNodes;
        FE.cObj = zeros(FE.nnodes,1);
        FE.cObj(FE.objNodes) = 1/numel(FE.objNodes);  % legacy node mean
        FE.heatEl = [];  FE.bufCols = 0;
        FE.dpDef = 'nodemean';

    otherwise
        error('abSetupThermofluid:heatMode', '未知热源模式 %s', o.heatMode);
end
FE.active = ~(FE.passiveSolid | FE.passiveFluid);
FE.nActive = nnz(FE.active);

% ---- pressure-drop functional -----------------------------------------------
FE.cp = zeros(FE.ndof,1);
switch FE.dpDef
    case 'section'
        [wi, Li] = trapWeights(numel(FE.inNodes),  FE.h);
        [wo, Lo] = trapWeights(numel(FE.outNodes), FE.h);
        FE.cp(3*FE.inNodes)  =  wi / Li;
        FE.cp(3*FE.outNodes) = -wo / Lo;
    case 'nodemean'
        FE.cp(3*FE.inNodes)  =  1/numel(FE.inNodes);
        FE.cp(3*FE.outNodes) = -1/numel(FE.outNodes);
end

if strcmp(FE.heatMode,'volume')
    FE.thermoDesc = sprintf(['热：入口 T=0；体积热源块 x∈[%.3f,%.3f]、y∈[%.3f,%.3f]（自顶向下，%d 单元，' ...
        '固定固体）Q=%.4g，总功率 %.4g；进出口流体缓冲区各 %d 列；其余绝热；k_f=%.3g k_s=%.3g'], ...
        o.heatBox(1), o.heatBox(2), o.heatBox(3), o.heatBox(4), numel(FE.heatEl), ...
        FE.Qv, FE.Qin, FE.bufCols, o.kFluid, o.kSolid);
else
    FE.thermoDesc = sprintf('热（旧定义）：顶壁 [%.2f,%.2f] 热流 q=%.3g；k_f=%.3g k_s=%.3g', ...
        o.heatSpan(1), o.heatSpan(2), o.qWall, o.kFluid, o.kSolid);
end
end


%% ------------------------------------------------------------------------
function k = snap(f, ne, name)
% element-boundary indices for the fraction pair f on an edge of ne elements,
% with a warning when the geometry cannot be represented exactly -- two meshes
% would otherwise solve slightly different problems
a = f(1)*ne;  b = f(2)*ne;
if abs(a-round(a)) > 1e-9 || abs(b-round(b)) > 1e-9
    warning('abSetupThermofluid:inexact', ...
        '%s [%.4f, %.4f] 无法在 %d 个单元上精确表示，已量化——网格研究请选可整除的网格', ...
        name, f(1), f(2), ne);
end
k = [round(a) round(b)];
end

function r = elementRowsOf(nodes, nny)
% element rows lying between the (contiguous, same-column) opening nodes
j = sort(mod(nodes(:)-1, nny) + 1);
r = j(1):(j(end)-1);
end

function [w, L] = trapWeights(n, h)
% trapezoid weights for n equally spaced nodes; exact for a linear field
w = h*ones(n,1);  w([1 end]) = h/2;
if n == 1; w = 1; L = 1; return; end
L = (n-1)*h;
end
