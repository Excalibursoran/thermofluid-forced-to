function FE = abSetupStokes(o)
% abSetupStokes  Mesh, element operators and boundary conditions for
%                Stokes flow with Brinkman friction.
%
%   FE = abSetupStokes(o)
%
%   o: nelx, nely, volfrac, penal(unused), and optionally ft, signedGrad,
%      caseName, rmin, mu, alphaMax, alphaMin, qBrink.
%
%   FORMULATION
%   -----------
%   Q1/Q1 elements (bilinear velocity and pressure) with Brezzi-Pitkainen
%   pressure stabilisation, three degrees of freedom per node ordered (u,v,p).
%   Find (u,p) such that for all (v,q)
%
%       mu (grad u, grad v) + (alpha u, v) - (p, div v)      = (f, v)
%       -(q, div u) - tau (grad q, grad p)                   = 0
%
%   giving the symmetric indefinite system  [K G; G' -C].
%
%   DENSITY CONVENTION — NOTE THE FLIP
%   ----------------------------------
%   rho = 1 is FLUID and rho = 0 is SOLID, the opposite of the structural and
%   thermal problems where rho = 1 is material.  The Brinkman friction uses the
%   Borrvall-Petersson interpolation
%
%       alpha(rho) = aMax + (aMin - aMax) * rho (1+q) / (rho + q)
%
%   so alpha is large (solid, flow blocked) at rho = 0 and small at rho = 1.
%   The volume constraint therefore bounds the FLUID fraction.
%
%   BOUNDARY CONDITIONS — THE TRAP
%   ------------------------------
%   Inlet velocity is PRESCRIBED, never a pressure drop.  Minimising dissipated
%   power under a fixed pressure difference is degenerate: blocking the channel
%   gives zero flow and hence zero dissipation, so the optimiser drives the
%   design to a wall.  Fixing the inflow removes that.  The outlet carries a
%   natural (zero-traction) condition and one pressure degree of freedom is
%   pinned to remove the constant null space.

if ~isfield(o,'ft')         || isempty(o.ft);         o.ft = 1;     end
if ~isfield(o,'signedGrad') || isempty(o.signedGrad); o.signedGrad = false; end
if ~isfield(o,'caseName')   || isempty(o.caseName);   o.caseName = 'diffuser'; end
if ~isfield(o,'mu')         || isempty(o.mu);         o.mu = 1.0;   end
if ~isfield(o,'alphaMax')   || isempty(o.alphaMax);   o.alphaMax = 2.5e4; end
if ~isfield(o,'alphaMin')   || isempty(o.alphaMin);   o.alphaMin = 2.5e-4; end
if ~isfield(o,'qBrink')     || isempty(o.qBrink);     o.qBrink = 0.1; end

nelx = o.nelx; nely = o.nely;
FE.nelx = nelx; FE.nely = nely; FE.NEL = nelx*nely;
FE.volfrac = o.volfrac;

% OC MOVE LIMIT.  o.move is honoured; it used to be hardcoded to 0.2 while
% silently accepting and discarding o.move, which would have produced results
% labelled with a move limit they were not run at.
%
% A WITHDRAWN DIAGNOSIS.  This block briefly carried a table showing the move
% limit was "too aggressive for fluids", because the fraction of decreasing
% iterations went 82/84/82/99% as move went 0.20/0.10/0.05/0.02 on the diffuser.
% That reading was wrong.  The same case at move = 0.02 scores 99% over 80
% iterations and 73% over 240 -- identical physics and step size, only a longer
% budget -- because the metric counted post-convergence chatter as failure.  The
% diffuser reaches within 0.1% of its final value at iteration 71, and all 64 of
% its "non-monotone" steps fall after that, with relative size 8.8e-7.  The move
% limit was never implicated; the guard was.  See loopHealth for what replaced it.
if isfield(o,'move') && ~isempty(o.move); FE.move = o.move; else; FE.move = 0.2; end
FE.ft = o.ft; FE.signedGrad = o.signedGrad;
FE.mu = o.mu; FE.alphaMax = o.alphaMax; FE.alphaMin = o.alphaMin; FE.qBrink = o.qBrink;
FE.physics = 'stokes';
if ~isfield(o,'rmin') || isempty(o.rmin); o.rmin = max(1.5, 0.03*nelx); end
FE.rmin = o.rmin;

FE.h = 1/max(nelx,nely);            % element size, square elements
[FE.Kvisc, FE.Kmass, FE.Kcoup, FE.Kstab] = elementOperators(FE.h, FE.mu);
% STABILISATION PARAMETER.  Kstab carries the Stokes value tau = h^2/(12 mu)
% baked in; Kstab0 is the same operator with tau = 1, so a design-dependent tau
% can multiply it element by element.
%
%   'const'     tau = h^2/(12 mu)                    (Stokes; the legacy value)
%   'brinkman'  tau_e = h^2/(12 mu + alpha_e h^2)    (Darcy-Stokes)
%
% P1 measured why this matters: with alpha_max = 1e6 the constant tau leaves the
% discrete velocity far from divergence free wherever the design is grey, and the
% heat balance -- whose error is exactly -int rhoCp T div(u) -- came out 55% off
% on a mixed design.  tau_e -> 1/alpha_e where the Brinkman term dominates.  tau
% then depends on the design, so d(tau)/d(gamma) enters the flow adjoint;
% physThermofluidSens carries that term and testFullChain checks it both ways.
[~, ~, ~, FE.Kstab0] = elementOperators(FE.h, FE.mu, 1);
if isfield(o,'stab') && ~isempty(o.stab)
    FE.stabMode = lower(o.stab);
else
    FE.stabMode = 'brinkman';
end
FE.tauConst = FE.h^2/(12*FE.mu);

% ---- node and dof numbering: 3 dof per node, ordered (u,v,p) ----
nny = nely + 1;  nnx = nelx + 1;
nodenrs = reshape(1:nnx*nny, nny, nnx);
edofVec = reshape(nodenrs(1:end-1,1:end-1), FE.NEL, 1);       % top-left node
nodeMat = repmat(edofVec,1,4) + repmat([0, nny, nny+1, 1], FE.NEL, 1);
FE.nodeMat = nodeMat;
FE.edofMat = zeros(FE.NEL, 12);
for a = 1:4
    FE.edofMat(:, 3*a-2) = 3*nodeMat(:,a) - 2;   % u
    FE.edofMat(:, 3*a-1) = 3*nodeMat(:,a) - 1;   % v
    FE.edofMat(:, 3*a  ) = 3*nodeMat(:,a);       % p
end
FE.iK = reshape(kron(FE.edofMat, ones(12,1))', 144*FE.NEL, 1);
FE.jK = reshape(kron(FE.edofMat, ones(1,12))', 144*FE.NEL, 1);
FE.ndof = 3*nnx*nny;

% ---- boundary conditions per case ----
nd = @(i,j) (i-1)*nny + j;                    % column i, row j (row 1 = top)
uD = zeros(FE.ndof,1); isD = false(FE.ndof,1);

% OPENING GEOMETRY.  Openings are given as a FRACTION of the edge and snapped to
% ELEMENT boundaries.  The previous version rounded a NODE count -- outLo =
% round(nny/3) -- and that made the physical opening a different size on every
% mesh.  Measured on the diffuser outlet, nominally the middle third:
%
%     nely  10 -> 30.0%   15 -> 40.0%   20 -> 35.0%   30 -> 36.7%   40 -> 32.5%
%
% a +-15% relative swing in outlet area.  Dissipation through a contraction
% depends strongly on that area, so successive meshes were solving DIFFERENT
% PHYSICAL PROBLEMS and the objective could not converge: J went
% 7.79 / 7.30 / 8.72 / 9.09 / 10.88, non-monotone, still moving 9% at the finest
% mesh.  That non-convergence was read at first as a stabilisation defect, and a
% Brinkman-aware tau_e was tried as the cure; it changed almost nothing (swing
% 56.8% -> 51.7%), which is what ruled the hypothesis out -- the full-fluid case
% has no meaningful Brinkman term and it failed too.  The fault was geometric.
%
% With fractions snapped to element boundaries the geometry is EXACT on every
% mesh whose nely divides the denominators (3 for diffuser/pipe_bend, 6 for
% double_pipe), and spanNodes warns when it cannot be represented exactly.
switch lower(o.caseName)
    case 'diffuser'
        inRows  = 1:nny;                                   % whole left edge
        outRows = spanNodes(1/3, 2/3, nely, '扩散器出口');  % middle third right
        FE.caseDesc = '扩散器：左边全高入口，右边中段 1/3 出口';
    case 'cooling'
        % Straight cooling channel: inlet and outlet are both the middle third,
        % so there is no sudden contraction.  The diffuser is deliberately NOT
        % used as the thermal benchmark: its re-entrant outlet corner makes the
        % dissipation converge at roughly half order (upstream, J was still 20%
        % from the extrapolated limit at 120x60), and a benchmark whose own
        % objective has not converged is a poor place to measure a surrogate.
        inRows  = spanNodes(1/3, 2/3, nely, '冷却通道入口');
        outRows = spanNodes(1/3, 2/3, nely, '冷却通道出口');
        FE.caseDesc = '冷却通道：左中段入口，右中段出口，无突缩';
    case 'pipe_bend'
        inRows  = spanNodes(0, 1/3, nely, '弯管入口');
        outRows = [];
        FE.caseDesc = '弯管：左上入口，底部右段出口';
    case 'double_pipe'
        inRows  = [spanNodes(1/6, 1/3, nely, '双管开口'), ...
                   spanNodes(2/3, 5/6, nely, '双管开口')];
        outRows = inRows;
        FE.caseDesc = '双管：左右各两个开口';
    case 'random'
        % Parameterised inlet/outlet for abGenCases.  Fractions here are drawn
        % at random so exact representation is impossible; snap quietly.
        if ~isfield(o,'prm'); error('abSetupStokes:noPrm','random 工况需要 o.prm'); end
        pr = o.prm;
        inRows  = clampInterior(spanNodes(pr.inCentre - pr.inHalf, ...
                                          pr.inCentre + pr.inHalf,  nely, ''), nny);
        outRows = clampInterior(spanNodes(pr.outCentre - pr.outHalf, ...
                                          pr.outCentre + pr.outHalf, nely, ''), nny);
        FE.caseDesc = sprintf('随机流道：入口 %.2f±%.2f，出口 %.2f±%.2f', ...
                              pr.inCentre, pr.inHalf, pr.outCentre, pr.outHalf);

    otherwise
        error('abSetupStokes:unknownCase','未知流动工况 "%s"', o.caseName);
end

% inlet: prescribed parabolic profile, normal component only
for j = inRows
    n = nd(1,j);
    s = profileCoord(j, inRows);
    isD(3*n-2) = true; uD(3*n-2) = 4*s*(1-s);      % u
    isD(3*n-1) = true; uD(3*n-1) = 0;              % v
end

% walls: no slip everywhere on the boundary that is neither inlet nor outlet
allB = [];
for j = 1:nny; allB(end+1) = nd(1,j); allB(end+1) = nd(nnx,j); end %#ok<AGROW>
for i = 1:nnx; allB(end+1) = nd(i,1); allB(end+1) = nd(i,nny); end %#ok<AGROW>
allB = unique(allB);

if strcmpi(o.caseName,'pipe_bend')
    outCols  = spanNodes(2/3, 1, nelx, '弯管出口');
    outNodes = arrayfun(@(i) nd(i,nny), outCols);
else
    outNodes = arrayfun(@(j) nd(nnx,j), outRows);
end
inNodes = arrayfun(@(j) nd(1,j), inRows);

for n = allB
    if ismember(n, inNodes) || ismember(n, outNodes); continue; end
    isD(3*n-2) = true; uD(3*n-2) = 0;
    isD(3*n-1) = true; uD(3*n-1) = 0;
end

% PRESSURE LEVEL.  An earlier version pinned one pressure dof here 'to remove
% the hydrostatic constant'.  That is only correct when velocity is prescribed
% on the WHOLE boundary, which makes the constant pressure a genuine null mode.
% Here the outlet is natural (do-nothing) and fixes the pressure level by
% itself, so the pin deleted a real equation instead.
%   Measured (diagOutletPin): without the pin the operator is NOT singular --
%   smallest singular values 2.5e-5 / 6.5e-5 / 6.5e-5, i.e. the same order, no
%   null mode -- and the solutions differ by 8.0e-3 (diffuser) and 2.7e-3
%   (double_pipe).  The pin was therefore over-constraining and is off by
%   default.  Set o.pinPressure = true only for a case where velocity really is
%   prescribed everywhere.
if isfield(o,'pinPressure') && o.pinPressure
    pinNode = outNodes(max(1,round(numel(outNodes)/2)));
    isD(3*pinNode) = true; uD(3*pinNode) = 0;
end

FE.isD = isD; FE.uD = uD;
FE.fixeddofs = find(isD)';
FE.freedofs  = find(~isD)';
FE.inNodes = inNodes; FE.outNodes = outNodes;
FE.caseName = o.caseName;

% ---- density filter ----
iH = ones(nelx*nely*(2*(ceil(FE.rmin)-1)+1)^2,1); jH = ones(size(iH));
sH = zeros(size(iH)); kk = 0;
for i1 = 1:nelx
  for j1 = 1:nely
    e1 = (i1-1)*nely+j1;
    for i2 = max(i1-(ceil(FE.rmin)-1),1):min(i1+(ceil(FE.rmin)-1),nelx)
      for j2 = max(j1-(ceil(FE.rmin)-1),1):min(j1+(ceil(FE.rmin)-1),nely)
        e2 = (i2-1)*nely+j2; kk = kk+1;
        iH(kk) = e1; jH(kk) = e2;
        sH(kk) = max(0, FE.rmin - sqrt((i1-i2)^2+(j1-j2)^2));
      end
    end
  end
end
FE.H = sparse(iH,jH,sH); FE.Hs = sum(FE.H,2);
end


%% ------------------------------------------------------------------------
function idx = spanNodes(f1, f2, ne, name)
% Node indices covering the fraction [f1, f2] of an edge with `ne` elements.
%
% The opening is snapped to ELEMENT boundaries, so its physical extent is
% f1..f2 exactly whenever f1*ne and f2*ne are integers -- independent of mesh.
% Element rows f1*ne+1 .. f2*ne are bounded by nodes f1*ne+1 .. f2*ne+1.
%
% Pass name = '' to snap silently (used by the random case, whose fractions are
% drawn at random and can never be exact).  For the named cases an inexact mesh
% is worth a warning: it means two meshes will solve slightly different
% problems, which silently invalidates any mesh-convergence claim.
f1 = max(0, min(1, f1));  f2 = max(0, min(1, f2));
a  = f1*ne;  b = f2*ne;
if ~isempty(name) && (abs(a-round(a)) > 1e-9 || abs(b-round(b)) > 1e-9)
    warning('abSetupStokes:inexactOpening', ...
        ['%s 的开口 [%.4f, %.4f] 无法在 %d 个单元上精确表示，已量化到最近的单元边界。' ...
         '不同网格将解略微不同的几何——做网格收敛研究请选能整除的网格。'], ...
        name, f1, f2, ne);
end
idx = (round(a)+1) : (round(b)+1);
if isempty(idx); idx = round(a)+1; end
end


%% ------------------------------------------------------------------------
function idx = clampInterior(idx, nny)
% keep an opening off the two corner nodes so the wall loop still owns them
idx = idx(idx >= 2 & idx <= nny-1);
if isempty(idx); idx = [2 3]; end
end


%% ------------------------------------------------------------------------
function s = profileCoord(j, rows)
% normalised 0..1 coordinate across an opening, for the parabolic profile
lo = min(rows); hi = max(rows);
if hi == lo; s = 0.5; else; s = (j - lo)/(hi - lo); end
end


%% ------------------------------------------------------------------------
function [Kv, Km, Kc, Ks] = elementOperators(h, mu, tauOverride)
% Element operators on a square of side h, by 2x2 Gauss quadrature.
%   Kv : viscous     mu (grad u, grad v)     -- the mu factor is included
%   Km : Brinkman    (u, v)                  -- multiplied by alpha_e later
%   Kc : coupling    -(p, div v) and -(q, div u), symmetric off-diagonal blocks
%   Ks : stabilise   -tau (grad q, grad p),  tau = h^2/(12 mu), or tauOverride
%
% Pass tauOverride = 1 to get the unit stabilisation operator, which a
% design-dependent tau multiplies element by element.
%
% All are 12x12 in the (u,v,p)-per-node ordering.

g  = 1/sqrt(3);
gp = [-g -g; g -g; g g; -g g];
if nargin >= 3 && ~isempty(tauOverride)
    tau = tauOverride;
else
    tau = h^2/(12*mu);
end

Kv = zeros(12); Km = zeros(12); Kc = zeros(12); Ks = zeros(12);

for q = 1:4
    xi = gp(q,1); eta = gp(q,2);
    % bilinear shape functions, nodes ordered (top-left, top-right,
    % bottom-right, bottom-left) to match nodeMat
    N  = 0.25*[(1-xi)*(1-eta); (1+xi)*(1-eta); (1+xi)*(1+eta); (1-xi)*(1+eta)];
    dNr = 0.25*[-(1-eta),  (1-eta),  (1+eta), -(1+eta);
                -(1-xi ), -(1+xi ),  (1+xi ),  (1-xi )];
    dN = dNr * (2/h);                 % dN/dx, dN/dy  (Jacobian = h/2)
    w  = (h/2)^2;                     % quadrature weight times |J|

    for a = 1:4
        for b = 1:4
            iu = 3*a-2; iv = 3*a-1; ip = 3*a;
            ju = 3*b-2; jv = 3*b-1; jp = 3*b;

            lap = (dN(1,a)*dN(1,b) + dN(2,a)*dN(2,b)) * w;
            Kv(iu,ju) = Kv(iu,ju) + mu*lap;
            Kv(iv,jv) = Kv(iv,jv) + mu*lap;

            m = N(a)*N(b)*w;
            Km(iu,ju) = Km(iu,ju) + m;
            Km(iv,jv) = Km(iv,jv) + m;

            % -(p, div v): row = velocity test, col = pressure trial
            Kc(iu,jp) = Kc(iu,jp) - dN(1,a)*N(b)*w;
            Kc(iv,jp) = Kc(iv,jp) - dN(2,a)*N(b)*w;
            % -(q, div u): symmetric counterpart
            Kc(ip,ju) = Kc(ip,ju) - N(a)*dN(1,b)*w;
            Kc(ip,jv) = Kc(ip,jv) - N(a)*dN(2,b)*w;

            Ks(ip,jp) = Ks(ip,jp) - tau*lap;
        end
    end
end
end
