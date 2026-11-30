function C = crispReanalysis(rho, FE, FEf, o, thr)
% crispReanalysis  Threshold a design and re-solve it with an EXPLICIT no-slip
% wall, on its own mesh and on a mesh refined 2x2 (same geometry).
%
%   C = crispReanalysis(rho, FE, FEf, o)          % threshold 0.5 (registered primary)
%   C = crispReanalysis(rho, FE, FEf, o, thr)     % any threshold
%   C = crispReanalysis(rho, FE, FEf, o, 'vol')   % volume-preserving threshold
%
%   rho  projected physical density on FE's mesh (what the optimiser saw)
%   FEf  the same problem on a mesh with twice the elements in each direction
%
%   Each coarse element becomes 2x2 fine elements, so the fine re-analysis sees
%   exactly the same staircase geometry: the difference between the two crisp
%   solves is discretisation error alone, and the difference between the
%   representation and the coarse crisp solve is representation error alone.
%
%   'vol' is the fallback registered for P3: if the 0.5 threshold violates the
%   volume limit, the threshold is lowered/raised until the crisp fluid fraction
%   equals the represented one (ties broken by element order), and BOTH results
%   are reported with 0.5 as the primary.

rho = reshape(rho, FE.nely, FE.nelx);
ra = rho(FE.active);
if nargin < 5 || isempty(thr); thr = 0.5; end
if ischar(thr) && strcmp(thr, 'vol')
    nF = round(mean(ra) * FE.nActive);           % fluid elements to keep
    s = sort(ra, 'descend');
    thrVal = s(max(nF,1));
    mode = 'volume-preserving';
else
    thrVal = thr;
    mode = sprintf('threshold %.3g', thr);
end

b = double(rho >= thrVal);
b(FE.passiveSolid) = 0;  b(FE.passiveFluid) = 1;
if strcmp(mode, 'volume-preserving')
    % exact count: resolve ties at the threshold value by element order
    act = find(FE.active);
    [~, ord] = sort(ra, 'descend');
    ba = zeros(numel(act), 1);  ba(ord(1:nF)) = 1;
    b(act) = ba;
end

bf = kron(b, ones(2));
ps = kron(reshape(FE.passiveSolid, FE.nely, FE.nelx), ones(2));
pf = kron(reshape(FE.passiveFluid, FE.nely, FE.nelx), ones(2));
assert(isequal(logical(ps(:)), FEf.passiveSolid(:)) && isequal(logical(pf(:)), FEf.passiveFluid(:)), ...
       'crispReanalysis:mesh', '细网格的固定区域与粗网格 2x2 细分不一致：两者不是同一几何');

C = struct();
C.mode = mode;  C.thr = thrVal;  C.b = b;
C.V = mean(b(FE.active));
C.gV = C.V/o.volfrac - 1;
C.Vf = mean(bf(FEf.active));                     % must equal C.V
C.coarse = solveOne(b, FE, o);
C.fine   = solveOne(bf, FEf, o);
end

function M = solveOne(b, FE, o)
[J, T, U, D, dp] = crispSolve(b, FE);
Hh = FE.nely*FE.h;  Qin = (2/3)*(Hh/3);           % inlet flow per unit thickness
if isfield(FE,'flowScale'); Qin = Qin*FE.flowScale; end
M = struct('J',J,'dp',dp,'gp',dp/o.dpMax - 1,'TmaxHeat',D.TmaxHeat,'Tmax',D.Tmax, ...
           'heat',D.heatImbalancePhys,'mass',abs(D.massImbalance)/Qin, ...
           'backflow',D.backflowFrac,'outletMinUn',D.outletMinUn,'PeMax',D.PeElemMax, ...
           'T',T,'U',U);
end
