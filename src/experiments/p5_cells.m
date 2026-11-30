function C = p5_cells(name)
% p5_cells  The P5 cells: single-factor changes around the reference cell, as
% registered in docs/preregistration.md (P5).
%
%   C = p5_cells()          % all cells (struct array)
%   c = p5_cells('K8')      % one cell
%
%   Factors (v1.0 plan, P5: constraint margin, design step, correction interval,
%   physical conditions).  Directions that raise the element Peclet number are
%   excluded at 96x48 (option C, agreed 2026-09-19): no looser dp limit, no
%   tighter volume, no lower k_f.  The flow rate is scanned on 192x96 instead,
%   with its own m = 1 reference cell there.
%
%   Every cell's dp limit keeps the P0 DEFINITION: dpMax = beta x dp(straight
%   channel, as represented, on that mesh at that flow rate).  For Stokes flow dp
%   is linear in the flow rate, so with beta fixed the admissible set of designs
%   is identical for every m; only the thermal problem (Pe) changes -- which is
%   what makes the flow axis a single factor.

ref = struct('name','ref','nelx',96,'m',1,'kSolid',0.03,'volfrac',0.35,'beta',2, ...
             'period',4,'warmup',20,'move',0.1,'factor','reference');
C = ref;
C(end+1) = mk(ref, 'K2',     'period', 2,    'correction interval');
C(end+1) = mk(ref, 'K8',     'period', 8,    'correction interval');
C(end+1) = mk(ref, 'mv05',   'move',   0.05, 'design step');
C(end+1) = mk(ref, 'mv20',   'move',   0.2,  'design step');
C(end+1) = mk(ref, 'beta15', 'beta',   1.5,  'constraint margin (tighter dp limit)');
C(end+1) = mk(ref, 'V45',    'volfrac',0.45, 'constraint margin (more fluid)');
C(end+1) = mk(ref, 'k10',    'kSolid', 0.1,  'physics: k_s/k_f = 10');
C(end+1) = mk(ref, 'k30',    'kSolid', 0.3,  'physics: k_s/k_f = 30');
r192 = ref;  r192.nelx = 192;
C(end+1) = mk(r192, 'm05_192', 'm', 0.5, 'physics: flow x0.5 (192x96)');
C(end+1) = mk(r192, 'm1_192',  'm', 1,   'reference of the flow axis (192x96)');
C(end+1) = mk(r192, 'm2_192',  'm', 2,   'physics: flow x2 (192x96)');

% P5b (registered 2026-09-19 20:57:08, after P5): the one combination P5 pointed
% to.  Kept OUT of the default list so that the registered P5 boundary map and
% its verdicts are computed on exactly the registered cells.
k2 = mk(ref, 'K2', 'period', 2, 'correction interval');
Cb = mk(k2, 'K2mv05', 'move', 0.05, 'combination: interval 2 x move 0.05');
Cb(end+1) = mk(k2, 'K2mv20', 'move', 0.2, 'combination: interval 2 x move 0.2');

if nargin >= 1
    if strcmp(name, 'P5b'); C = Cb; return; end
    A = [C Cb];
    i = find(strcmp({A.name}, name), 1);
    assert(~isempty(i), 'p5_cells:name', '未知格子 %s', name);
    C = A(i);
end
end

function c = mk(base, name, field, val, factor)
c = base;  c.name = name;  c.(field) = val;  c.factor = factor;
end
