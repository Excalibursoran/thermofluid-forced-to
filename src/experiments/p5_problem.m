function [o, FE, X0, info] = p5_problem(c)
% p5_problem  Build the problem of one P5 cell (see p5_cells).
%
%   [o, FE, X0, info] = p5_problem(c)
%
%   o      problem definition: reference_case(c.nelx) with the cell's factor applied
%   FE     setup for it
%   X0     the four paired initial designs I1..I4 (frozen in results/P3); on
%          192x96 each 96x48 element becomes 2x2, i.e. the SAME geometry
%   info   dpStraight: dp of the straight channel as represented, on this mesh
%          at this flow -- dpMax = beta x dpStraight (the P0 definition)

o = reference_case(c.nelx);
o.kSolid = c.kSolid;  o.volfrac = c.volfrac;  o.move = c.move;  o.flowScale = c.m;
FE = abSetupThermofluid(o);

xs = simpleChannel(FE, 'straight');
oo = o;  oo.dpMax = 1;                              % dp itself does not depend on dpMax
E  = evalDesign(xs, FE, oo);
o.dpMax = c.beta * E.dp;
info = struct('dpStraight', E.dp, 'Jstraight', E.J, 'Vstraight', E.V);

L = load(fullfile('results','P3','initial_designs.mat'));
X0 = struct();
for k = {'I1','I2','I3','I4'}
    x = L.I.(k{1});
    if c.nelx ~= 96
        f = c.nelx/96;
        assert(f == round(f), 'p5_problem:mesh', '网格 %d 不是 96 的整数倍', c.nelx);
        x = kron(reshape(x, 48, 96), ones(f));
    end
    X0.(k{1}) = setPassive(x(:), FE);
end
end
