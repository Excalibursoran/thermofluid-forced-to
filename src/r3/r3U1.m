function rec = r3U1(p, x, varargin)
% r3U1  Use U1 of the R3 line, "fast exploration": take a predicted / looked-up
% layout and repair it with true solves until its OWN solve is feasible
% (polishToFeasible), with the registered budget of 20 solves INCLUDING the first
% check.  The first check is the unrepaired design's evaluation.
%
%   rec = r3U1(p, x)                         % p = struct(v,beta,k), x = [NEL x 1]
%   rec = r3U1(p, x, 'budget', 20, 'label', 'E03-C2')
%
%   rec.nPol   true solves used (the cost)        rec.ok   feasible within budget
%   rec.J, rec.g      the returned design's own values (feasible one if ok)
%   rec.J1, rec.g1    the unrepaired design's values (first check)
%   rec.feas          r3Feasibility of the returned design (measurement only:
%                     its solves are not part of the cost)
ip = inputParser;
ip.addParameter('budget', 20);
ip.addParameter('label', '');
ip.parse(varargin{:});  q = ip.Results;

[o, FE] = r3Problem(p);
mmaOpt = struct('move', o.move, 'cPen', o.cPen, 'dPen', 1, 'warmDual', true, ...
                'maxCycles', 200, 'dualTol', 1e-10);         % fullOrderRun's defaults
t0 = tic;
[xr, ~, out] = polishToFeasible(x(:), [], FE, o, mmaOpt, q.budget, 1e-3, 1);
tWall = toc(t0);
rec = struct('p', p, 'label', q.label, 'budget', q.budget, 'x0', single(x(:)), 'x', xr(:), ...
             'nPol', out.nPol, 'ok', out.ok, 'J', out.J, 'g', [out.cV, out.cDp], ...
             'J1', out.J1, 'g1', [out.cV1, out.cDp1], 'tWall', tWall, 'threads', maxNumCompThreads);
[~, FEf] = r3Problem(p, 'nelx', 192);
rec.feas = r3Feasibility(xr, FE, FEf, o);
end
