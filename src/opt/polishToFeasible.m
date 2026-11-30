function [x, st, out] = polishToFeasible(x, st, FE, o, mmaOpt, maxPolish, tol, minSteps)
% polishToFeasible  Iterate with true solves until a design's OWN solve shows it
% feasible, and return that design.
%
%   [x, st, out] = polishToFeasible(x, st, FE, o, mmaOpt, maxPolish, tol)
%   [x, st, out] = polishToFeasible(..., minSteps)
%
%   o       problem definition (reference_case): volfrac, dpMax
%   mmaOpt  mmaStep options (the same ones the run used)
%   out  nPol  true solves spent here, INCLUDING the first check
%        ok    true if a verified-feasible design was reached within maxPolish
%        J, cV, cDp      the returned design's values, from its own solve
%        J1, cV1, cDp1   the values at the FIRST check -- the unpolished design
%                        as the run left it
%
%   2026-09-19 REWRITE.  The ported version evaluated the frozen project's chain:
%   rho = H*x./Hs with no projection, the volume averaged over every element
%   (heat block and buffers included) and a volume gradient passed in as a
%   constant.  On this problem all three are wrong -- under projection the volume
%   gradient depends on x -- and none of them raises an error.  It now calls
%   evalDesign, the single evaluation shared with the optimisation loop and the
%   tests, and updates only the active entries, like fullOrderRun.
%
%   minSteps (default 1) is the number of true solves taken before the first
%   feasible design may be returned.  With 1, a run that happens to end feasible
%   gets no true step at all; minSteps > 1 gives every run the same finishing
%   phase (frozen project, R4c).  The feasibility check is made on every solve.
%
%   THE RULE IS CAUSAL AND SELF-VERIFYING.  Each iteration solves at the CURRENT
%   design and reads that design's true constraint values from the solve.  The
%   first design that passes is returned, so feasibility is established by the
%   very solve that is counted.  If maxPolish solves pass without success,
%   ok = false and the caller must report the run as failed to polish.

if nargin < 8 || isempty(minSteps); minSteps = 1; end
assert(minSteps >= 1 && minSteps <= maxPolish, 'polishToFeasible:minSteps', ...
       'minSteps 须在 1 与 maxPolish 之间');
act = find(FE.active);  n = numel(act);
x = setPassive(x(:), FE);
out = struct('nPol',0,'ok',false,'J',NaN,'cV',NaN,'cDp',NaN, ...
             'J1',NaN,'cV1',NaN,'cDp1',NaN);
for k = 1:maxPolish
    E = evalDesign(x, FE, o);
    out.nPol = k;
    out.J = E.J;  out.cV = E.g(1);  out.cDp = E.g(2);
    if k == 1; out.J1 = E.J;  out.cV1 = E.g(1);  out.cDp1 = E.g(2); end
    if max(E.g) <= tol && k >= minSteps
        out.ok = true;
        return;                         % this design, verified by this solve
    end
    xEval = x;
    [xan, st] = mmaStep(x(act), E.J, E.df0(act), E.g, E.dg(:,act), ...
                        zeros(n,1), ones(n,1), st, mmaOpt);
    x(act) = xan;
    x = setPassive(x, FE);
end
% failed: hand back the last design that was actually solved, so that out.J /
% out.cV / out.cDp describe the returned x (the final update was never solved)
x = xEval;
end
