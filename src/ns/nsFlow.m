function U = nsFlow(rho, FE, opt)
% nsFlow  nsSolve that returns only the converged state and errors otherwise --
% the form crispSolve's flowFun hook takes:  crispSolve(rho, FE, @nsFlow).
if nargin < 3; opt = struct(); end
[U, S] = nsSolve(rho, FE, opt);
assert(S.converged, 'nsFlow:noConv', 'NS 未收敛（%s，%d 次迭代，r = %.2e）', S.fail, S.nIt, S.rFinal);
end
