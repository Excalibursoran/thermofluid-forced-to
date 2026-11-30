function F = r3Feasibility(x, FE, FEf, o)
% r3Feasibility  The registered R2 metrics of one design (R3 line).
%
%   F = r3Feasibility(x, FE, FEf, o)
%
%   x    design variables (passive entries are reset by evalDesign)
%   FEf  the same problem on the 2x2 refined mesh (r3Problem(p,'nelx',192))
%
%   own      the design's OWN exact solve: J, dp, V, g = [g_V; g_p], feasible when
%            max(g) <= 1e-3 (P3's C1); grey fraction; max element Peclet
%   crisp    crispReanalysis at threshold 0.5: explicit no-slip re-solve on the
%            96 mesh and on its 2x2 refinement; g_V, g_p (96), J, dp (96, 192)
%   crispVol the registered volume-preserving threshold
%   dJcrisp  (J_crisp,96 - J) / J
E = evalDesign(x, FE, o, true);
F = struct();
F.own = struct('J', E.J, 'dp', E.dp, 'V', E.V, 'g', E.g(:).', 'feasible', max(E.g) <= 1e-3, ...
               'grey', E.grey, 'PeMax', E.D.PeElemMax);
F.crisp    = crispSummary(crispReanalysis(E.rho, FE, FEf, o));
F.crispVol = crispSummary(crispReanalysis(E.rho, FE, FEf, o, 'vol'));
F.dJcrisp  = (F.crisp.J96 - E.J) / E.J;
end

function s = crispSummary(C)
s = struct('thr', C.thr, 'V', C.V, 'gV', C.gV, 'J96', C.coarse.J, 'dp96', C.coarse.dp, ...
           'gp96', C.coarse.gp, 'J192', C.fine.J, 'dp192', C.fine.dp, 'gp192', C.fine.gp, ...
           'feasible96', max(C.gV, C.coarse.gp) <= 1e-3);
end
