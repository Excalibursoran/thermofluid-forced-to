function E = evalPredicted(x, FE, o, pred, flowExact)
% evalPredicted  Evaluation of a SKIPPED step: what the optimiser gets when the
% full coupled solve is not run.  Companion of evalDesign; same output fields.
%
%   E = evalPredicted(x, FE, o, pred, flowExact)
%
%   pred       predictor output at this iteration: gJ, gdp (rho-space sensitivities,
%              NEL x 1) and dp (value), built from TRUE snapshots of earlier
%              iterations only (predictors enforces causality)
%   flowExact  false  H / L / P: dp value and gradient are predicted
%              true   route A': the flow state, dp and its gradient are solved
%                     exactly here (physThermofluidSens 'flowdp'); only the
%                     objective sensitivity is predicted
%
%   WHAT IS EXACT AT A SKIPPED STEP, AND WHY.  The design x is known exactly, so
%   everything that depends on the design alone is computed, not predicted: the
%   projected density, the fluid volume and ITS gradient, and the chain rule
%   through filter and projection.  Predicting in rho-space and then applying the
%   CURRENT projection derivative (abFilterGrad at x) keeps the part of the
%   gradient that is known exactly out of the extrapolation; predicting the
%   x-space gradient instead would carry a stale projection derivative.  No
%   quantity here reads the current state.
%
%   E.J is NaN: the objective VALUE is unknown at a skipped step, and mmaStep
%   never reads it (pinned by testMma).

tc = tic;
x = setPassive(x(:), FE);
rho = abFilter(x, FE);
tChain = toc(tc);

tp = tic;  D = [];
if flowExact
    [~, ~, dp, gdr, ~, ~, D] = physThermofluidSens(rho, FE, 'flowdp');
    gdr = gdr(:);
else
    dp  = pred.dp;
    gdr = pred.gdp(:);
end
tPhys = toc(tp);

tc = tic;
gVr = zeros(FE.NEL, 1);  gVr(FE.active) = 1/FE.nActive;
gJx = abFilterGrad(pred.gJ(:), FE, x);
gdx = abFilterGrad(gdr, FE, x);
gVx = abFilterGrad(gVr, FE, x);
V = mean(rho(FE.active));
tChain = tChain + toc(tc);

E = struct();
E.x = x;  E.rho = rho;
E.J = NaN;  E.dp = dp;  E.V = V;
E.g   = [V/o.volfrac - 1 ; dp/o.dpMax - 1];
E.df0 = gJx;
E.dg  = [gVx.'/o.volfrac ; gdx.'/o.dpMax];
ra = rho(FE.active);
E.grey = mean(min(ra, 1 - ra) > 0.05);
E.D = D;
E.gJr = pred.gJ(:);  E.gdr = gdr;
E.tPhys = tPhys;  E.tChain = tChain;
end
