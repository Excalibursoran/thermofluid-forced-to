function [xnew, st] = mmaStep(x, f0, df0, fi, dfi, xmin, xmax, st, o)
% mmaStep  One Method of Moving Asymptotes step (Svanberg 1987).
%
%   [xnew, st] = mmaStep(x, f0, df0, fi, dfi, xmin, xmax, st, o)
%
%     x    [n x 1]  current design variables
%     f0   scalar   objective
%     df0  [n x 1]  d f0 / d x        (SIGNED -- no clamping anywhere)
%     fi   [m x 1]  constraints, feasible when <= 0
%     dfi  [m x n]  d fi / d x
%     st            state carried between calls ([] on the first)
%
%   WHY NOT THE INHERITED OC.  Two independent reasons, either alone sufficient:
%   it clamps negative sensitivities to a positive floor (reference/abOcStep.m:52),
%   which discards exactly the information a temperature objective produces in
%   the solid region; and it handles one volume constraint by bisection on a
%   single multiplier, with no way to express the pressure-drop constraint.
%
%   MMA builds a separable convex approximation using moving asymptotes L < x < U:
%
%       f_i(x) ~ r_i + sum_j [ p_ij/(U_j - x_j) + q_ij/(x_j - L_j) ]
%       p_ij = (U_j - x_j)^2 * max(+df_ij, 0)
%       q_ij = (x_j - L_j)^2 * max(-df_ij, 0)
%
%   The split by sign is the point: a variable whose sensitivity is positive and
%   one whose sensitivity is negative are approximated by different terms, so
%   mixed signs are handled by construction rather than by clamping.
%
%   The subproblem is solved through its dual, which has only m variables (2
%   here).  For fixed multipliers the primal minimiser is available in closed
%   form per variable, so the dual is cheap and the whole step costs no PDE
%   solves.

n = numel(x);  m = numel(fi);
if nargin < 9 || isempty(o); o = struct(); end
% maxCycles / warmDual / dualTol: see "THE DUAL SWEEP CAP" below.  The defaults
% reproduce the earlier behaviour bit-for-bit, so every stored result stays
% reproducible; the fix is opt-in until it has been measured.
def = struct('move',0.2,'asyInit',0.5,'asyDecr',0.7,'asyIncr',1.2, ...
             'albefa',0.1,'raa0',1e-5,'cPen',1e3,'dPen',1, ...
             'maxCycles',30,'warmDual',false,'dualTol',1e-10);
f = fieldnames(def);
for i = 1:numel(f)
    if ~isfield(o,f{i}) || isempty(o.(f{i})); o.(f{i}) = def.(f{i}); end
end

x = x(:); df0 = df0(:); fi = fi(:); xmin = xmin(:); xmax = xmax(:);
rng_ = xmax - xmin;

% ---- asymptotes ----
if isempty(st) || ~isfield(st,'xold1') || isempty(st.xold1)
    L = x - o.asyInit*rng_;
    U = x + o.asyInit*rng_;
    st = struct('xold1',x,'xold2',x,'L',L,'U',U,'iter',1);
else
    % shrink where the design oscillates, expand where it moves steadily --
    % the mechanism that gives MMA its stability on problems where SLP chatters
    s = ones(n,1);
    z = (x - st.xold1) .* (st.xold1 - st.xold2);
    s(z < 0) = o.asyDecr;
    s(z > 0) = o.asyIncr;
    L = x - s .* (st.xold1 - st.L);
    U = x + s .* (st.U - st.xold1);
    L = max(L, x - 10*rng_);  L = min(L, x - 0.01*rng_);
    U = min(U, x + 10*rng_);  U = max(U, x + 0.01*rng_);
    st.xold2 = st.xold1;  st.xold1 = x;  st.iter = st.iter + 1;
    st.L = L;  st.U = U;
end
st.L = L;  st.U = U;
if st.iter == 1; st.xold1 = x; st.xold2 = x; end

% ---- trust region ----
alfa = max([xmin, L + o.albefa*(x - L), x - o.move*rng_], [], 2);
beta = min([xmax, U - o.albefa*(U - x), x + o.move*rng_], [], 2);

% ---- separable approximation coefficients ----
Ux = U - x;  xL = x - L;
p0 = Ux.^2 .* (max(df0,0) + o.raa0./rng_);
q0 = xL.^2 .* (max(-df0,0) + o.raa0./rng_);
P = zeros(m,n);  Q = zeros(m,n);
for i = 1:m
    d = dfi(i,:).';
    P(i,:) = (Ux.^2 .* max(d,0)).';
    Q(i,:) = (xL.^2 .* max(-d,0)).';
end
b = P*(1./Ux) + Q*(1./xL) - fi;      % constraint constants

% ---- dual: maximise the concave W(lam) over lam >= 0 ----
%
% Solved by BISECTION on each multiplier in turn rather than by gradient ascent.
% A first version used ascent with a hand-tuned step and decay; it left the
% volume at 0.735 against a target of 0.400 and both constraints violated by
% O(0.1).  The step size was guesswork, and there was nothing in the loop that
% would reveal that -- it simply returned a design.
%
% Bisection needs no step size: dW/dlam_i is the constraint residual and is
% monotone decreasing in lam_i, so the root is bracketed and the search is
% robust.  With m = 2 the outer Gauss-Seidel sweep converges in a few cycles,
% and every primal evaluation is a vector operation with no PDE solve.
%
% ARTIFICIAL VARIABLES ARE NOT OPTIONAL.  Svanberg's subproblem carries relaxation
% variables y_i with a penalty, and a first version here left them out.  The
% consequence was not a slightly worse step: on a two-constraint test the
% linearised constraint was INFEASIBLE inside the trust region -- even driving
% every variable to its lower move limit left a residual of +0.035 -- so no root
% existed, the bracketing loop ran lam_2 up to 4^60, it overflowed to Inf, and
% the resulting NaN then silently reset lam_1 to zero.  The optimiser walked to
% the unconstrained optimum reporting a tidy objective of exactly 0.
%
%   min f0~ + sum(c_i y_i + d_i y_i^2/2)   s.t.  f_i~ - y_i <= 0,  y_i >= 0
%   =>  y_i(lam) = max(0, (lam_i - c_i)/d_i)  and  dW/dlam_i = f_i~ - y_i
%
% y_i grows once lam_i passes c_i, so the dual gradient is driven negative and a
% root always exists: an infeasible subproblem yields a small accepted violation
% this step instead of a divergent multiplier.
% PER-CONSTRAINT RELAXATION PENALTIES.
%
% c_i is the price the subproblem pays to accept a unit violation of constraint
% i.  A single shared value prices every constraint the same, and that is wrong
% whenever the constraints are known to different accuracy.
%
% Measured on experiment group WD: the volume constraint is computed EXACTLY at
% every step (it depends on the design alone) while the pressure drop is a stale
% estimate with a standard deviation of 0.73 relative.  On all 47 iterations
% where the predicted pressure constraint looked badly violated, the subproblem
% bought a volume violation to relieve it -- trading a certain violation for a
% possibly imaginary one.  Single-factor substitution confirmed the direction:
% supplying the true dp VALUE alone took the final volume violation from +0.4005
% to -0.0002.
%
% So an exactly-known constraint should cost far more to violate than an
% estimated one.  cPen accepts a vector to express that.
if isscalar(o.cPen); cA = o.cPen*ones(m,1); else; cA = o.cPen(:); end
if isscalar(o.dPen); dA = o.dPen*ones(m,1); else; dA = o.dPen(:); end
assert(numel(cA) == m && numel(dA) == m, 'mmaStep:penSize', ...
       'cPen/dPen 必须是标量或长度为 %d 的向量', m);

% THE DUAL SWEEP CAP.  The dual is solved by Gauss-Seidel over the multipliers,
% each one by exact bisection.  That is exact per coordinate but only LINEARLY
% convergent overall, with a contraction factor near cos^2 of the angle between
% the constraint gradients.  With the volume and pressure gradients fairly
% aligned, 30 sweeps from lam = 0 can leave the multipliers several percent off,
% and the returned x then violates the subproblem's OWN linearised constraints
% by a similar amount -- the same order as the 0.1-3% pressure violations R4
% layer 1 attributed to the predictors.
%
% This was invisible for two separate reasons.  The warning below existed, but
% the experiment logs were filtered with  grep -v "^\["  and MATLAB prints
% warnings as "[警告 ...".  And the convergence flag had an off-by-one: a dual
% that converged ON the last sweep was reported as not converged, so the flag
% could not be trusted in either direction.
%
% warmDual starts from the previous step's multipliers, which change slowly
% between iterations; maxCycles raises the cap.  st.linViol reports how far the
% returned x violates the linearised constraints, which is the quantity that
% actually matters -- "the multipliers moved by less than 1e-10" is only a proxy.
if o.warmDual && isfield(st,'lam') && numel(st.lam) == m
    lam = max(0, st.lam(:));
else
    lam = zeros(m,1);
end
conv = false;
for cycle = 1:o.maxCycles
    lamPrev = lam;
    for i = 1:m
        gi = @(li) resid(setlam(lam,i,li), i) - max(0,(li - cA(i))/dA(i));
        if gi(0) <= 0
            lam(i) = 0;                       % constraint inactive
            continue;
        end
        hi = max(1, lam(i));
        for k = 1:60
            if gi(hi) < 0; break; end
            hi = hi * 4;
        end
        lo = 0;
        for k = 1:80
            mid = 0.5*(lo+hi);
            if gi(mid) > 0; lo = mid; else; hi = mid; end
            if (hi-lo) <= 1e-12*max(1,hi); break; end
        end
        lam(i) = 0.5*(lo+hi);
    end
    if norm(lam - lamPrev) <= o.dualTol*max(1,norm(lam)); conv = true; break; end
end
xnew = primal(lam);

% ---- report the subproblem's internal state ----
%
% The dual multipliers alone do not say whether the step was sound.  The
% artificial variables do: y_i > 0 means the subproblem could not satisfy
% constraint i inside the trust region and ACCEPTED a violation of that size,
% paying c_i*y_i for it.  A run can therefore drift out of the feasible set
% while every subproblem "succeeds", and nothing in the returned design shows
% it.  These fields exist so that a failure can be attributed rather than
% guessed at.
st.lam    = lam;
st.y      = max(0, (lam - cA)./dA);        % accepted violation, per constraint
st.cycles = cycle;                          % Gauss-Seidel sweeps actually used
st.dualConverged = conv;                    % false => outer loop hit its cap
st.fiApprox = zeros(m,1);                   % subproblem's own constraint values
for i = 1:m
    st.fiApprox(i) = P(i,:)*(1./(U-xnew)) + Q(i,:)*(1./(xnew-L)) - b(i);
end
% violation of the subproblem's own linearised constraints, net of the slack it
% chose to pay for: > 0 means the returned step is not the subproblem's solution
st.linViol = max(0, max(st.fiApprox - st.y));
st.atMove = mean(abs(xnew - x) > 0.999*o.move*rng_);   % fraction at the move limit

% A SUBPROBLEM THAT DID NOT SOLVE MUST NOT RETURN QUIETLY.
%
% Reporting st.dualConverged is not enough on its own: a caller that never looks
% at it gets a design back and proceeds as though the step were sound.  During R1
% the dual hit its sweep cap on 2 of 120 iterations and nothing said so.  A
% warning is the minimum; callers that need hard failure can promote it with
% warning('error', 'mmaStep:dualCap').
if ~st.dualConverged
    warning('mmaStep:dualCap', ...
        ['MMA 对偶在 %d 次 Gauss-Seidel 扫描后仍未收敛，本步的乘子不是子问题的解。' ...
         '乘子 %s，松弛量 %s，线性化约束违反 %.2e。'], cycle, mat2str(lam(:).',3), ...
         mat2str(st.y(:).',3), st.linViol);
end

    function r = resid(lm, i)
        xd = primal(lm);
        r  = P(i,:)*(1./(U-xd)) + Q(i,:)*(1./(xd-L)) - b(i);
    end
    function v = setlam(lm, i, val); v = lm; v(i) = val; end

    function xd = primal(lm)
        Pj = p0 + (lm.' * P).';
        Qj = q0 + (lm.' * Q).';
        sP = sqrt(Pj);  sQ = sqrt(Qj);
        xd = (sP.*L + sQ.*U) ./ max(sP + sQ, eps);
        xd = max(alfa, min(beta, xd));
    end
end
