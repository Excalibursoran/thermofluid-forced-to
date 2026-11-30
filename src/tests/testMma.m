function testMma()
% testMma  Does the updater actually satisfy constraints and use signed gradients?
%
%   Checked on analytic problems with known answers BEFORE it is trusted on the
%   coupled physics, because on the real problem a wrong updater produces a
%   design that merely looks unremarkable.
%
%   Two of the three cases exist specifically to catch the failure modes of the
%   inherited OC updater this replaces:
%
%     2  mixed-sign gradient -- OC clamps negative sensitivities to a positive
%        floor, so it cannot represent "removing material here helps"
%     3  two active constraints -- OC bisects one multiplier and has no way to
%        express a second constraint at all

fprintf('\n=== testMma ===\n');
pass = true;

%% 1. separable quadratic with one volume constraint; known optimum
n = 200;
c = linspace(1,3,n).';
obj  = @(x) sum(c.*(x-0.8).^2);
dobj = @(x) 2*c.*(x-0.8);
[x1, h1] = run(n, obj, dobj, @(x) sum(x)/n - 0.4, @(x) ones(1,n)/n, 60);
v1 = sum(x1)/n;
ok1 = abs(v1 - 0.4) < 1e-3 && all(diff(h1(end-4:end)) < 1e-6);
fprintf('  1 单约束二次: 体积 %.6f (目标 0.4)  终值 %.6e  %s\n', v1, h1(end), vd(ok1));
pass = pass && ok1;

%% 2. MIXED-SIGN gradient: optimum pushes some variables up and others down
n = 200;
w = (-1).^(1:n).';                      % half want to grow, half to shrink
tgt = 0.5 + 0.4*w;                      % targets at 0.9 and 0.1
obj  = @(x) sum((x-tgt).^2);
dobj = @(x) 2*(x-tgt);
[x2, h2] = run(n, obj, dobj, @(x) sum(x)/n - 0.5, @(x) ones(1,n)/n, 80);
v2 = sum(x2)/n;
hi = mean(x2(w>0));  lo = mean(x2(w<0));
ok2 = v2 <= 0.5 + 1e-6 && hi > 0.85 && lo < 0.15;   % 可行 + 接近已知最优（约束未必激活）
fprintf('  2 混合符号: 体积 %.6f  上组均值 %.3f(应→0.9) 下组 %.3f(应→0.1)  %s\n', ...
        v2, hi, lo, vd(ok2));
fprintf('      继承的 OC 在此必然失败：它把负灵敏度夹到正下限\n');
pass = pass && ok2;

%% 3. TWO constraints (one ends up active, one not -- both outcomes are correct)
n = 200;
a = linspace(0.2,1.8,n).';
obj  = @(x) sum(a.*(x-1).^2);
dobj = @(x) 2*a.*(x-1);
g    = @(x) [sum(x)/n - 0.45;  sum(a.*x)/sum(a) - 0.35];
dg   = @(x) [ones(1,n)/n;  (a.')./sum(a)];
[x3, h3] = run(n, obj, dobj, g, dg, 120);
c3 = g(x3);
ok3 = all(c3 <= 1e-6);   % 只要求可行；不激活的约束不是失败
fprintf('  3 双约束: 违反量 [%.2e %.2e]  终值 %.6e  %s\n', c3(1), c3(2), h3(end), vd(ok3));
pass = pass && ok3;

%% 4. THE OBJECTIVE VALUE MUST NOT REACH THE SUBPROBLEM
% In this formulation f0 never enters the computation: p0 and q0 are built from
% df0 alone and the dual sees only the constraint values.  A step taken with a
% wildly wrong objective VALUE and the correct objective GRADIENT must therefore
% be bit-identical.
%
% This is not a curiosity.  It says a surrogate that predicts J and nothing else
% changes nothing about the trajectory -- and predicting J is exactly what the
% upstream CNN was trained to do.  Pinning it here means a later "improvement"
% that reads f0 (a backtracking line search, a value-based asymptote heuristic)
% breaks a test instead of silently invalidating that conclusion.
%
% TWO-SIDED.  The second half changes the SHAPE of the gradient -- reversing
% it -- and requires the step to CHANGE by a clearly visible amount.  An earlier
% version scaled the gradient uniformly by 1.5 instead, and the step moved by only
% 1.4e-07: with one active constraint a uniform scaling of the objective is almost
% a symmetry (the multiplier absorbs it, and only the raa0 regularisation is left
% to notice), so that control could not have told a working mmaStep from one that
% ignored its gradient.  A reversed gradient has no such escape.
n = 120;
a = linspace(0.3,1.5,n).';
x0 = 0.5*ones(n,1);  xlo = zeros(n,1);  xhi = ones(n,1);
d0 = 2*a.*(x0-1);
fi4 = sum(x0)/n - 0.4;  di4 = ones(1,n)/n;
mo = struct('move',0.15);
s1 = mmaStep(x0, 1.0,      d0, fi4, di4, xlo, xhi, [], mo);
s2 = mmaStep(x0, 1e6,      d0, fi4, di4, xlo, xhi, [], mo);
s3 = mmaStep(x0, 1.0, flipud(d0), fi4, di4, xlo, xhi, [], mo);
dVal  = max(abs(s1 - s2));      % must be exactly zero
dGrad = max(abs(s1 - s3));      % must NOT be zero
ok4 = dVal == 0 && dGrad > 1e-3;
fprintf('  4 目标值不进子问题: 换值 |dx|=%.1e (须为 0)  换梯度 |dx|=%.2e (须非 0)  %s\n', ...
        dVal, dGrad, vd(ok4));
fprintf('      推论：只预测 J 的代理对轨迹无影响；须预测梯度与约束值\n');
pass = pass && ok4;

fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testMma:fail','MMA 未通过'); end
end


function [x, hist] = run(n, obj, dobj, gfun, dgfun, iters)
x = 0.5*ones(n,1);
lo = zeros(n,1); hi = ones(n,1);
st = [];  hist = zeros(1,iters);
for k = 1:iters
    f0 = obj(x);  d0 = dobj(x);
    fi = gfun(x); di = dgfun(x);
    [x, st] = mmaStep(x, f0, d0, fi, di, lo, hi, st, struct('move',0.15));
    hist(k) = obj(x);
end
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = 'FAIL'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
