function testConstraintPricing()
% testConstraintPricing  Regression case for the WD failure found in R1.
%
%   Captures the SPECIFIC failure, not just "the optimiser behaves better now":
%
%     With both constraints priced identically, an MMA subproblem facing a
%     badly over-estimated pressure constraint buys a violation of the volume
%     constraint -- which is computed EXACTLY -- to relieve it.  Measured on
%     experiment group WD: volume ended 40% over its limit while the pressure
%     drop sat 40% UNDER its own, and the artificial variable y_volume was
%     nonzero on all 47 iterations where the predicted pressure constraint
%     looked badly violated.
%
%   The test reproduces that in miniature: an exactly-known constraint and a
%   deliberately over-estimated one, on an analytic problem where the correct
%   answer is known.  It fails if equal pricing stops buying the violation
%   (meaning the mechanism is no longer being exercised and the regression case
%   has gone stale) or if unequal pricing stops preventing it.

fprintf('\n=== testConstraintPricing（R1 回归案例）===\n');

n = 200;
tgt  = 0.9*ones(n,1);                 % objective pulls every variable UP
obj  = @(x) sum((x-tgt).^2);
dobj = @(x) 2*(x-tgt);

% c1: exactly known, must hold.  c2: reported as badly violated but is in fact
% slack -- the same asymmetry the stale dp estimate creates.
c1   = @(x) sum(x)/n - 0.40;
dc1  = @(x) ones(1,n)/n;
c2Fake = 0.9;                          % "violated by 0.9" every step, a lie
dc2  = @(x) -ones(1,n)/n;              % relieved by making x SMALLER...
                                       % no: by making x LARGER, so sign is +
fprintf('  设置：c1 精确已知（体积型），c2 谎报违反 %.1f（压降型）\n', c2Fake);
fprintf('  目标把所有变量往上拉，c1 要求平均值 <= 0.40\n\n');

fprintf('%16s %12s %12s %12s\n','惩罚比 c1/c2','c1 最终值','y_c1 中位','判定');
res = zeros(1,2);
for i = 1:2
    if i==1; ratio = 1; else; ratio = 10; end
    [c1End, yMed] = run(n, obj, dobj, c1, dc1, c2Fake, dc2, [1e3*ratio; 1e3]);
    res(i) = c1End;
    fprintf('%16d %12.5f %12.2e %12s\n', ratio, c1End, yMed, ...
            tern(c1End <= 1e-3, '满足', '违反'));
end

bought   = res(1) >  1e-3;    % equal pricing must still buy the violation
prevented= res(2) <= 1e-3;    % unequal pricing must prevent it
fprintf('\n  等价定价买下违反：%s（机制仍被触发）\n', tern(bought,'是','否 -- 回归案例已失效'));
fprintf('  差异定价阻止违反：%s\n', tern(prevented,'是','否 -- 修正失效'));

if ~(bought && prevented)
    error('testConstraintPricing:fail','回归案例未通过');
end
fprintf('\n=== PASS ===\n\n');
end


function [c1End, yMed] = run(n, obj, dobj, c1, dc1, c2Fake, dc2, cPen)
x = 0.3*ones(n,1);  lo = zeros(n,1); hi = ones(n,1);
st = [];  ys = nan(1,80);
for k = 1:80
    fi  = [c1(x); c2Fake];
    dfi = [dc1(x); dc2(x)];
    [x, st] = mmaStep(x, obj(x), dobj(x), fi, dfi, lo, hi, st, ...
                      struct('move',0.15,'cPen',cPen));
    ys(k) = st.y(1);
end
c1End = c1(x);  yMed = median(ys);
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
