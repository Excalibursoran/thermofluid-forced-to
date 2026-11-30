function testPredictors()
% testPredictors  R2 gate G2: the baselines must mean what their names say.
%
%   Every check here has a KNOWN ANSWER, so correctness is not a matter of
%   judgement.  Three properties are pinned:
%
%   1. TIME AXIS.  With a history that is exactly affine in the iteration index,
%      the linear and POD models must reproduce it at the target index to
%      machine precision.  The old inline implementation added one difference of
%      the last two snapshots regardless of their spacing, so with snapshots 4
%      apart it advanced FOUR iterations when one was asked for.  That test is
%      run explicitly below, against the old rule, to show the size of the error.
%
%   2. CAUSALITY.  A prediction whose history already contains the target
%      iteration is measuring nothing.  The module asserts; this checks the
%      assertion actually fires.
%
%   3. DESIGN MODEL.  For a function that really is affine in the design, the
%      design-increment model must be exact, and its gradient must be the same
%      vector it was built from.
%
%   A regression case is only useful while the thing it guards can still fail,
%   so check 1 also asserts that the OLD rule still gets it wrong.

fprintf('\n=== testPredictors（R2 · G2）===\n');
pass = true;

%% 1. affine history, non-uniform spacing
n = 40;  a = randn(n,1); b = randn(n,1);
gTrue = @(k) a + b*k;
ks = [5 9 13 17 21];                 % warmup then period-4 corrections
for kind = {'linear','pod'}
    m = predictors('init', struct('kind',kind{1},'window',10));
    for k = ks
        m = predictors('update', m, k, snap(gTrue(k), k));
    end
    err = zeros(1,3);
    for j = 1:3
        kT = 21 + j;
        p = predictors('predict', m, kT, zeros(n,1));
        err(j) = norm(p.gJ - gTrue(kT))/norm(gTrue(kT));
    end
    ok = max(err) < 1e-12;
    fprintf('  1 %-7s 仿射历史 k=%s，预测 22/23/24：误差 %s  %s\n', ...
            kind{1}, mat2str(ks), strjoin(compose('%.1e',err),' '), vd(ok));
    pass = pass && ok;
end

% the old rule, for contrast: one difference regardless of spacing
oldPred = @(g1,g2) g2 + (g2 - g1);
eOld = norm(oldPred(gTrue(17),gTrue(21)) - gTrue(22))/norm(gTrue(22));
stillWrong = eOld > 1e-6;
fprintf('  1 旧规则（加一个差分，不看间隔）预测 k=22：误差 %.3e  %s\n', ...
        eOld, tern(stillWrong,'（确认仍会出错，回归案例有效）','** 旧规则已不出错，本案例失效 **'));
fprintf('      快照间隔 4，只需前进 1 步，旧规则前进了 4 步 -> 超出 %.0f%%\n', ...
        100*norm(gTrue(25)-gTrue(22))/norm(gTrue(22)));
pass = pass && stillWrong;

%% 2. causality
m = predictors('init', struct('kind','linear'));
m = predictors('update', m, 10, snap(gTrue(10), 10));
caught = false;
try
    predictors('predict', m, 10, zeros(n,1));
catch e
    caught = strcmp(e.identifier,'predictors:causality');
end
fprintf('  2 因果性：历史含目标迭代时报错  %s\n', vd(caught));
pass = pass && caught;

%% 3. design-increment model on a genuinely affine function
n2 = 30;  g0 = randn(n2,1);  x0 = rand(n2,1);  F0 = 1.234;
Ftrue = @(x) F0 + g0.'*(x - x0);
m = predictors('init', struct('kind','design'));
m = predictors('update', m, 7, struct('gJ',g0,'gdp',g0,'J',F0,'dp',F0,'x',x0));
xT = x0 + 0.3*randn(n2,1);
p = predictors('predict', m, 8, xT);
eVal  = abs(p.J - Ftrue(xT))/abs(Ftrue(xT));
eGrad = norm(p.gJ - g0)/norm(g0);
ok3 = eVal < 1e-12 && eGrad < 1e-14;
fprintf('  3 设计增量模型：值误差 %.1e，梯度一致性 %.1e  %s\n', eVal, eGrad, vd(ok3));
pass = pass && ok3;

%% 4. hold degenerates correctly
m = predictors('init', struct('kind','hold'));
m = predictors('update', m, 3, snap(gTrue(3), 3));
m = predictors('update', m, 7, snap(gTrue(7), 7));
p = predictors('predict', m, 8, zeros(n,1));
ok4 = norm(p.gJ - gTrue(7)) < 1e-14;
fprintf('  4 hold 返回最后一个真值  %s\n', vd(ok4));
pass = pass && ok4;

%% 5. single snapshot degenerates to hold rather than failing
m = predictors('init', struct('kind','linear'));
m = predictors('update', m, 4, snap(gTrue(4), 4));
p = predictors('predict', m, 5, zeros(n,1));
ok5 = norm(p.gJ - gTrue(4)) < 1e-14;
fprintf('  5 仅一个快照时线性模型退化为 hold  %s\n', vd(ok5));
pass = pass && ok5;

fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testPredictors:fail','R2 基线定义未通过'); end
end

function s = snap(g, k)
s = struct('gJ',g,'gdp',g,'J',sum(g),'dp',sum(g)*2,'x',zeros(numel(g),1)+k);
end
function s = vd(ok);   if ok; s = 'PASS'; else; s = 'FAIL'; end;   end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
