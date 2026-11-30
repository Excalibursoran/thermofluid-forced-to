function testFlowDp()
% testFlowDp  Route A' mode of physThermofluidSens: same flow physics, no copy.
%
%   Run on this project's problem (volume source, passive regions).  The check
%   that the full mode is unchanged from the code it was ported from lives in
%   testPortRegression; without it, "the two modes agree" could hide a change
%   both share.
%
%   2. MODE EQUIVALENCE.  'flowdp' must return exactly the U, dp and g_dp of the
%      full mode -- bit-identical, because both modes execute the same lines.
%      And it must return NaN for J, g_rho and T, so a caller that uses them by
%      mistake fails loudly instead of optimising against zeros.
%
%   3. TWO-SIDED.  dp and g_dp must CHANGE when the design changes.  A function
%      that returned constants would pass check 2 trivially.
%
%   The cost ratio flowdp/full is printed, not asserted: it is the number Route A'
%   lives or dies on, and it has to be MEASURED on this program -- the R3 table
%   cannot give it, because that table's "state" block includes the thermal
%   state, which Route A' also skips.

fprintf('\n=== testFlowDp ===\n');
pass = true;
% This project's problem (volume source, passive block and buffers).  The
% regression of the full mode against the frozen project's snapshot moved to
% testPortRegression, which runs the legacy definition it was recorded under.
[FE, designs, names] = snapshotDesigns('volume');

%% 2. mode equivalence, and NaN where the mode computes nothing
for i = 1:numel(designs)
    [~, ~, dp, gdp, ~, U]     = physThermofluidSens(designs{i}, FE);
    [Jf, gf, dpf, gdpf, Tf, Uf] = physThermofluidSens(designs{i}, FE, 'flowdp');
    eq  = isequal(U,Uf) && isequal(dp,dpf) && isequal(gdp,gdpf);
    nan_ = isnan(Jf) && all(isnan(gf(:))) && all(isnan(Tf));
    fprintf('  2 %-8s flowdp 的 U/dp/g_dp 逐位相同: %s   J/g/T 为 NaN: %s\n', ...
            names{i}, vd(eq), vd(nan_));
    pass = pass && eq && nan_;
end

%% 3. two-sided: the outputs must respond to the design
[~, ~, dA, gA] = physThermofluidSens(designs{1}, FE, 'flowdp');
[~, ~, dB, gB] = physThermofluidSens(designs{3}, FE, 'flowdp');
rel  = abs(dA - dB) / max(abs(dA), eps);
relg = norm(gA(:) - gB(:)) / max(norm(gA(:)), eps);
ok3 = rel > 1e-3 && relg > 1e-3;
fprintf('  3 换设计后 dp 相对变化 %.2e、g_dp 相对变化 %.2e（均须 > 1e-3）: %s\n', ...
        rel, relg, vd(ok3));
pass = pass && ok3;

%% cost, measured on a production-size mesh
FE96 = abSetupThermofluid(reference_case(96));
rho = abFilter(setPassive(0.35*ones(FE96.NEL,1), FE96), FE96);
physThermofluidSens(rho, FE96);  physThermofluidSens(rho, FE96, 'flowdp');   % warm up
reps = 9;  tF = zeros(reps,1);  tA = tF;
for k = 1:reps
    % interleaved, so slow drift of this machine hits both modes alike
    a = tic; [~,~,~,~] = physThermofluidSens(rho, FE96);           tF(k) = toc(a);
    a = tic; [~,~,~,~] = physThermofluidSens(rho, FE96, 'flowdp'); tA(k) = toc(a);
end
r = tA ./ tF;
fprintf(['  成本（96x48，交替测 %d 次）：完整 %.1f ms，flowdp %.1f ms，' ...
         '逐次比值中位 %.3f [%.3f, %.3f]\n'], reps, 1000*median(tF), ...
        1000*median(tA), median(r), min(r), max(r));
fprintf('      路线 A'' 每个跳步省下的比例上界约 %.1f%%（仍须支付预测目标梯度的代价）\n', ...
        100*(1 - median(r)));

fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testFlowDp:fail','flowdp 模式未通过'); end
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = 'FAIL'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
