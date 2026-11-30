function ok = runAllTests()
% runAllTests  Every test in src/tests, each isolated, with a summary that
% cannot be mistaken for a pass when one of them errored.
%
%   ok = runAllTests()
%
%   Each test errors on failure.  They are run one by one inside try/catch so
%   that one failure does not hide the others, and the summary counts ERRORED
%   separately from PASSED -- a suite that stops at the first error reports
%   nothing about the rest, which reads the same as "the rest passed".
%
%   Warnings are NOT suppressed.  An earlier experiment log hid every solver
%   warning behind a  grep -v "^\["  filter; here MATLAB prints them as usual,
%   and each test that raised at least one is flagged in the summary.  (lastwarn
%   reports only the most recent warning, so this flags; it does not count.)

% testThermofluid / testThermofluidGrad / testNNSeam are NOT here: the first two
% were written for the legacy wall-source problem and are superseded by
% p1_verification and testFullChain; the NN seam belongs to a phase this project
% has not reached.  They were removed rather than left in the list failing.
tests = {'testPortRegression', ...   % the port reproduces the frozen project
         'testStokes', ...           % flow solver, mass conservation
         'testFullChain', ...        % P2: gradients through filter+projection+passive
         'testFlowDp', ...           % route A' mode equivalence
         'testThermalConsistency', ... % the two energy-operator assemblies agree on one flow state
         'testMma', ...              % updater, incl. "f0 never reaches the subproblem"
         'testConstraintPricing', ...
         'testPredictors', ...
         'testP3Loop', ...             % P3: evaluation, KKT, loop, polish, crisp, geometry
         'testP4Skip', ...             % P4: F == P3 loop, no leakage, exact design-only parts, A'
         'testP5Triggers', ...         % P5: P4 unchanged, triggers -> F identities, Taylor value, flowScale
         'testNNBridge', ...           % N: bridge, determinism, MATLAB/Python parity, zero model == hold
         'testNS', ...                 % S: NS solver, Re->0, Jacobian both ways, chord == Newton
         'testR3'};                    % R3: problem family contains P3, block placement, samples
res = cell(numel(tests), 3);
for i = 1:numel(tests)
    lastwarn('');  nW = 0;
    t0 = tic;
    try
        feval(tests{i});
        st = 'PASS';
    catch err
        st = ['ERROR: ' err.message];
    end
    % check the MESSAGE, not the identifier: a warning raised without an id
    % has an empty identifier and would otherwise go unflagged
    if ~isempty(lastwarn()); nW = 1; end
    if nW; st = [st '  （有警告，见上方输出）']; end
    res(i,:) = {tests{i}, st, toc(t0)};
end

fprintf('\n################ runAllTests ################\n');
nPass = 0;
for i = 1:numel(tests)
    fprintf('  %-24s %6.1f s   %s\n', res{i,1}, res{i,3}, res{i,2});
    nPass = nPass + strncmp(res{i,2}, 'PASS', 4);
end
ok = nPass == numel(tests);
fprintf('  ---- %d / %d 通过%s\n\n', nPass, numel(tests), ...
        ternary(ok, '', sprintf('，%d 个出错', numel(tests)-nPass)));
if ~ok; error('runAllTests:fail', '%d 个测试未通过', numel(tests)-nPass); end
end

function s = ternary(c, a, b); if c; s = a; else; s = b; end; end
