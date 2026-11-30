function testPortRegression()
% testPortRegression  Does the ported physics still compute what the frozen
% Thermofluid project computed?
%
%   Everything this project reuses rests on this.  In legacy 'wall' mode the
%   setup builds the old problem; the ported physThermofluidSens -- now reading
%   J and dp from the vectors FE.cObj and FE.cp instead of hard-coded node lists
%   -- must reproduce the snapshot recorded with the OLD code on the same three
%   designs.
%
%   EXPECTED DIFFERENCES, STATED BEFORE LOOKING.  The gradient, dp, its gradient,
%   T and U are computed by the same operations in the same order, so they must
%   be BIT-IDENTICAL.  J alone changes form: mean(T(objNodes)) became cObj'*T, a
%   dot product over all nodes with zeros elsewhere, whose rounding differs from
%   sum-then-divide.  So J may differ, but only at round-off: <= 1e-14 relative.
%   Any difference beyond that, or any difference at all in the others, fails.

fprintf('\n=== testPortRegression（移植回归：旧定义下须复现冻结项目的快照）===\n');
% THREAD COUNT.  Bit-identity of a sparse direct solve holds only at a fixed
% number of computational threads: the snapshot was recorded with this machine's
% default, 12, and the same code with 3 threads differs at round-off (1e-12 in U)
% -- which failed this test once (2026-09-19) although no code had changed.
nThr = maxNumCompThreads(12);
restoreThr = onCleanup(@() maxNumCompThreads(nThr));
snap = fullfile('results','regression','phys_snapshot_Thermofluid.mat');
assert(exist(snap,'file') == 2, '缺少冻结快照 %s', snap);
S = load(snap);
[FE, designs, names] = snapshotDesigns('wall');
assert(~any(FE.passiveSolid | FE.passiveFluid), '旧模式不应有被动区');

pass = true;
for i = 1:numel(designs)
    [J, g, dp, gdp, T, U] = physThermofluidSens(designs{i}, FE);
    r = S.S(i);
    assert(strcmp(r.name, names{i}), '快照顺序不符');
    dJ = abs(J - r.J)/abs(r.J);
    same = isequal(g, r.g) && isequal(dp, r.dp) && isequal(gdp, r.gdp) && ...
           isequal(T, r.T) && isequal(U, r.U);
    ok = same && dJ <= 1e-14;
    fprintf('  %-8s  J 相对差 %.1e（容许 ≤1e-14）  g/dp/g_dp/T/U 逐位相同：%s   %s\n', ...
            names{i}, dJ, tf(same), tf(ok));
    if ~same
        fprintf('     最大差：g %.1e  dp %.1e  gdp %.1e  T %.1e  U %.1e\n', ...
                max(abs(g(:)-r.g(:))), abs(dp-r.dp), max(abs(gdp(:)-r.gdp(:))), ...
                max(abs(T-r.T)), max(abs(U-r.U)));
    end
    pass = pass && ok;
end
fprintf('  快照源码哈希 %s…（冻结项目的 physThermofluidSens）\n', S.srcHash(1:16));
fprintf('\n=== %s ===\n\n', tern(pass,'ALL PASS','FAIL'));
if ~pass; error('testPortRegression:fail','移植后的物理与冻结项目不一致'); end
end

function s = tf(b); if b; s = '是'; else; s = '否'; end; end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
