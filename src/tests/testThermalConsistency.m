function testThermalConsistency()
% testThermalConsistency  physThermofluid (crispSolve, nsThermo) and
% physThermofluidSens (the optimiser) each assemble the energy operator.
%
%   1. EQUIVALENCE.  Given the SAME flow state they must return bit-identical J
%      and T, in both advection forms.  No other test notices an edit made to
%      only one of the two copies.
%   2. TWO-SIDED.  With the advection forms crossed the same comparison must
%      report a difference, so check 1 cannot pass vacuously.

fprintf('\n=== testThermalConsistency ===\n');
[FE, designs, names] = snapshotDesigns('volume');
FEa = FE;  FEa.advForm = 'adv';
FEc = FE;  FEc.advForm = 'cons';
pass = true;
for i = 1:numel(designs)
    [Ja, ~, ~, ~, Ta, Ua] = physThermofluidSens(designs{i}, FEa);
    [Jc, ~, ~, ~, Tc, Uc] = physThermofluidSens(designs{i}, FEc);
    [Ja1, Ta1] = physThermofluid(designs{i}, FEa, Ua);
    [Jc1, Tc1] = physThermofluid(designs{i}, FEc, Uc);
    same = isequal(Ja1, Ja) && isequal(Ta1, Ta) && isequal(Jc1, Jc) && isequal(Tc1, Tc);
    [~, Tx] = physThermofluid(designs{i}, FEa, Uc);          % forms crossed
    differs = ~isequal(Tx, Tc);
    fprintf('  %-8s 1 同一流场下 J、T 逐位相同（adv、cons）：%d   2 形式交叉后不同：%d\n', ...
            names{i}, same, differs);
    pass = pass && same && differs;
end
assert(pass, 'testThermalConsistency:fail', '两份热算子不一致，或交叉检验没有发现差异');
end
