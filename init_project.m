function init_project()
% init_project  Put this project's src/ on the MATLAB path and print what is in it.
%
%   Constant-property forced-convection thermofluid topology optimisation,
%   per the v1.0 plan (docs/problem_definition.md).  Code was ported from the
%   frozen Thermofluid project; docs/port_manifest.tsv lists every ported file
%   with its source hash, and docs/freeze_Thermofluid_2026-09-15.json freezes the
%   whole source project.  Nothing here reads from the old project at run time.
%
%   The banner below lists only what exists and says what state it is in.  The
%   inherited banner still read "to be written" for files that had been written
%   long before; a status line that is not true is worse than none.

here = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(here, 'src')));
addpath(fullfile(here, 'configs'));
v = strtrim(fileread(fullfile(here,'VERSION')));
fprintf('\nthermofluid-forced v%s 〔Claude〕   (%s)\n', v, here);
fprintf('  src/core      abFilter · abFilterGrad · setPassive · predictors · fileSha256\n');
fprintf('  src/physics   abSetupStokes（原样）· abSetupThermofluid（体积热源、固定区域）\n');
fprintf('                physThermofluid（状态+诊断）· physThermofluidSens（伴随，含 flowdp 模式）\n');
fprintf('                brinkmanAssembly · crispSolve（显式无滑移复算）\n');
fprintf('  src/opt       evalDesign（唯一求值链）· evalPredicted（跳过步）· mmaStep（v1.4）· polishToFeasible\n');
fprintf('  src/loop      fullOrderRun（P3）· skipRun（P4/P5 跳步与触发）· kktResidual · simpleChannel · crispReanalysis\n');
fprintf('  src/experiments  p0_* · p1_* · p2_* · p3_* · p4_perf/diag/report · p5_cells/problem/tune/run/report · p6_fig_setup\n');
fprintf('                   n1_*–n9_*（N/G 线）· ns_s1_verify · ns_v5_diag · ns_gate0 · ns_gate0_report（S 线）\n');
fprintf('                   r3_dataset（S-3 数据）· r3_gate（S-5 关口）· r1r2_support（R1-1、R2-c）（R3 线）\n');
fprintf('  src/ns        nsSolve（牛顿/弦，计次计时）· nsConvection · nsThermo · nsFlow · nsCellRe · nsLoadFrames\n');
fprintf('  src/r3        r3Problem（参数 → 问题）· r3Samples · r3Run · r3Feasibility · r3Shift · r3Norm\n');
fprintf('                r3Database · r3Starts（C0–C3）· r3U1（修复，20 次求解）· r3GateReport\n');
fprintf('  tools         make_evidence_index（运行索引与图表清单）· make_manifest.sh（全量哈希）\n');
fprintf('  src/tests     runAllTests 列出全部测试\n');
fprintf('  configs       reference_case（冻结的问题定义）\n\n');
end
