function testP5Triggers()
% testP5Triggers  The P5 additions to skipRun and to the setup, by identities
% that must hold exactly.
%
%   1  P4 UNCHANGED: with every new option at its default, 'H' reproduces the
%      saved P4 performance run step for step (design checksums, bit for bit)
%   2  a trigger that always fires turns HT into F: margin = +Inf, drift = 0 and
%      endgame kappa = +Inf each give a trajectory bit-identical to F
%   3  with every trigger off, HT keeps the registered schedule
%   4  the Taylor value at a skipped step is dp_j + g_dp,j'(rho_k - rho_j)
%   5  flowScale: the flow field and dp scale exactly with the flow rate (Stokes is
%      linear), and flowScale = 1 changes nothing

fprintf('\n=== testP5Triggers ===\n');
pass = true;
% the P4 runs compared against in check 1 were recorded with 3 threads, and
% bit-identity of sparse solves holds only at a fixed thread count
nThr = maxNumCompThreads(3);
restoreThr = onCleanup(@() maxNumCompThreads(nThr));
o  = reference_case(96);
FE = abSetupThermofluid(o);
L = load(fullfile('results','P3','initial_designs.mat'));
x0 = L.I.I2;

%% 1. P4 unchanged
P4 = load(fullfile('results','P4','perf_I2_H.mat'));
Rh = skipRun(x0, FE, o, struct('method','H','maxIter',60,'checkpoints',[],'verbose',0,'label','t'));
ok1 = isequal(Rh.hist.xsum, P4.R.hist.xsum(1:60,:)) && isequal(Rh.hist.gp, P4.R.hist.gp(1:60));
fprintf('  默认选项下 H 与 P4 已存的性能运行逐位相同（60 步）：%s\n', vd(ok1));
pass = pass && ok1;

%% 2. always-firing triggers == F
base = struct('maxIter',30,'checkpoints',[],'verbose',0,'label','t');
Rf = skipRun(x0, FE, o, setfield(base, 'method', 'F'));
t1 = base; t1.method = 'HT'; t1.trig = struct('margin', Inf);
t2 = base; t2.method = 'HT'; t2.trig = struct('drift', 0);
t3 = base; t3.method = 'HT'; t3.trig = struct('kkt', Inf);
R1 = skipRun(x0, FE, o, t1);  R2 = skipRun(x0, FE, o, t2);  R3 = skipRun(x0, FE, o, t3);
ok2 = isequal(R1.hist.xsum, Rf.hist.xsum) && isequal(R2.hist.xsum, Rf.hist.xsum) && ...
      isequal(R3.hist.xsum, Rf.hist.xsum) && all(R1.hist.isTrue) && all(R3.hist.isTrue);
fprintf('  总是触发的余量 / 漂移 / 收尾，与 F 逐位相同（30 步），触发计数 %s / %s / %s：%s\n', ...
        mat2str(R1.nTrig), mat2str(R2.nTrig), mat2str(R3.nTrig), vd(ok2));
pass = pass && ok2;

%% 3 + 4. schedule and the Taylor value
t4 = base; t4.method = 'HT'; t4.warmup = 4; t4.period = 3; t4.maxIter = 12;
R4 = skipRun(x0, FE, o, t4);
kk = (1:12).';
ok3 = isequal(R4.hist.isTrue, kk <= 4 | mod(kk - 4, 3) == 0) && isequal(R4.nTrig, [0 0 0]);
% rebuild the Taylor value at the first skipped step (k = 5) from the true step k = 4
xs4 = replay(x0, FE, o, t4, 4);                 % design at k = 4 (true) and k = 5
E4 = evalDesign(xs4{1}, FE, o);
r5 = abFilter(setPassive(xs4{2}, FE), FE);
dpT = E4.dp + E4.gdr.'*(r5(:) - E4.rho(:));
ok4 = abs(R4.hist.dp(5) - dpT) <= 1e-12*abs(dpT);
fprintf('  触发全关时调度正确：%s | 第一个跳过步的压降值 = 上一真实步的一阶泰勒值（相对差 %.1e）：%s\n', ...
        vd(ok3), abs(R4.hist.dp(5) - dpT)/abs(dpT), vd(ok4));
pass = pass && ok3 && ok4;

%% 5. flowScale
o2 = o;  o2.flowScale = 2;  FE2 = abSetupThermofluid(o2);
o1 = o;  o1.flowScale = 1;  FE1 = abSetupThermofluid(o1);
xr = setPassive(min(0.9, max(0.1, 0.35 + 0.2*sin((1:FE.NEL).'))), FE);
rho = abFilter(xr, FE);
[~, ~, dpA, ~, ~, UA] = physThermofluidSens(rho, FE);
[~, ~, dpB, ~, ~, UB] = physThermofluidSens(rho, FE2);
[~, ~, dp1] = physThermofluidSens(rho, FE1);
ok5 = abs(dpB - 2*dpA) <= 1e-10*abs(dpA) && norm(UB(1:3:end) - 2*UA(1:3:end)) <= 1e-10*norm(UA(1:3:end)) && ...
      dp1 == dpA;
fprintf('  流量 ×2：dp 与速度严格 ×2（相对差 %.1e）；flowScale = 1 与原设置逐位相同：%s\n', ...
        abs(dpB - 2*dpA)/abs(dpA), vd(ok5));
pass = pass && ok5;

fprintf('=== %s ===\n\n', tern(pass, 'ALL PASS', 'FAIL'));
if ~pass; error('testP5Triggers:fail', 'P5 触发与流量缩放检验未通过'); end
end

function xs = replay(x0, FE, o, opt, kTrue)
% the designs at iterations kTrue and kTrue+1 of the same run, re-created by
% running it for kTrue and kTrue+1 steps (deterministic)
opt.maxIter = kTrue;      Ra = skipRun(x0, FE, o, opt);
opt.maxIter = kTrue + 1;  Rb = skipRun(x0, FE, o, opt);
% the design used AT iteration k is the one checksummed at k; skipRun returns the
% design after the last update, i.e. the design at k = maxIter + 1
opt.maxIter = kTrue - 1;  Rc = skipRun(x0, FE, o, opt);
xs = {Rc.xFinal, Ra.xFinal};
assert(isequal(Rb.hist.xsum(1:kTrue,:), Ra.hist.xsum), 'replay');
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = '**FAIL**'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
