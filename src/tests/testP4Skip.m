function testP4Skip()
% testP4Skip  The P4 skipping loop, checked against things that must hold exactly.
%
%   1  'F' in skipRun reproduces fullOrderRun bit for bit (the new loop did not
%      change the reference method)
%   2  NO LEAKAGE: a diagnostic run -- which also computes the truth at every
%      skipped step -- follows EXACTLY the same design trajectory as the
%      performance run.  If any predicted quantity had seen the current truth,
%      the trajectories would differ.
%   3  at a skipped step everything that depends on the design alone is exact:
%      g_V and its gradient equal those of the full evaluation, bit for bit
%   4  route A': dp and g_dp at a skipped step equal the truth (flow solved
%      exactly); only the objective sensitivity is predicted
%   5  the schedule: true solves exactly at k <= warmup and every period-th step

fprintf('\n=== testP4Skip ===\n');
pass = true;
o  = reference_case(96);
FE = abSetupThermofluid(o);
L = load(fullfile('results','P3','initial_designs.mat'));
x0 = L.I.I2;                                           % straight channel

%% 1. F == fullOrderRun
Rf = fullOrderRun(x0, FE, o, struct('maxIter',12,'verbose',0,'label','t'));
Rs = skipRun(x0, FE, o, struct('method','F','maxIter',12,'checkpoints',[],'verbose',0,'label','t'));
ok1 = isequal(Rf.hist.J, Rs.hist.J) && isequal(Rf.hist.gV, Rs.hist.gV) && ...
      isequal(Rf.hist.gp, Rs.hist.gp) && isequal(Rf.hist.stepRms, Rs.hist.stepRms) && ...
      isequal(Rf.hist.kkt, Rs.hist.kkt);
fprintf('  F 与 fullOrderRun 逐位相同（12 步的 J、g、步长、KKT）：%s\n', vd(ok1));
pass = pass && ok1;

%% 2 + 5. no leakage, schedule
opt = struct('method','L','warmup',4,'period',3,'maxIter',16,'checkpoints',[],'verbose',0,'label','t');
Rp = skipRun(x0, FE, o, opt);
opt.diag = true;
Rd = skipRun(x0, FE, o, opt);
ok2 = isequal(Rp.hist.xsum, Rd.hist.xsum) && isequal(Rp.hist.gp, Rd.hist.gp);
kk = (1:16).';
ok5 = isequal(Rp.hist.isTrue, kk <= 4 | mod(kk - 4, 3) == 0);
nErr = nnz(~isnan(Rd.hist.err.cosJ));
fprintf('  诊断运行与性能运行轨迹逐位相同（16 步，诊断记录 %d 个误差点）：%s | 调度正确：%s\n', ...
        nErr, vd(ok2), vd(ok5));
pass = pass && ok2 && ok5 && nErr > 0;

%% 3. design-only quantities exact at a skipped step
rng(5,'twister');
xr = setPassive(min(0.9, max(0.1, 0.35 + 0.2*randn(FE.NEL,1))), FE);
Et = evalDesign(xr, FE, o);
pred = struct('gJ', Et.gJr, 'gdp', Et.gdr, 'dp', Et.dp);    % a perfect "prediction"
Ep = evalPredicted(xr, FE, o, pred, false);
ok3 = Ep.g(1) == Et.g(1) && isequal(Ep.dg(1,:), Et.dg(1,:)) && ...
      isequal(Ep.df0, Et.df0) && isequal(Ep.dg(2,:), Et.dg(2,:)) && isnan(Ep.J);
fprintf('  跳过步上 g_V 及其梯度精确；给定真值时预测链与真实链逐位相同；J 值为 NaN：%s\n', vd(ok3));
pass = pass && ok3;

%% 4. route A'
predBad = struct('gJ', Et.gJr, 'gdp', 0*Et.gdr, 'dp', 1e9);   % deliberately wrong dp parts
Ea = evalPredicted(xr, FE, o, predBad, true);
ok4 = abs(Ea.dp - Et.dp) <= 1e-9*abs(Et.dp) && ...
      norm(Ea.dg(2,:) - Et.dg(2,:)) <= 1e-9*norm(Et.dg(2,:));
fprintf('  A′：跳过步上 dp 与 g_dp 取自流场精确求解，与真值一致（相对差 %.1e），不读预测值：%s\n', ...
        abs(Ea.dp - Et.dp)/abs(Et.dp), vd(ok4));
pass = pass && ok4;

fprintf('=== %s ===\n\n', tern(pass, 'ALL PASS', 'FAIL'));
if ~pass; error('testP4Skip:fail', 'P4 跳步循环检验未通过'); end
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = '**FAIL**'; end;  end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
