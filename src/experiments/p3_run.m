function R = p3_run(label, varargin)
% p3_run  One P3 full-order optimisation from a frozen paired initial design,
% followed by the registered finishing steps: polish if C1 fails, P1 gates on
% the final design, crisp re-analysis on 96x48 and 192x96.
%
%   R = p3_run('I1')          % I1 uniform | I2 straight | I3 raised | I4 branch
%   R = p3_run('I1', 'maxIter', 1000)
%
%   Registered protocol: docs/preregistration.md, P3 (2026-09-19 09:37:23).
%   Output: results/P3/run_<label>.mat

p = inputParser;
p.addParameter('maxIter', 1000);
p.addParameter('outDir', fullfile('results','P3'));
p.addParameter('verbose', 50);
p.parse(varargin{:}); q = p.Results;

o   = reference_case(96);
FE  = abSetupThermofluid(o);
FEf = abSetupThermofluid(reference_case(192));
L = load(fullfile(q.outDir, 'initial_designs.mat'));
x0 = L.I.(label);

fprintf('\n########## P3 · 全求解 %s ##########\n', label);
fprintf('预算 %d 次真实求解；C1 可行 ≤ 1e-3 · C2 最近 10 步 rms ≤ 1e-3 · C3 ε_KKT ≤ 1e-2\n', q.maxIter);
opt = struct('maxIter', q.maxIter, 'label', label, 'verbose', q.verbose);
R = fullOrderRun(x0, FE, o, opt);

% ---- 1. polish only if the final iterate is not feasible (registered) ----
R.polish = struct('used', false, 'nPol', 0, 'ok', true);
xF = R.x;
if max(R.final.g) > 1e-3
    [xF, ~, out] = polishToFeasible(R.x, R.mmaState, FE, o, R.opt.mma, 50, 1e-3, 1);
    R.polish = out;  R.polish.used = true;
    fprintf('  打磨：%d 次真实求解，%s，终值 g [%+.3e %+.3e]\n', out.nPol, ...
            tern(out.ok, '达到可行', '**未达到可行**'), out.cV, out.cDp);
end
EF = evalDesign(xF, FE, o, true);
R.xFinal = xF;  R.rhoFinal = EF.rho;
R.finalEval = struct('J',EF.J,'dp',EF.dp,'V',EF.V,'g',EF.g,'grey',EF.grey);
R.nSolveTotal = R.nSolve + R.polish.nPol;

% ---- 2. P1 gates on the final design ----
[~, ~, ~, D] = physThermofluid(EF.rho, FE);
Qin = (2/3)*(FE.nely*FE.h/3);
R.gates = struct('mass', abs(D.massImbalance)/Qin, 'heat', D.heatImbalancePhys, ...
                 'backflow', D.backflowFrac, 'outletMinUn', D.outletMinUn, ...
                 'PeMax', D.PeElemMax, 'TmaxHeat', D.TmaxHeat, 'Tmax', D.Tmax);
R.gates.pass = R.gates.mass <= 1e-6 && abs(R.gates.heat) <= 0.01;
fprintf('  P1 门槛：质量 %.1e  热收支 %+.1e  回流 %.0f%%  单元 Pe 最大 %.3f%s  -> %s\n', ...
        R.gates.mass, R.gates.heat, 100*R.gates.backflow, R.gates.PeMax, ...
        tern(R.gates.PeMax > 1, '（> 1：SUPG 关闭的前提失效）', ''), tern(R.gates.pass, 'PASS', '**FAIL**'));

% ---- 3. crisp re-analysis (0.5 primary; volume-preserving only if g_V fails) ----
C = crispReanalysis(EF.rho, FE, FEf, o);
R.crisp = C;
R.crispVol = [];
if C.gV > 1e-3
    R.crispVol = crispReanalysis(EF.rho, FE, FEf, o, 'vol');
end
R.G3 = C.gV <= 1e-3 && C.fine.gp <= 1e-3;
fprintf(['  清晰复算（0.5）：V %.4f (g_V %+.2e) | 96: J %.5f dp %.2f | 192: J %.5f dp %.2f (g_p %+.2e) ' ...
         '| ΔJ(表示-清晰192) %+.2f%%  Δdp %+.2f%%  -> G3 %s\n'], C.V, C.gV, C.coarse.J, C.coarse.dp, ...
        C.fine.J, C.fine.dp, C.fine.gp, 100*(EF.J - C.fine.J)/C.fine.J, ...
        100*(EF.dp - C.fine.dp)/C.fine.dp, tern(R.G3, 'PASS', '**FAIL**'));
if ~isempty(R.crispVol)
    Cv = R.crispVol;
    fprintf('  保体积阈值（登记的补救）：thr %.3f V %.4f (g_V %+.2e) | 192: J %.5f dp %.2f (g_p %+.2e)\n', ...
            Cv.thr, Cv.V, Cv.gV, Cv.fine.J, Cv.fine.dp, Cv.fine.gp);
end

% ---- provenance ----
src = {'fullOrderRun','evalDesign','kktResidual','mmaStep','polishToFeasible', ...
       'physThermofluidSens','physThermofluid','brinkmanAssembly','abFilter','abFilterGrad', ...
       'setPassive','crispSolve','crispReanalysis','abSetupThermofluid','reference_case'};
R.provenance = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, ...
                      'threads', maxNumCompThreads, ...
                      'files', {src}, 'sha256', {cellfun(@(f) fileSha256(which(f)), src, 'uni', 0)});
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
save(fullfile(q.outDir, sprintf('run_%s.mat', label)), 'R');
fprintf('  saved -> %s\n\n', fullfile(q.outDir, sprintf('run_%s.mat', label)));
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
