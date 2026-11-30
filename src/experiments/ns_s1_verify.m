function R = ns_s1_verify(varargin)
% ns_s1_verify  S line, stage S1: the registered verification V1-V10 of the
% Navier-Stokes-Brinkman forward solver, and the per-step cost T_rest.
%
%   R = ns_s1_verify                   % everything, 3 threads
%   R = ns_s1_verify('only', {'V4'})   % a subset (development only)
%
%   Criteria: docs/preregistration.md, "S 线" (2026-10-08 23:44:00) and the V3
%   amendment (23:53:14).  Nothing here chooses a threshold; every number below
%   is printed together with the registered limit it is judged against.
%
%   Designs: f1 / f20 / f240 = frames 1, 20, 240 of I1's D-off sequence (grey,
%   intermediate, final), 96x48; P1's straight and curved channels (nsP1Design).
%   rho_f = 9 Re_D (Q = 1/9, mu = 1).
%
%   Output: results/ns/S1_verify.mat (struct R), results/ns/S1_verify.json
%   (verdicts and the numbers they rest on).

p = inputParser;
p.addParameter('only', {});
p.addParameter('threads', 3);
p.addParameter('outDir', fullfile('results','ns'));
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
doV = @(v) isempty(q.only) || any(strcmp(q.only, v));

ReList = [0.37 1.59 15.7];  ReT = 15.7;
o  = reference_case(96);  FE = abSetupThermofluid(o);
Fr = nsLoadFrames('I1');
F  = {reshape(Fr(:,1),FE.nely,FE.nelx), reshape(Fr(:,20),FE.nely,FE.nelx), reshape(Fr(:,240),FE.nely,FE.nelx)};
fn = {'f1','f20','f240'};
R = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'threads', q.threads, ...
           'version', strtrim(fileread('VERSION')), 'ReList', ReList);
fprintf('\n########## S1 · NS 正向求解器验证（%s，%d 线程）##########\n', R.date, q.threads);

%% ===================== V1  Re -> 0 =====================================
if doV('V1')
    fprintf('\n=== V1  Re → 0 ===\n');
    V = struct('design',fn,'ea',[],'edp',[],'b1',[],'b1r',[],'b1it',[],'rv',[],'rp',[]);
    for i = 1:3
        rho = F{i};
        [~,~,dpS,~,~,US] = physThermofluidSens(rho, FE, 'flowdp');
        FE.rhoF = 0;      [Un, Sn] = nsSolve(rho, FE);
        V(i).ea = blockDiff(Un, US);  V(i).edp = abs(Sn.dp - dpS)/abs(dpS);
        FE.rhoF = 1e-12;  [~, Sb] = nsSolve(rho, FE);
        V(i).b1r = Sb.rHist(2);  V(i).b1it = Sb.nIt;
        V(i).b1 = Sb.converged && Sb.nIt == 2 && Sb.rHist(2) <= 1e-10;
        FE.rhoF = 1e-5;   U5 = nsFlow(rho, FE);
        FE.rhoF = 1e-6;   U6 = nsFlow(rho, FE);
        [dv5, dp5] = blockNorms(U5 - US);  [dv6, dp6] = blockNorms(U6 - US);
        V(i).rv = dv5/dv6;  V(i).rp = dp5/dp6;
        fprintf(['  %-5s (a) ρ_f=0 分块相对差 %.1e、压降 %.1e（≤1e-12）| (b1) ρ_f=1e-12 第1步后 r=%.1e、共 %d 次 | ' ...
                 '(b2) |U(1e-5)-U_St|/|U(1e-6)-U_St| 速度 %.4f 压力 %.4f（[9,11]）\n'], ...
                fn{i}, V(i).ea, V(i).edp, V(i).b1r, V(i).b1it, V(i).rv, V(i).rp);
    end
    ok = all([V.ea] <= 1e-12) && all([V.edp] <= 1e-12) && all([V.b1]) && ...
         all([V.rv] >= 9 & [V.rv] <= 11) && all([V.rp] >= 9 & [V.rp] <= 11);
    R.V1 = struct('rows', V, 'pass', ok);  verdict('V1', ok);
end

%% ===================== V2  Jacobian Taylor =============================
if doV('V2')
    fprintf('\n=== V2  雅可比 Taylor（ρ_f = %.1f）===\n', 9*ReT);
    FE.rhoF = 9*ReT;  ep = 10.^-(1:6);
    rng(1, 'twister');
    rows = struct('design',{},'dir',{},'slope',{},'slopeDrop',{},'e',{},'eDrop',{});
    for i = 1:2
        rho = F{i};
        A = brinkmanAssembly(rho, FE);  A = (A+A')/2;
        [~,~,~,~,~,U] = physThermofluidSens(rho, FE, 'flowdp');
        for d = 1:2
            W = randDir(U, FE);
            [s2, e2] = taylor(A, U, W, FE, ep, false);
            [s1, e1] = taylor(A, U, W, FE, ep, true);
            rows(end+1) = struct('design',fn{i},'dir',d,'slope',s2,'slopeDrop',s1,'e',e2,'eDrop',e1); %#ok<AGROW>
            fprintf('  %-5s 方向 %d：斜率 %.3f（[1.9,2.1]）| 去掉 c(du,u) 后 %.3f（[0.9,1.1]）| 余项 %s\n', ...
                    fn{i}, d, s2, s1, sprintf('%.1e ', e2));
        end
    end
    ok = all([rows.slope] >= 1.9 & [rows.slope] <= 2.1) && all([rows.slopeDrop] >= 0.9 & [rows.slopeDrop] <= 1.1);
    R.V2 = struct('rows', rows, 'eps', ep, 'pass', ok);  verdict('V2', ok);
end

%% ===================== V3  quadratic convergence =======================
if doV('V3')
    fprintf('\n=== V3  牛顿二次收敛（从提升初值；截断 = 100 × 该设计 Stokes 直接求解残差，更正 23:53:14）===\n');
    rows = struct('Re',{},'design',{},'rFloor',{},'rHist',{},'lam',{},'q',{},'qLiteral',{},'measurable',{});
    for Re = ReList
        FE.rhoF = 9*Re;
        for i = 1:3
            rho = F{i};
            [~, S] = nsSolve(rho, FE);
            rf = stokesFloor(rho, FE);
            qa = orderEst(S.rHist, S.lamHist, 100*rf);
            ql = orderEst(S.rHist, S.lamHist, 1e-13);
            rows(end+1) = struct('Re',Re,'design',fn{i},'rFloor',rf,'rHist',S.rHist,'lam',S.lamHist, ...
                                 'q',qa,'qLiteral',ql,'measurable',~isnan(qa)); %#ok<AGROW>
            fprintf('  Re %5.2f %-5s 地板 %.1e | r: %s| λ: %s| 阶 %.2f（原文截断 1e-13 时 %.2f）\n', ...
                    Re, fn{i}, rf, sprintf('%.1e ', S.rHist), sprintf('%g ', S.lamHist), qa, ql);
        end
    end
    m = [rows.measurable];
    perRe = arrayfun(@(r) any(m & [rows.Re] == r), ReList);
    ok = all([rows(m).q] >= 1.8) && all(perRe);
    R.V3 = struct('rows', rows, 'pass', ok);  verdict('V3', ok);
end

%% ===================== V4  Kovasznay ===================================
if doV('V4')
    fprintf('\n=== V4  Kovasznay 流（Re_K = 40，α = 0）===\n');
    ns = [12 24 48 96];  eu = zeros(size(ns));  epr = eu;  its = eu;
    for k = 1:numel(ns)
        [eu(k), epr(k), S] = kovasznay(ns(k), 40);  its(k) = S.nIt;
        fprintf('  %3d×%-3d 速度 L2 误差 %.4e，压力 L2 误差（去均值）%.4e，牛顿 %d 次\n', ns(k), ns(k), eu(k), epr(k), its(k));
    end
    ord = log(eu(1:end-1)./eu(2:end))/log(2);  ordp = log(epr(1:end-1)./epr(2:end))/log(2);
    fprintf('  速度误差阶 %s（最细一对须 ≥ 1.8）；压力误差阶 %s（只报告）\n', sprintf('%.3f ', ord), sprintf('%.3f ', ordp));
    ok = ord(end) >= 1.8;
    R.V4 = struct('n', ns, 'eu', eu, 'ep', epr, 'order', ord, 'orderP', ordp, 'nIt', its, 'pass', ok);  verdict('V4', ok);
end

%% ===================== V5  straight channel, explicit no-slip ===========
if doV('V5')
    fprintf('\n=== V5  直通道（锐边、显式无滑移），96×48 ===\n');
    rs = nsP1Design(FE, 'straight', false);
    FE.rhoF = 0;       [~,~,~,~,dpSt] = crispSolve(rs, FE);
    FE.rhoF = 9*ReT;   [~,~,~,~,dpNs] = crispSolve(rs, FE, @(r,F2) nsFlow(r, F2, struct('init','stokes')));
    rel = abs(dpNs - dpSt)/dpSt;
    fprintf('  Stokes 压降 %.6f，NS（Re %.1f）%.6f，相对差 %.2e（≤ 1e-3）\n', dpSt, ReT, dpNs, rel);
    ok = rel <= 1e-3;
    R.V5 = struct('dpStokes', dpSt, 'dpNS', dpNs, 'rel', rel, 'pass', ok);  verdict('V5', ok);
end

%% ===================== V6  conservation =================================
if doV('V6')
    fprintf('\n=== V6  守恒（Re %.1f）===\n', ReT);
    FE.rhoF = 9*ReT;
    rows = struct('design',{},'mass',{},'heat',{});
    for i = 1:3
        [~,~,U,D] = nsThermo(F{i}, FE, struct('init','stokes'));
        rows(end+1) = struct('design',fn{i},'mass',abs(D.massImbalance)/inflow(U,FE),'heat',abs(D.heatImbalancePhys)); %#ok<AGROW>
    end
    rs = nsP1Design(FE, 'straight', false);
    [~,~,U,D] = crispSolve(rs, FE, @(r,F2) nsFlow(r, F2, struct('init','stokes')));
    rows(end+1) = struct('design','straight-noslip','mass',abs(D.massImbalance)/inflow(U,FE),'heat',abs(D.heatImbalancePhys));
    for i = 1:numel(rows)
        fprintf('  %-16s 质量 %.2e（≤1e-12）热收支 %.2e（≤1e-12）\n', rows(i).design, rows(i).mass, rows(i).heat);
    end
    ok = all([rows.mass] <= 1e-12) && all([rows.heat] <= 1e-12);
    R.V6 = struct('rows', rows, 'pass', ok);  verdict('V6', ok);
end

%% ===================== V7  mesh study ===================================
if doV('V7')
    fprintf('\n=== V7  网格研究（P1 的滤波直通道、弯通道，Re %.1f）===\n', ReT);
    meshes = [96 144 192];
    M = meshStudy(meshes, ReT);
    ok = M.ok;
    if ~ok
        fprintf('  最细两档未达 1%%：按登记加 288×144 再判\n');
        M = meshStudy([meshes 288], ReT);  ok = M.ok;
    end
    R.V7 = M;  R.V7.pass = ok;  verdict('V7', ok);
end

%% ===================== V8  cell Re rule =================================
if doV('V8')
    fprintf('\n=== V8  单元 Re 规则（D-off 每第 10 帧 + 末帧）===\n');
    starts = {'I1','I2','I3','I4'};
    V = struct('Re',{},'max96',{},'max192',{},'mesh',{},'arg96',{});
    S96 = {};  idx = {};
    for s = 1:4
        Rs = nsLoadFrames(starts{s});  nF = size(Rs,2);
        idx{s} = unique([10:10:nF, nF]);  S96{s} = Rs(:, idx{s}); %#ok<AGROW>
    end
    FE192 = [];
    for Re = ReList
        FE.rhoF = 9*Re;  mx = 0;  arg = '';
        for s = 1:4
            for j = 1:numel(idx{s})
                rho = reshape(S96{s}(:,j), FE.nely, FE.nelx);
                U = nsFlow(rho, FE, struct('init','stokes'));
                r = nsCellRe(U, rho, FE);
                if r > mx; mx = r; arg = sprintf('%s 第 %d 帧', starts{s}, idx{s}(j)); end
            end
        end
        m192 = NaN;  mesh = 96;
        if mx > 1
            if isempty(FE192); FE192 = abSetupThermofluid(reference_case(192)); end
            FE192.rhoF = 9*Re;  m192 = 0;
            for s = 1:4
                for j = 1:numel(idx{s})
                    rho = kron(reshape(S96{s}(:,j), FE.nely, FE.nelx), ones(2));
                    U = nsFlow(rho, FE192, struct('init','stokes'));
                    m192 = max(m192, nsCellRe(U, rho, FE192));
                end
            end
            if m192 <= 1; mesh = 192; else; mesh = NaN; end
        end
        V(end+1) = struct('Re',Re,'max96',mx,'max192',m192,'mesh',mesh,'arg96',arg); %#ok<AGROW>
        fprintf('  Re %5.2f：96×48 上最大 Re_h = %.3f（%s）| 192×96 上 %s → 重放网格 %s\n', Re, mx, arg, ...
                num2str(m192, '%.3f'), num2str(mesh));
    end
    ok = all(~isnan([V.mesh]));
    R.V8 = struct('rows', V, 'frames', {idx}, 'pass', ok);  verdict('V8', ok);
end

%% ===================== V9  Brinkman wall at Re 15.7 ====================
if doV('V9')
    fprintf('\n=== V9  Brinkman 壁面（P1.4 规则，Re %.1f，α_max = %.0e）===\n', ReT, o.alphaMax);
    [rows, ok] = alphaCheck(o, ReT);
    if ~ok
        fprintf('  不满足 → 按登记在 α_max = 1e7 上重做\n');
        o7 = o;  o7.alphaMax = 1e7;  o7.alphaMin = 1e7*1e-8;
        [rows7, ok7] = alphaCheck(o7, ReT);
        R.V9b = struct('rows', rows7, 'pass', ok7, 'alphaMax', 1e7);
    end
    R.V9 = struct('rows', rows, 'pass', ok, 'alphaMax', o.alphaMax);  verdict('V9', ok);
end

%% ===================== V10  inertia vs the Stokes results ==============
if doV('V10')
    fprintf('\n=== V10  惯性对现有结论的影响（只报告）===\n');
    R.V10 = inertiaReport([0 ReList]);
end

%% ===================== T_rest ===========================================
if doV('Trest')
    fprintf('\n=== T_rest（流动以外的每步耗时，%d 线程）===\n', q.threads);
    R.Trest96  = measureTrest(96, 1.59);
    R.Trest192 = measureTrest(192, ReT);
end

%% ---------- save ----------
vs = {'V1','V2','V3','V4','V5','V6','V7','V8','V9'};
summ = struct();
for k = 1:numel(vs)
    if isfield(R, vs{k}); summ.(vs{k}) = R.(vs{k}).pass; end
end
R.summary = summ;
tag = '';  if ~isempty(q.only); tag = ['_' strjoin(q.only,'_')]; end
src = {'nsSolve','nsConvection','nsQuad','nsThermo','nsCellRe','nsFlow','nsLoadFrames','nsP1Design', ...
       'physThermofluid','physThermofluidSens','brinkmanAssembly','crispSolve','abSetupStokes','ns_s1_verify'};
R.provenance = struct('files',{src},'sha256',{cellfun(@(f) fileSha256(which(f)), src,'uni',0)}, ...
                      'matlab', version);
save(fullfile(q.outDir, ['S1_verify' tag '.mat']), 'R');
fid = fopen(fullfile(q.outDir, ['S1_verify' tag '.json']), 'w');  fwrite(fid, jsonencode(rmfieldIf(R)));  fclose(fid);
fprintf('\n---- S1 判定 ----\n');
fn2 = fieldnames(summ);
for k = 1:numel(fn2); fprintf('  %-4s %s\n', fn2{k}, vd(summ.(fn2{k}))); end
fprintf('saved -> %s\n\n', fullfile(q.outDir, ['S1_verify' tag '.mat']));
end


%% ======================================================================
function verdict(name, ok)
fprintf('  -> %s：%s\n', name, vd(ok));
end

function s = vd(ok); if ok; s = 'PASS'; else; s = '**FAIL**'; end; end

function e = blockDiff(Ua, Ub)
[dv, dp] = blockNorms(Ua - Ub);  [nv, np] = blockNorms(Ub);
e = max(dv/nv, dp/np);
end

function [nv, np] = blockNorms(U)
isP = false(numel(U),1);  isP(3:3:end) = true;
nv = norm(U(~isP));  np = norm(U(isP));
end

function W = randDir(U, FE)
fd = FE.freedofs(:);
W = zeros(FE.ndof,1);  W(fd) = randn(numel(fd),1);
isP = false(FE.ndof,1);  isP(3:3:end) = true;
W(~isP) = W(~isP) * norm(U(~isP))/norm(W(~isP));
W(isP)  = W(isP)  * norm(U(isP)) /norm(W(isP));
end

function [s, e] = taylor(A, U, W, FE, ep, drop)
FE.dbgNoConvA = drop;
fd = FE.freedofs(:);
[c0, C] = nsConvection(U, FE);
R0 = A*U + FE.rhoF*c0;  JW = A*W + FE.rhoF*(C*W);
e = zeros(size(ep));
for k = 1:numel(ep)
    d = A*(U+ep(k)*W) + FE.rhoF*nsConvection(U+ep(k)*W, FE) - R0 - ep(k)*JW;
    e(k) = norm(d(fd));
end
pf = polyfit(log10(ep(1:3)), log10(e(1:3)), 1);  s = pf(1);
end

function rf = stokesFloor(rho, FE)
% relative residual of the direct Stokes solve on this design (LDL, as the
% Stokes code solves it): the rounding floor V3 has to stay above
A = brinkmanAssembly(rho, FE);  A = (A+A')/2;
fd = FE.freedofs;  dd = FE.fixeddofs;
b = -A(fd,dd)*FE.uD(dd);
x = decomposition(A(fd,fd),'ldl') \ b;
rf = norm(A(fd,fd)*x - b)/norm(b);
end

function qo = orderEst(r, lam, cut)
% order from the LAST triple r(m-2), r(m-1), r(m) with r(m) > cut and full
% steps (lam = 1) producing r(m-1) and r(m); r(1) is the initial residual and
% lam(k) produced r(k+1)
qo = NaN;
for m = numel(r):-1:3
    if r(m) > cut && lam(m-1) == 1 && lam(m-2) == 1
        qo = log(r(m)/r(m-1)) / log(r(m-1)/r(m-2));
        return;
    end
end
end

function Q = inflow(U, FE)
u = U(3*FE.inNodes(:)-2);
Q = FE.h*(sum(u) - 0.5*(u(1) + u(end)));
end

function [eu, ep, S] = kovasznay(n, ReK)
o = struct('nelx',n,'nely',n,'volfrac',0.5,'caseName','cooling','mu',1, ...
           'alphaMax',0,'alphaMin',0,'qBrink',0.1,'stab','brinkman','rmin',1.5);
FE = abSetupStokes(o);
lam = ReK/2 - sqrt(ReK^2/4 + 4*pi^2);
ue = @(X,Y) 1 - exp(lam*X).*cos(2*pi*Y);
ve = @(X,Y) lam/(2*pi)*exp(lam*X).*sin(2*pi*Y);
pe = @(X,Y) ReK*0.5*(1 - exp(2*lam*X));          % p = Re * p_K  (rho = Re, mu = 1)
nny = n+1;  nnx = n+1;  h = FE.h;
nodes = (1:nnx*nny)';
ii = floor((nodes-1)/nny) + 1;  jj = mod(nodes-1, nny) + 1;
X = (ii-1)*h - 0.5;  Y = (jj-1)*h - 0.5;          % Y along the code's y (down); NS is frame-invariant
bnd = ii == 1 | ii == nnx | jj == 1 | jj == nny;
isD = false(FE.ndof,1);  uD = zeros(FE.ndof,1);
b = nodes(bnd);
isD(3*b-2) = true;  uD(3*b-2) = ue(X(b),Y(b));
isD(3*b-1) = true;  uD(3*b-1) = ve(X(b),Y(b));
isD(3) = true;  uD(3) = pe(X(1),Y(1));           % pressure level at node 1
FE.isD = isD;  FE.uD = uD;  FE.fixeddofs = find(isD)';  FE.freedofs = find(~isD)';
FE.rhoF = ReK;
[U, S] = nsSolve(ones(n,n), FE);
assert(S.converged, 'V4:noConv', 'Kovasznay %d 未收敛', n);
% L2 errors, 3x3 Gauss
g = [-sqrt(3/5) 0 sqrt(3/5)];  gw = [5 8 5]/9;
Ue = U(FE.edofMat);  ux = Ue(:,[1 4 7 10]);  uy = Ue(:,[2 5 8 11]);  pp = Ue(:,[3 6 9 12]);
e = (1:FE.NEL)';  ci = ceil(e/n);  rj = e - (ci-1)*n;
x0 = (ci-1)*h - 0.5;  y0 = (rj-1)*h - 0.5;
s2 = 0;  ph = 0;  pex = 0;  area = 0;  PH = {};  PE = {};  WW = {};
for a = 1:3
    for c = 1:3
        xi = g(a);  et = g(c);  wgt = gw(a)*gw(c)*(h/2)^2;
        Nn = 0.25*[(1-xi)*(1-et), (1+xi)*(1-et), (1+xi)*(1+et), (1-xi)*(1+et)];
        Xq = x0 + (1+xi)*h/2;  Yq = y0 + (1+et)*h/2;
        s2 = s2 + wgt*sum((ux*Nn.' - ue(Xq,Yq)).^2 + (uy*Nn.' - ve(Xq,Yq)).^2);
        PH{end+1} = pp*Nn.';  PE{end+1} = pe(Xq,Yq);  WW{end+1} = wgt; %#ok<AGROW>
        ph = ph + wgt*sum(PH{end});  pex = pex + wgt*sum(PE{end});  area = area + wgt*FE.NEL;
    end
end
eu = sqrt(s2);
s2p = 0;
for k = 1:numel(PH)
    s2p = s2p + WW{k}*sum(((PH{k} - ph/area) - (PE{k} - pex/area)).^2);
end
ep = sqrt(s2p);
end

function M = meshStudy(meshes, Re)
M = struct('meshes', meshes, 'ok', true);
for kind = {'straight','curved'}
    JJ = [];  DD = [];  RH = [];  PEh = [];  JS = [];  DS = [];
    for nx = meshes
        FEi = abSetupThermofluid(reference_case(nx));
        rr = nsP1Design(FEi, kind{1}, true);
        FEi.rhoF = 0;  [Js,~,Us] = physThermofluid(rr, FEi);  dS = FEi.cp'*Us;
        FEi.rhoF = 9*Re;
        [Ji,~,~,Di,dpi] = nsThermo(rr, FEi, struct('init','stokes'));
        JJ(end+1) = Ji;  DD(end+1) = dpi;  RH(end+1) = Di.ReCellMax;  PEh(end+1) = Di.PeElemMax; %#ok<AGROW>
        JS(end+1) = Js;  DS(end+1) = dS; %#ok<AGROW>
        fprintf('  %-8s %3d×%-3d NS: J %.6f dp %.4f | Stokes: J %.6f dp %.4f | 最大 Re_h %.3f，Pe_h %.3f\n', ...
                kind{1}, nx, nx/2, Ji, dpi, Js, dS, Di.ReCellMax, Di.PeElemMax);
    end
    dJ = abs(JJ(end)-JJ(end-1))/JJ(end);  dD = abs(DD(end)-DD(end-1))/DD(end);
    fprintf('  %-8s 最细两档（%d→%d）：J %.3f%%，dp %.3f%%（各 ≤ 1%%）\n', kind{1}, meshes(end-1), meshes(end), 100*dJ, 100*dD);
    M.(kind{1}) = struct('J',JJ,'dp',DD,'ReCellMax',RH,'PeElemMax',PEh,'JStokes',JS,'dpStokes',DS,'dJ',dJ,'ddp',dD);
    M.ok = M.ok && dJ <= 0.01 && dD <= 0.01;
end
end

function [rows, ok] = alphaCheck(o, Re)
FE = abSetupThermofluid(o);
rows = struct('kind',{},'eDp',{},'eJ',{},'qa',{},'sr',{},'srStokes',{},'qaStokes',{},'dpB',{},'dpC',{});
for kind = {'straight','curved'}
    rs = nsP1Design(FE, kind{1}, false);
    FE.rhoF = 0;
    [~,~,~,D0] = physThermofluid(rs, FE);
    FE.rhoF = 9*Re;
    [JB,~,~,DB,dpB] = nsThermo(rs, FE, struct('init','stokes'));
    [JC,~,~,~,dpC]  = crispSolve(rs, FE, @(r,F2) nsFlow(r, F2, struct('init','stokes')));
    rows(end+1) = struct('kind',kind{1},'eDp',(dpB-dpC)/dpC,'eJ',(JB-JC)/JC,'qa',DB.QadvSolidAbs, ...
                         'sr',DB.speedRatioSolid,'srStokes',D0.speedRatioSolid,'qaStokes',D0.QadvSolidAbs, ...
                         'dpB',dpB,'dpC',dpC); %#ok<AGROW>
    r = rows(end);
    fprintf(['  %-8s Δp 误差 %+.2f%%（≤5%%）J 误差 %+.3f%%（≤1%%）固体对流 %.3f%%（≤1%%）| ' ...
             '固体/流体速度比 %.2e（Stokes %.2e，倍数 %.2f）\n'], r.kind, 100*r.eDp, 100*r.eJ, 100*r.qa, ...
            r.sr, r.srStokes, r.sr/r.srStokes);
end
ok = all(abs([rows.eDp]) <= 0.05) && all(abs([rows.eJ]) <= 0.01) && all([rows.qa] <= 0.01);
end

function T = inertiaReport(ReAll)
L = load(fullfile('results','P3','simple_channels.mat'));
P = load(fullfile('results','P3','run_I1.mat'));
T = struct('mesh',{},'design',{},'Re',{},'J',{},'dp',{},'dpMax',{},'feasible',{},'dJ',{},'ddp',{},'ReCellMax',{});
for nx = [96 192]
    FEm = abSetupThermofluid(reference_case(nx));  fct = nx/96;
    up = @(r) kron(reshape(r, 48, 96), ones(fct));
    band = false(FEm.nely, FEm.nelx);  band((FEm.nely/3+1):(2*FEm.nely/3), :) = true;
    xS = setPassive(double(band(:)), FEm);
    D = struct('name',{},'rho',{},'crisp',{});
    D(end+1) = struct('name','直通道（表示态）','rho',reshape(abFilter(xS,FEm),FEm.nely,FEm.nelx),'crisp',false);
    FE96 = abSetupThermofluid(reference_case(96));
    rR = abFilter(setPassive(L.S.raised.x(:), FE96), FE96);
    D(end+1) = struct('name','族内最优抬升通道（表示态）','rho',up(rR),'crisp',false);
    D(end+1) = struct('name','P3 终态 I1（表示态）','rho',up(P.R.rhoFinal),'crisp',false);
    b = double(reshape(P.R.rhoFinal,48,96) >= 0.5);  b(FE96.passiveSolid) = 0;  b(FE96.passiveFluid) = 1;
    D(end+1) = struct('name','P3 终态 I1（清晰态，显式无滑移）','rho',kron(b,ones(fct)),'crisp',true);
    for Re = ReAll
        FEm.rhoF = 9*Re;  dpMax = NaN;
        for d = 1:numel(D)
            rho = D(d).rho;
            if Re == 0
                if D(d).crisp; [J,~,U] = crispSolve(rho, FEm); else; [J,~,U] = physThermofluid(rho, FEm); end
                rc = 0;
            elseif D(d).crisp
                [J,~,U] = crispSolve(rho, FEm, @(r,F2) nsFlow(r, F2, struct('init','stokes')));  rc = nsCellRe(U, rho, FEm);
            else
                [J,~,U,Dd] = nsThermo(rho, FEm, struct('init','stokes'));  rc = Dd.ReCellMax;
            end
            dp = FEm.cp'*U;
            if d == 1; dpMax = 2*dp; end
            T(end+1) = struct('mesh',nx,'design',D(d).name,'Re',Re,'J',J,'dp',dp,'dpMax',dpMax, ...
                              'feasible',dp <= dpMax,'dJ',NaN,'ddp',NaN,'ReCellMax',rc); %#ok<AGROW>
        end
    end
    % changes against Stokes, same mesh and design
    for k = 1:numel(T)
        if T(k).mesh ~= nx; continue; end
        k0 = find([T.mesh] == nx & [T.Re] == 0 & strcmp({T.design}, T(k).design), 1);
        T(k).dJ = (T(k).J - T(k0).J)/T(k0).J;  T(k).ddp = (T(k).dp - T(k0).dp)/T(k0).dp;
    end
    fprintf('  --- %d×%d ---\n', nx, nx/2);
    fprintf('  %-28s %6s %10s %10s %9s %9s %10s %6s %7s\n', '设计','Re','J','dp','ΔJ','Δdp','上限','可行','Re_h');
    for k = find([T.mesh] == nx)
        fprintf('  %-28s %6.2f %10.5f %10.3f %+8.3f%% %+8.3f%% %10.3f %6d %7.3f\n', T(k).design, T(k).Re, T(k).J, T(k).dp, ...
                100*T(k).dJ, 100*T(k).ddp, T(k).dpMax, T(k).feasible, T(k).ReCellMax);
    end
end
end

function M = measureTrest(nx, Re)
% T_rest as registered: thermal state + thermal adjoint + coupling source +
% gradient assembly + dp gradient (Stokes pipeline's own itemised timing),
% + filter chain, + one MMA step, + one LU transposed back-substitution.
FEm = abSetupThermofluid(reference_case(nx));  fct = nx/96;
starts = {'I1','I2','I3','I4'};  Fall = [];
for s = 1:4; Fall = [Fall, nsLoadFrames(starts{s}, 'off', fct)]; end %#ok<AGROW>
pick = round(linspace(1, size(Fall,2), 20));
tPhys = zeros(20,1);  tChain = tPhys;  tBs = tPhys;
for k = 1:20
    rho = reshape(Fall(:,pick(k)), FEm.nely, FEm.nelx);
    tp = zeros(3,1);  tc = tp;
    for r = 1:3
        [~,~,~,~,~,~,D] = physThermofluidSens(rho, FEm);
        t = D.t;  tp(r) = t.asmTherm + t.solveTherm + t.adjTherm + t.coupSrc + t.grad + t.gradDp;
        x = rho(:);
        a = tic;
        xx = setPassive(x, FEm);  rr = abFilter(xx, FEm);
        g1 = abFilterGrad(rho, FEm, xx);  g2 = abFilterGrad(rho, FEm, xx);  %#ok<NASGU>
        gv = zeros(FEm.NEL,1);  gv(FEm.active) = 1/FEm.nActive;  g3 = abFilterGrad(gv, FEm, xx); %#ok<NASGU>
        V = mean(rr(FEm.active)); %#ok<NASGU>
        tc(r) = toc(a);
    end
    tPhys(k) = median(tp);  tChain(k) = median(tc);
    if k <= 5
        FEm.rhoF = 9*Re;
        U = nsFlow(rho, FEm, struct('init','stokes'));
        A = brinkmanAssembly(rho, FEm);  A = (A+A')/2;  [~, C] = nsConvection(U, FEm);
        Jff = A + FEm.rhoF*C;  fd = FEm.freedofs;  Jff = Jff(fd,fd);
        dec = decomposition(Jff, 'lu');  bb = randn(numel(fd),1);
        tb = zeros(3,1);
        for r = 1:3; a = tic; y = (bb.'/dec).'; tb(r) = toc(a); end %#ok<NASGU>
        tBs(k) = median(tb);
    end
end
L = load(fullfile('results','P3','initial_designs.mat'));
x0 = reshape(kron(reshape(L.I.I1, 48, 96), ones(fct)), [], 1);
Rr = fullOrderRun(x0, FEm, reference_case(nx), struct('maxIter',30,'verbose',0));
tMma = median(Rr.hist.tMma(1:min(30,numel(Rr.hist.tMma))));
M = struct('nelx',nx,'frames',pick,'tPhys',median(tPhys),'tChain',median(tChain),'tMma',tMma, ...
           'tBsT',median(tBs(1:5)),'tPhysAll',tPhys,'tChainAll',tChain);
M.Trest = M.tPhys + M.tChain + M.tMma + M.tBsT;
fprintf('  %d×%d：传热与灵敏度 %.1f ms + 滤波链 %.1f ms + MMA %.1f ms + LU 转置回代 %.1f ms = T_rest %.1f ms\n', ...
        nx, nx/2, 1e3*M.tPhys, 1e3*M.tChain, 1e3*M.tMma, 1e3*M.tBsT, 1e3*M.Trest);
end

function S = rmfieldIf(R)
% JSON copy without the bulky per-iteration arrays
S = R;
if isfield(S,'V3'); S.V3.rows = rmfield(S.V3.rows, {'rHist','lam'}); end
end
