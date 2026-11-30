function S = n8_dwr(varargin)
% n8_dwr  W0: adjoint-corrected pressure drop WITHOUT a network
%         (registered 2026-10-05 12:04:11, docs/preregistration.md).
%
%   S = n8_dwr                    % all four starts, every skipped D-on frame
%   S = n8_dwr('maxPts', 20)      % smoke run
%
%   Reduced system, exactly as physThermofluidSens solves it:
%       A = Kf(fd,fd),  b = -Kf(fd,dd) uD(dd),  c = cp(fd),  A lam = c
%       r = b - A u_hat = -(Kf U_hat)(fd)        (U_hat carries uD on dd)
%       dp_corr = cp' U_hat + lam_hat' r ,   dp - dp_corr = (lam - lam_hat)' r
%   Predictors for (U_hat, lam_hat) at a skipped frame:
%       P0  hold value cp' U_old, no correction (the existing H value)
%       P1  hold U, lam of the last true frame + correction
%       P2  linear extrapolation from the last two true frames + correction
%   ONLY the pressure-drop value is tested.  Nothing here supports a speed-up
%   claim for the optimisation as a whole.

p = inputParser;
p.addParameter('labels', {'I1','I2','I3','I4'});
p.addParameter('maxPts', Inf);
p.addParameter('threads', 3);
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);

o  = reference_case(96);
FE = abSetupThermofluid(o);
fd = FE.freedofs;  dd = FE.fixeddofs;
d  = fullfile('results','nn');
DS = jsondecode(fileread(fullfile(d,'dataset_on.json')));
runs = DS.runs;  if ~iscell(runs); runs = num2cell(runs); end

flowSolve(reshape(rbin(fullfile(d, runs{1}.files.rho), FE.NEL, 1), FE.nely, FE.nelx), FE, fd, dd);   % warm-up, untimed

P = struct('start',{},'k',{},'stale',{},'dp',{},'e0',{},'e1',{},'e2',{},'d1',{},'d2',{}, ...
           'id1',{},'id2',{},'tAsm',{},'tFact',{},'tSolve',{},'tC1',{},'tC2',{});
K2 = [];  K3 = [];
for i = 1:numel(runs)
    R = runs{i};  lab = R.label;
    if ~ismember(lab, q.labels); continue; end
    fr = R.frames;  if iscell(fr); fr = [fr{:}]; end
    nF = numel(fr);
    X  = rbin(fullfile(d, R.files.rho), FE.NEL, nF);
    isT = logical([fr.isTrue]);  lt = [fr.lastTrue];  kk = [fr.k];
    tf  = find(isT);
    pts = find(~isT & lt > 0);
    pts = pts(1:min(end, q.maxPts));
    need = unique([lt(pts), prevTrue(lt(pts), tf)]);  need = need(need > 0);
    fprintf('\n##### W0 %s：跳过帧 %d，需重算真实帧 %d #####\n', lab, numel(pts), numel(need));

    % ---- true frames: U and lam ----
    Ut = containers.Map('KeyType','double','ValueType','any');
    for f = need
        T = flowSolve(reshape(X(:,f), FE.nely, FE.nelx), FE, fd, dd);
        Ut(f) = struct('U',T.U,'lam',T.lam);
        K2(end+1) = abs(T.dp - fr(f).dptrue) / abs(fr(f).dptrue); %#ok<AGROW>
    end
    % ---- K3: same dp as the production chain ----
    for f = need(1:min(3,end))
        [~,~,dpP] = physThermofluidSens(reshape(X(:,f), FE.nely, FE.nelx), FE, 'flowdp');
        T = flowSolve(reshape(X(:,f), FE.nely, FE.nelx), FE, fd, dd);
        K3(end+1) = abs(T.dp - dpP) / abs(dpP); %#ok<AGROW>
    end

    % ---- skipped frames ----
    for f = pts
        T  = flowSolve(reshape(X(:,f), FE.nely, FE.nelx), FE, fd, dd);           % truth + exact-path timing
        a  = Ut(lt(f));
        dp0 = FE.cp' * a.U;
        [dp1, del1, tc1, id1] = corrected(T, a.U, a.lam, FE, fd);
        pf = prevTrue(lt(f), tf);
        if pf > 0
            b = Ut(pf);
            s = (kk(f) - kk(lt(f))) / (kk(lt(f)) - kk(pf));
            [dp2, del2, tc2, id2] = corrected(T, a.U + s*(a.U - b.U), a.lam + s*(a.lam - b.lam), FE, fd);
        else
            dp2 = NaN; del2 = NaN; tc2 = NaN; id2 = NaN;
        end
        P(end+1) = struct('start',lab,'k',kk(f),'stale',fr(f).stale,'dp',T.dp, ...
            'e0',abs(dp0-T.dp)/abs(T.dp),'e1',abs(dp1-T.dp)/abs(T.dp),'e2',abs(dp2-T.dp)/abs(T.dp), ...
            'd1',abs(del1)/abs(T.dp),'d2',abs(del2)/abs(T.dp),'id1',id1,'id2',id2, ...
            'tAsm',T.tAsm,'tFact',T.tFact,'tSolve',T.tSolve,'tC1',tc1,'tC2',tc2); %#ok<AGROW>
    end
end

% ---------------- built-in checks ----------------
id = [[P.id1], [P.id2]];  id = id(~isnan(id));
k1 = max(id);  k2 = max(K2);  k3 = max(K3);
fprintf('\n核对 K1 恒等式残差最大 %.1e（≤1e-8）| K2 真实帧 dp 对数据集最大 %.1e（≤1e-5）| K3 对生产链最大 %.1e（≤1e-12）\n', k1, k2, k3);
ok = k1 <= 1e-8 && k2 <= 1e-5 && k3 <= 1e-12;
if ~ok; fprintf('**核对未通过：停止，不做判读**\n'); end

% ---------------- summaries ----------------
tEx = [P.tAsm] + [P.tFact] + [P.tSolve];
rc1 = ([P.tAsm] + [P.tC1]) ./ tEx;   rc2 = ([P.tAsm] + [P.tC2]) ./ tEx;
fsFrac = ([P.tFact] + [P.tSolve]) ./ tEx;
fprintf('\n成本（配对，中位）：组装 %.1f ms，分解 %.1f ms，回代 %.1f ms；修正路径的残差+内积 %.2f ms\n', ...
        1e3*median([P.tAsm]), 1e3*median([P.tFact]), 1e3*median([P.tSolve]), 1e3*median([P.tC1]));
fprintf('ρ_c 中位：P1 %.3f，P2 %.3f；组装占精确路径 %.3f\n', median(rc1), median(rc2,'omitnan'), median([P.tAsm]./tEx));

labs = unique({P.start}, 'stable');
rows = {};
for L = labs
    for st = [0 1 2 3]
        m = strcmp({P.start}, L{1});  if st > 0; m = m & [P.stale] == st; end
        if ~any(m); continue; end
        r = struct('start',L{1},'stale',st,'n',nnz(m), ...
                   'P0',errStats([P(m).e0]),'P1',errStats([P(m).e1]),'P2',errStats([P(m).e2]));
        rows{end+1} = r; %#ok<AGROW>
        fprintf('  %s 滞后%s n=%4d | P0 中位 %.2e p95 %.2e 最大 %.2e ≤1e-3 %5.1f%% | P1 中位 %.2e p95 %.2e 最大 %.2e ≤1e-3 %5.1f%% | P2 中位 %.2e p95 %.2e 最大 %.2e ≤1e-3 %5.1f%%\n', ...
            L{1}, tern(st==0,'全',num2str(st)), r.n, sv(r.P0), sv(r.P1), sv(r.P2));
    end
end
all0 = errStats([P.e0]);  all1 = errStats([P.e1]);  all2 = errStats([P.e2]);
fprintf('合计 | P0 中位 %.2e | P1 中位 %.2e（%.1f 倍）| P2 中位 %.2e（%.1f 倍）\n', ...
        all0.med, all1.med, all0.med/all1.med, all2.med, all0.med/all2.med);

% ---------------- warning indicator (calibrate I1,I2; held out I3,I4) ----------------
W = struct();
for pn = {'1','2'}
    e = [P.(['e' pn{1}])];  dl = [P.(['d' pn{1}])];
    cal = ismember({P.start}, {'I1','I2'});  hel = ismember({P.start}, {'I3','I4'});
    ex = e > 1e-3;
    if any(ex & cal); tau = min(dl(ex & cal)); else; tau = Inf; end
    rec = mean(dl(ex & hel) >= tau);  if ~any(ex & hel); rec = NaN; end
    fl  = mean(dl(hel) >= tau);
    rc  = tern(strcmp(pn{1},'1'), rc1, rc2);
    ceff = median(rc,'omitnan') + fl * median(fsFrac);
    W.(['P' pn{1}]) = struct('tau',tau,'nExceedCal',nnz(ex&cal),'nExceedHeld',nnz(ex&hel), ...
                             'recallHeld',rec,'flagRateHeld',fl,'rho_c',median(rc,'omitnan'),'c_eff',ceff);
    fprintf('预警 P%s：阈值 %.2e（标定超差 %d 点）| 留出超差 %d 点，召回 %.3f，标记率 %.3f | c_eff %.3f\n', ...
            pn{1}, tau, nnz(ex&cal), nnz(ex&hel), rec, fl, ceff);
end

S = struct('date',datestr(now,'yyyy-mm-dd HH:MM:SS'),'checks',struct('K1',k1,'K2',k2,'K3',k3,'ok',ok), ...
           'rows',{rows},'pooled',struct('P0',all0,'P1',all1,'P2',all2),'warn',W, ...
           'cost',struct('tAsm',median([P.tAsm]),'tFact',median([P.tFact]),'tSolve',median([P.tSolve]), ...
                         'tCorr',median([P.tC1]),'rho_c_P1',median(rc1),'rho_c_P2',median(rc2,'omitnan'), ...
                         'asmFrac',median([P.tAsm]./tEx),'factSolveFrac',median(fsFrac)), ...
           'threads',q.threads,'nPts',numel(P), ...
           'sha256',struct('n8_dwr',fileSha256(which('n8_dwr')),'brinkmanAssembly',fileSha256(which('brinkmanAssembly'))));
if isfinite(q.maxPts); tag = '_smoke'; else; tag = ''; end
save(fullfile(d, ['w0_dwr' tag '.mat']), 'P', 'S');
fid = fopen(fullfile(d, ['w0_dwr' tag '.json']), 'w');  fwrite(fid, jsonencode(S));  fclose(fid);
end

% =====================================================================
function T = flowSolve(rho, FE, fd, dd)
ta = tic;  Kf = brinkmanAssembly(rho, FE);  Kf = (Kf + Kf')/2;  T.tAsm = toc(ta);
ta = tic;  dK = decomposition(Kf(fd,fd), 'ldl');               T.tFact = toc(ta);
ta = tic;  U = FE.uD;  U(fd) = dK \ (-Kf(fd,dd) * FE.uD(dd));   T.tSolve = toc(ta);
T.U = U;  T.dp = FE.cp' * U;
lam = zeros(FE.ndof,1);  lam(fd) = dK \ FE.cp(fd);  T.lam = lam;   % not timed: the dp VALUE needs no adjoint
T.Kf = Kf;
end

function [dpc, del, tc, idres] = corrected(T, Uh, lamh, FE, fd)
ta = tic;
rr  = -(T.Kf * Uh);  r = rr(fd);
del = lamh(fd)' * r;
dpc = FE.cp' * Uh + del;
tc  = toc(ta);
idres = abs((T.dp - dpc) - (T.lam(fd) - lamh(fd))' * r) / abs(T.dp);
end

function pf = prevTrue(f, tf)
pf = zeros(size(f));
for j = 1:numel(f)
    c = tf(tf < f(j));  if ~isempty(c); pf(j) = c(end); end
end
end


function s = errStats(e)
e = e(~isnan(e));
s = struct('med',median(e),'p95',q95(e),'max',max(e),'fracTol',mean(e <= 1e-3),'n',numel(e));
end
function v = sv(s); v = [s.med, s.p95, s.max, 100*s.fracTol]; end
function X = rbin(f, NEL, nF)
fid = fopen(f,'r');  X = double(fread(fid, [NEL nF], 'single'));  fclose(fid);
end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
function v = q95(e)
% 95th percentile, nearest-rank (no toolbox dependency)
e = sort(e(:));  v = e(max(1, ceil(0.95*numel(e))));
end
