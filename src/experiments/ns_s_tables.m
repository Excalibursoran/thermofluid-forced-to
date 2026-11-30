function ns_s_tables(outFile)
% ns_s_tables  Print every number of the S-line run as Markdown tables, read
% straight from the stored results (nothing is recomputed except per-start sums
% and means of stored per-frame records).  Used to build the data compendium
% docs/S线数据汇编_2026-10-10.md, so no table there is copied by hand.
%
%   ns_s_tables                         % -> results/ns/S_tables.md
if nargin < 1; outFile = fullfile('results','ns','S_tables.md'); end
fid = fopen(outFile, 'w', 'n', 'UTF-8');  c = onCleanup(@() fclose(fid));
w = @(varargin) fprintf(fid, varargin{:});

S1 = load(fullfile('results','ns','S1_verify.mat'));  R = S1.R;
V5 = load(fullfile('results','ns','V5_diag.mat'));    D5 = V5.D;
tg = jsondecode(fileread(fullfile('results','ns','tg.json')));
RP = load(fullfile('results','ns','gate0','report.mat'));  Rep = RP.Rep;

%% ---------------- S1 ----------------
w('## V1\n\n| 设计 | (a) 分块相对差 | (a) 压降相对差 | (b1) 第 1 步后 r | (b1) 迭代 | (b2) 速度比 | (b2) 压力比 |\n|---|---|---|---|---|---|---|\n');
for r = R.V1.rows
    w('| %s | %.2e | %.2e | %.2e | %d | %.6f | %.6f |\n', r.design, r.ea, r.edp, r.b1r, r.b1it, r.rv, r.rp);
end
w('\n## V2\n\n| 设计 | 方向 | 斜率 | 去掉 c(du,u) 后斜率 | 余项 ε=1e-1…1e-6 |\n|---|---|---|---|---|\n');
for r = R.V2.rows
    w('| %s | %d | %.6f | %.4f | %s |\n', r.design, r.dir, r.slope, r.slopeDrop, strjoin(compose('%.2e', r.e), ' '));
end
w('\n## V3\n\n| Re | 设计 | 地板 r_floor | 残差序列 r | 阶（截断 100×地板） | 阶（原文截断 1e-13） |\n|---|---|---|---|---|---|\n');
for r = R.V3.rows
    w('| %.2f | %s | %.1e | %s | %.2f | %.2f |\n', r.Re, r.design, r.rFloor, strjoin(compose('%.1e', r.rHist), ' '), r.q, r.qLiteral);
end
w('\n## V4\n\n| 网格 | 速度 L2 误差 | 压力 L2 误差（去均值） | 牛顿迭代 |\n|---|---|---|---|\n');
for k = 1:numel(R.V4.n)
    w('| %d×%d | %.4e | %.4e | %d |\n', R.V4.n(k), R.V4.n(k), R.V4.eu(k), R.V4.ep(k), R.V4.nIt(k));
end
w('\n速度误差阶 %s；压力误差阶 %s\n', strjoin(compose('%.3f', R.V4.order), ' / '), strjoin(compose('%.3f', R.V4.orderP), ' / '));
w('\n## V5 与诊断\n\n登记的 V5（96×48）：Stokes %.6f，NS %.6f，相对差 %.3e\n\n', R.V5.dpStokes, R.V5.dpNS, R.V5.rel);
w('| 网格 | Stokes 压降 | NS 压降 | 相对差 | Stokes x 不变性偏差（开口 5%% 内 / 其余） | NS−Stokes 速度差（开口 5%% 内 / 其余） |\n|---|---|---|---|---|---|\n');
for r = D5.rows
    w('| %d×%d | %.5f | %.5f | %+.4f%% | %.2e / %.2e | %.2e / %.2e |\n', r.nelx, r.nelx/2, r.dpS, r.dpN, 100*r.rel, r.xinvEdge, r.xinvIn, r.nsEdge, r.nsIn);
end
w('\n观测阶 %s\n', strjoin(compose('%.2f', D5.order), ' / '));
w('\n## V6\n\n| 设计 | 质量不平衡 | 热收支失衡 |\n|---|---|---|\n');
for r = R.V6.rows; w('| %s | %.2e | %.2e |\n', r.design, r.mass, r.heat); end
w('\n## V7（Re 15.7）\n\n| 设计 | 网格 | NS J | NS 压降 | Stokes J | Stokes 压降 | 最大 Re_h | 最大 Pe_h |\n|---|---|---|---|---|---|---|---|\n');
for kind = {'straight','curved'}
    M = R.V7.(kind{1});
    for k = 1:numel(R.V7.meshes)
        w('| %s | %d×%d | %.6f | %.4f | %.6f | %.4f | %.3f | %.3f |\n', kind{1}, R.V7.meshes(k), R.V7.meshes(k)/2, ...
          M.J(k), M.dp(k), M.JStokes(k), M.dpStokes(k), M.ReCellMax(k), M.PeElemMax(k));
    end
end
w('\n最细两档：直通道 J %.3f%%、压降 %.3f%%；弯通道 J %.3f%%、压降 %.3f%%\n', 100*R.V7.straight.dJ, 100*R.V7.straight.ddp, 100*R.V7.curved.dJ, 100*R.V7.curved.ddp);
w('\n## V8\n\n| Re | 96×48 最大 Re_h | 出现在 | 192×96 最大 Re_h | 重放网格 |\n|---|---|---|---|---|\n');
for r = R.V8.rows; w('| %.2f | %.3f | %s | %s | %s |\n', r.Re, r.max96, r.arg96, num2str(r.max192,'%.3f'), num2str(r.mesh)); end
w('\n## V9（Re 15.7，α_max = %.0e）\n\n| 设计 | Δp 误差 | J 误差 | 固体对流/热输入 | 固体/流体速度比 | Stokes 速度比 | Stokes 固体对流 | Brinkman 压降 | 无滑移压降 |\n|---|---|---|---|---|---|---|---|---|\n', R.V9.alphaMax);
for r = R.V9.rows
    w('| %s | %+.3f%% | %+.4f%% | %.4f%% | %.3e | %.3e | %.4f%% | %.4f | %.4f |\n', r.kind, 100*r.eDp, 100*r.eJ, 100*r.qa, r.sr, r.srStokes, 100*r.qaStokes, r.dpB, r.dpC);
end
w('\n## V10\n\n| 网格 | 设计 | Re | J | 压降 | ΔJ | Δ压降 | 新上限 | 可行 | 最大 Re_h |\n|---|---|---|---|---|---|---|---|---|---|\n');
for r = R.V10
    w('| %d | %s | %.2f | %.5f | %.3f | %+.3f%% | %+.3f%% | %.3f | %s | %.3f |\n', r.mesh, r.design, r.Re, r.J, r.dp, ...
      100*r.dJ, 100*r.ddp, r.dpMax, yn(r.feasible), r.ReCellMax);
end
w('\n## T_rest\n\n| 网格 | 传热与灵敏度 | 滤波链 | MMA 一步 | LU 转置回代 | T_rest |\n|---|---|---|---|---|---|\n');
for T = [R.Trest96, R.Trest192]
    w('| %d×%d | %.1f ms | %.1f ms | %.1f ms | %.1f ms | **%.1f ms** |\n', T.nelx, T.nelx/2, 1e3*T.tPhys, 1e3*T.tChain, 1e3*T.tMma, 1e3*T.tBsT, 1e3*T.Trest);
end
w('\n## t_g（%s，torch %s，%d 线程，参数 %d）\n\n| 节点网格 | 梯度步中位 | 最小 | 最大 | 推理中位（batch 1） |\n|---|---|---|---|---|\n', tg.date, tg.torch, tg.threads, tg.params);
for g = tg.grids'
    w('| %d×%d | %.1f ms | %.1f ms | %.1f ms | %.2f ms |\n', g.grid_nodes(2), g.grid_nodes(1), 1e3*g.t_g_median_s, 1e3*g.t_g_min_s, 1e3*g.t_g_max_s, 1e3*g.t_inf_median_s);
end

%% ---------------- S2 ----------------
tags = {'off_Re15.7_m192','off_Re1.59_m96','off_Re0.37_m96','on_Re15.7_m192'};
for it = 1:numel(tags)
    L = load(fullfile('results','ns','gate0',[tags{it} '.mat']));  G = L.G;
    A = Rep.sets{it};
    assert(strcmp(A.tag, tags{it}), 'report.mat 的顺序与预期不符');
    Tr = A.Trest;  st = G.q.strategies;  nS = numel(st);
    w('\n## S2 · %s（Re %.2f，%d×%d，%d 次重复，T_rest %.1f ms）\n\n', tags{it}, G.q.Re, G.q.mesh, G.q.mesh/2, G.q.reps, 1e3*Tr);
    w('运行：%s 至 %s；策略：%s\n\n', G.date, G.dateEnd, strjoin(st, ' '));
    % per start
    w('| 起点 | 帧数 | 重放帧 | 参考解平均迭代 | 最大单元 Re | 策略重放墙钟 |\n|---|---|---|---|---|---|\n');
    for i = 1:numel(G.runs)
        r = G.runs{i};
        w('| %s | %d | %d | %.2f | %.3f | %.0f s |\n', r.label, r.nF, numel(r.frames), mean(r.ref.nIt), max(r.ref.ReCell), r.tStrategies);
    end
    % per strategy pooled (k > 20)
    w('\n| 策略 | ΣT_step k>20 (s) | 帧中位 (ms) | 平均迭代 | 平均分解 | 平均回代 | 平均残差计算 | 失败（计费） | 需补伴随分解 | 未收敛帧 |\n|---|---|---|---|---|---|---|---|---|---|\n');
    [Tst, nIt, nFa, nSo, nRe, chg, adj, cv, K] = pool(G, Tr);
    late = K > 20;
    for s = 1:nS
        w('| %s | %.1f | %.1f | %.2f | %.2f | %.2f | %.2f | %d | %.0f%% | %d |\n', st{s}, sum(Tst(late,s)), 1e3*median(Tst(late,s)), ...
          mean(nIt(late,s)), mean(nFa(late,s)), mean(nSo(late,s)), mean(nRe(late,s)), nnz(chg(late,s)), 100*mean(adj(late,s)), nnz(~cv(late,s)));
    end
    % per start x key strategies
    keys = intersect({'B1','B2','B3','B4','PC0.9','PC0.99','PC1','PN0.9'}, st, 'stable');
    w('\n逐起点 ΣT_step（k > 20，s）：\n\n| 起点 | %s |\n|%s\n', strjoin(keys, ' | '), repmat('---|', 1, numel(keys)+1));
    for i = 1:numel(G.runs)
        m = late & pool_start(G, i);
        vals = cellfun(@(k) sprintf('%.1f', sum(Tst(m, strcmp(st,k)))), keys, 'uni', 0);
        w('| %s | %s |\n', G.runs{i}.label, strjoin(vals, ' | '));
    end
    % S table
    w('\n最强常规基线：**%s**，P(θ) 用 %s 模式\n\n| θ | S 中位 k>20 | S 中位 k≥3 | S 均值 k>20 | 另一模式 S 中位 k>20 |\n|---|---|---|---|---|\n', A.best, A.modeP);
    om = 'PN';  if strcmp(A.modeP,'PN'); om = 'PC'; end
    for th = [0.5 0.9 0.99 1]
        nm = matlab.lang.makeValidName(sprintf('S_%s_%g', A.modeP, th));
        if ~isfield(A, nm); continue; end
        no = matlab.lang.makeValidName(sprintf('S_%s_%g', om, th));
        ov = NaN;  if isfield(A, no); ov = A.(no).medLate; end
        w('| %g | %+.2f%% | %+.2f%% | %+.2f%% | %+.2f%% |\n', th, 100*A.(nm).medLate, 100*A.(nm).medAll, 100*A.(nm).meanLate, 100*ov);
    end
    w('\nS(0.9) 按阶段（k > 20）：\n\n| 阶段 | 帧数 | S(0.9) 中位 | 最强基线平均迭代 | P(0.9) 平均迭代 |\n|---|---|---|---|---|\n');
    for b = 1:numel(A.phase)
        ph = A.phase(b);
        w('| %s | %d | %+.2f%% | %.2f | %.2f |\n', ph.name, ph.n, 100*ph.medS09, ph.nItBest, ph.nItP);
    end
    w('\n| 起点 | 预算 B_i | 最小训练 T_train,min（97×49） | 同左（193×97） |\n|---|---|---|---|\n');
    for i = 1:numel(A.B)
        w('| %s | %.2f s | %.2f s | %.2f s |\n', A.labels{i}, A.B(i), A.Ttrain(i), A.TtrainFine(i));
    end
    w('\n合并 S(0.9) = %+.2f%%；中位 B = %.2f s，中位 T_train,min = %.2f s；G0 两条件：%s / %s\n', 100*A.S09, median(A.B), median(A.Ttrain), yn(A.G0cond1), yn(A.G0cond2));
    w('\n单位耗时（%s，中位）：A 组装 %.1f ms，J 组装 %.1f ms，LU %.1f ms，回代 %.1f ms，残差 %.2f ms\n', ...
      A.labels{1}, 1e3*A.unit.asmA, 1e3*A.unit.asmJ, 1e3*A.unit.fact, 1e3*A.unit.solve, 1e3*A.unit.res);
    if isfield(A, 'KG1max'); w('\nK-G1：最大相对差 %.2e，超过 1e-9 的 %d 个\n', A.KG1max, A.KG1viol); end
    if isfield(A, 'outliers') && ~isempty(A.outliers)
        for o = A.outliers(:)'
            w('\n计时离群：%s k = %d %s 第 %d 次重复，慢 %.0f s\n', G.runs{o.start}.label, o.k, o.strategy, o.rep, o.excess_s);
        end
    end
end
fprintf('written -> %s\n', outFile);
end

function [Tst, nIt, nFa, nSo, nRe, chg, adj, cv, K] = pool(G, Tr)
Tst = []; nIt = []; nFa = []; nSo = []; nRe = []; chg = []; adj = []; cv = []; K = [];
for i = 1:numel(G.runs)
    R = G.runs{i}.rec;
    Tst = [Tst; median(R.tFlow + R.tAdj, 3, 'omitnan') + Tr]; %#ok<AGROW>
    nIt = [nIt; R.nIt(:,:,1)];  nFa = [nFa; R.nFact(:,:,1)];  nSo = [nSo; R.nSolve(:,:,1)];  nRe = [nRe; R.nRes(:,:,1)]; %#ok<AGROW>
    chg = [chg; any(R.charged == 1, 3)];  adj = [adj; R.adjExtra(:,:,1)];  cv = [cv; all(R.conv == 1, 3)]; %#ok<AGROW>
    K = [K; G.runs{i}.frames(:)]; %#ok<AGROW>
end
end

function m = pool_start(G, i)
m = [];
for j = 1:numel(G.runs); m = [m; j*ones(numel(G.runs{j}.frames),1)]; end %#ok<AGROW>
m = (m == i);
end

function s = yn(b); if b; s = '是'; else; s = '否'; end; end
