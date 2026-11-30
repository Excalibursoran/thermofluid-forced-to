function r3_tables(outDir)
% r3_tables  Markdown tables of the R3 line, generated from the stored results
% only (as ns_s_tables did for the S line), so that no number in the running log
% or the data compendium is typed by hand.
%
%   r3_tables                 % -> results/r3/R3_tables.md
%
%   Sections that have no results yet are skipped.
%     1  S-3 data: per set, and every point (results/r3/data/<id>_C0.mat)
%     2  S-5 gate: per test / slice point and the summary (results/r3/gate.json)
%     3  supporting tasks R1-1 and R2-c (results/r3/support.json)
if nargin < 1; outDir = fullfile('results','r3'); end
L = {};
L{end+1} = sprintf('# R3 线表格（由 `r3_tables` 从结果生成，%s）\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));

%% 1. S-3 data
S = r3Samples();  dd = fullfile(outDir, 'data');
R = struct('id',{},'set',{},'v',{},'beta',{},'k',{},'conv',{},'kEnd',{},'J',{},'gV',{},'gp',{}, ...
           'feas',{},'crisp',{},'crispVol',{},'dJcrisp',{},'grey',{},'Pe',{},'tWall',{});
for i = 1:numel(S)
    f = fullfile(dd, [S(i).id '_C0.mat']);
    if ~exist(f, 'file'); continue; end
    r = load(f);  r = r.rec;  F = r.feas;
    R(end+1) = struct('id',S(i).id,'set',S(i).set,'v',S(i).v,'beta',S(i).beta,'k',S(i).k, ...
        'conv',r.converged,'kEnd',r.kEnd,'J',F.own.J,'gV',F.own.g(1),'gp',F.own.g(2), ...
        'feas',F.own.feasible,'crisp',F.crisp.feasible96,'crispVol',F.crispVol.feasible96, ...
        'dJcrisp',F.dJcrisp,'grey',F.own.grey,'Pe',F.own.PeMax,'tWall',r.tWall); %#ok<AGROW>
end
if ~isempty(R)
    L{end+1} = '## 1. S-3 数据（每点一次从均匀起点的完整优化，3 线程）';
    L{end+1} = '';
    L{end+1} = '| 集合 | 点数 | 收敛 | 步数 中位 [最小, 最大] | J 中位 [最小, 最大] | 自身可行 | 清晰化可行（0.5） | 清晰化可行（保体积） | 灰度中位 | 单元 Pe 最大 | Pe > 1 的点 | 墙钟 中位 / 合计 |';
    L{end+1} = '|---|---|---|---|---|---|---|---|---|---|---|---|';
    for st = {'train','test','slice'}
        m = strcmp({R.set}, st{1});  if ~any(m); continue; end
        X = R(m);  hi = {X([X.Pe] > 1).id};
        L{end+1} = sprintf('| %s | %d | %d / %d | %.0f [%d, %d] | %.4f [%.4f, %.4f] | %d / %d | %d / %d | %d / %d | %.3f | %.3f | %s | %.0f s / %.0f s |', ...
            setName(st{1}), numel(X), nnz([X.conv]), numel(X), median([X.kEnd]), min([X.kEnd]), max([X.kEnd]), ...
            median([X.J]), min([X.J]), max([X.J]), nnz([X.feas]), numel(X), nnz([X.crisp]), numel(X), ...
            nnz([X.crispVol]), numel(X), median([X.grey]), max([X.Pe]), lst(hi), median([X.tWall]), sum([X.tWall])); %#ok<AGROW>
    end
    L{end+1} = '';
    L{end+1} = '每点（`kEnd` 为步数；`g` 为约束违反，≤ 1e-3 为可行；`ΔJ清晰` 为清晰态目标相对表示态的差）：';
    L{end+1} = '';
    L{end+1} = '| 点 | 集合 | v | β | k | 收敛 | kEnd | J | g_V | g_p | 自身可行 | 清晰化可行 0.5 / 保体积 | ΔJ清晰 | 灰度 | Pe | 墙钟 |';
    L{end+1} = '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|';
    for x = R
        L{end+1} = sprintf('| %s | %s | %.4f | %.4f | %d | %d | %d | %.5f | %+.1e | %+.1e | %d | %d / %d | %+.2f%% | %.3f | %.2f | %.0f s |', ...
            x.id, setName(x.set), x.v, x.beta, x.k, x.conv, x.kEnd, x.J, x.gV, x.gp, x.feas, x.crisp, ...
            x.crispVol, 100*x.dJcrisp, x.grey, x.Pe, x.tWall); %#ok<AGROW>
    end
    L{end+1} = '';
end

%% 2. S-5 gate
gf = fullfile(outDir, 'gate.json');
if exist(gf, 'file')
    G = jsondecode(fileread(gf));
    L{end+1} = '## 2. S-5 关口（非 ML 运行；关口只用测试点）';
    L{end+1} = '';
    if isfield(G, 'medKEnd')
        L{end+1} = sprintf('- U2 步数中位（测试点）：C0 %.0f，C1 %.0f，C2 %.0f，C3 %.0f，神谕 %.0f', G.medKEnd);
        L{end+1} = sprintf('- 热启动：上限中位 %.1f%%（门槛 ≥ 30%%），常规之后剩下的空间中位 %.1f 个百分点（门槛 ≥ 10）→ %s', ...
                           100*G.medUpper, 100*G.medRest, yn(G.warmOpen));
        L{end+1} = sprintf('- 快速探索（修复 20 次）：可行率 C1 %.0f%%、C2 %.0f%%、C3 %.0f%%；目标差距中位 C1 %.3f%%、C2 %.3f%%、C3 %.3f%%；最好 %s → %s', ...
                           100*G.u1Feas, 100*G.u1MedGap, G.u1Best, yn(G.fastOpen));
        L{end+1} = sprintf('- 同预算的 F（20 次）：可行率 %.0f%%，目标差距中位 %.3f%%', 100*G.f20Feas, 100*G.f20MedGap);
        L{end+1} = sprintf('- **G-R3：%s**', tern(G.open, '至少一种用法留有空间', '两种用法都没有空间'));
        if isfield(G, 'u3Conv400')
            L{end+1} = sprintf('- 只报告：收敛且自身可行 C0 %.0f%%、C1 %.0f%%、C2 %.0f%%、C3 %.0f%%、神谕 %.0f%%；400 步内收敛 C0 %.0f%%、C1 %.0f%%、C2 %.0f%%、C3 %.0f%%、神谕 %.0f%%', ...
                               100*G.u2ConvFeas, 100*G.u3Conv400);
            L{end+1} = sprintf('- 只报告：与 C0 最优设计不同单元的比例（中位）C1 %.2f%%、C2 %.2f%%、C3 %.2f%%、神谕 %.2f%%；F20 复现核对 %d', ...
                               100*G.medDiffC0(2:5), G.f20SameAll);
        end
        L{end+1} = '';
    end
    P = G.points;  if iscell(P); P = [P{:}]; end
    L{end+1} = '每点：U2 步数（未收敛记 1000）与相对 J_ref 的目标差；U1 为修复后的目标差（失败记 ×）与所用求解次数；F20 为 20 次后的目标差与是否自身可行。';
    L{end+1} = '';
    L{end+1} = '| 点 | 集合 | k | 步数 C0 / C1 / C2 / C3 / 神谕 | 上限 | 剩下 | J_ref | U1 C1 | U1 C2 | U1 C3 | F20 | 不同单元 C1 / C2 / C3 / 神谕 |';
    L{end+1} = '|---|---|---|---|---|---|---|---|---|---|---|---|';
    for x = P(:).'
        u1 = cell(1,3);
        for j = 1:3
            if x.u1ok(j); u1{j} = sprintf('%+.2f%%（%d）', 100*x.u1gap(j), x.u1n(j)); else; u1{j} = sprintf('×（%d）', x.u1n(j)); end
        end
        L{end+1} = sprintf('| %s | %s | %d | %s | %.0f%% | %.0f%% | %.5f | %s | %s | %s | %+.2f%% %s | %s |', x.id, setName(x.set), x.k, ...
            strjoin(arrayfun(@(v) sprintf('%d', v), x.kEnd, 'uni', 0), ' / '), 100*num(x.upper), 100*num(x.rest), num(x.Jref), ...
            u1{:}, 100*num(x.f20gap), tern(num(x.f20feas) == 1, '可行', '不可行'), ...
            strjoin(arrayfun(@(v) sprintf('%.1f%%', 100*v), x.diffC0(2:5), 'uni', 0), ' / ')); %#ok<AGROW>
    end
    L{end+1} = '';
end

%% 3. supporting tasks
sf = fullfile(outDir, 'support.json');
if exist(sf, 'file')
    U = jsondecode(fileread(sf));
    L{end+1} = '## 3. 支撑任务';
    L{end+1} = '';
    L{end+1} = '### R1-1 同一理想预测器（θ = 0.9）在不同基线下的节省（ΣT_step，k > 20）';
    L{end+1} = '';
    R1 = U.R1_1;  if iscell(R1); R1 = [R1{:}]; end
    for x = R1(:).'
        pr = cellstr(x.preds);  bl = cellstr(x.baselines);
        L{end+1} = sprintf('**%s**（Re %.3g，%d 网格，%s，k > 20 帧 %d）', x.tag, x.Re, x.mesh, ...
                           tern(x.isDecision, '判定集', '只报告'), x.nFramesLate); %#ok<AGROW>
        L{end+1} = '';
        L{end+1} = ['| 基线 | ΣT (s) | ' strjoin(pr(:).', ' | ') ' |'];
        L{end+1} = ['|---|---|' repmat('---|', 1, numel(pr))];
        sav = reshape(x.saving, numel(bl), numel(pr));
        for b = 1:numel(bl)
            L{end+1} = sprintf('| %s | %.1f | %s |', bl{b}, x.sumTbase(b), ...
                strjoin(arrayfun(@(v) sprintf('%+.1f%%', 100*v), sav(b,:), 'uni', 0), ' | ')); %#ok<AGROW>
        end
        L{end+1} = '';
    end
    L{end+1} = '### R2-c 压降低估（N 线闭环的跳过步）';
    L{end+1} = '';
    L{end+1} = '| 起点 | 跳过步 | 低估占比 | u 的 95% | u 的 99% | 低估者 95% | 低估者 99% | 最大低估 |';
    L{end+1} = '|---|---|---|---|---|---|---|---|';
    R2 = U.R2_c;  if iscell(R2); R2 = [R2{:}]; end
    for x = R2(:).'
        L{end+1} = sprintf('| %s | %d | %.1f%% | %.2f%% | %.2f%% | %.2f%% | %.2f%% | %.2f%% |', x.start, x.nSkip, ...
            100*x.fracUnder, 100*x.q95, 100*x.q99, 100*x.q95cond, 100*x.q99cond, 100*x.worst); %#ok<AGROW>
    end
    L{end+1} = '';
    L{end+1} = 'u = max(0, −e)，e = (预测压降 − 真实压降) / 真实压降；"低估者"只取 e < 0 的步。';
    L{end+1} = '';
end

fid = fopen(fullfile(outDir, 'R3_tables.md'), 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', L{:});  fclose(fid);
fprintf('写出 %s（%d 行）\n', fullfile(outDir, 'R3_tables.md'), numel(L));
end

function s = setName(s)
switch s
    case 'train'; s = '训练';
    case 'test';  s = '测试';
    case 'slice'; s = '切片';
end
end
function s = lst(c); if isempty(c); s = '无'; else; s = strjoin(c, '、'); end; end
function v = num(v); if isempty(v); v = NaN; end; v = double(v); end      % JSON null -> []
function s = yn(b); if b; s = '成立'; else; s = '不成立'; end; end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
