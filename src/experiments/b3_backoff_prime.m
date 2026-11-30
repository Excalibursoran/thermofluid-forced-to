function S = b3_backoff_prime(varargin)
% b3_backoff_prime  Experiment B': the tightened limit (1 - m) dpMax at EVERY step
% (registered docs/preregistration.md, 2026-10-17 13:45:52).  A different, more
% conservative problem than P3's -- the fair comparator is F on the SAME tightened
% problem (F_m), never F on the original one.
%
%   S = b3_backoff_prime('part', 'smoke')                 % K-B'1, K-B'2
%   S = b3_backoff_prime('part', 'run', 'starts', {'I1'})  % NN x {2%, 5%, adaptive} and F_m x {2%, 5%}
%   S = b3_backoff_prime('part', 'fadapt')                % F at each adaptive run's m_end (report only)
%   S = b3_backoff_prime('part', 'report')
%
%   Output: results/backoff/Bp_NN_<level>_<start>.mat, Bp_F_<level>_<start>.mat,
%           Bp_F_madapt_<start>.mat, smoke_prime.json, backoff_prime.json, Bp_tables.md

p = inputParser;
p.addParameter('part', 'run');
p.addParameter('starts', {'I1','I2','I3','I4'});
p.addParameter('levels', {'m002','m005','adapt'});
p.addParameter('threads', 3);
p.addParameter('outDir', fullfile('results','backoff'));
p.parse(varargin{:});  q = p.Results;

LV = struct('m002',0.02,'m005',0.05,'adapt','adaptive');
LVORDER = {'m002','m005','adapt'};
JSTAR = 5.06320;
maxNumCompThreads(q.threads);
if ~exist(q.outDir, 'dir'); mkdir(q.outDir); end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
runsDir = fullfile(root, 'ml', 'runs');
Sum = jsondecode(fileread(fullfile(runsDir, 'summary.json')));
nnS = @(s) struct('weights', fullfile(runsDir, sprintf('fold_%s_b%d.pt', s, Sum.folds.(s).pick)), 'base', Sum.folds.(s).pick);
o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
base = struct('jStar', JSTAR, 'verbose', 200, 'diag', true, 'warmup', 20, 'period', 4, 'maxIter', 600, 'dpBackoffTrue', true);
prov = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, 'threads', q.threads, ...
              'version', strtrim(fileread(fullfile(root,'VERSION'))), ...
              'sha256_skipRun', fileSha256(which('skipRun')), 'sha256_fullOrderRun', fileSha256(which('fullOrderRun')), ...
              'sha256_evalDesign', fileSha256(which('evalDesign')), 'sha256_nnPredict', fileSha256(which('nnPredict')), ...
              'sha256_script', fileSha256([mfilename('fullpath') '.m']), 'weights', struct());
for s = {'I1','I2','I3','I4'}
    w = nnS(s{1});  prov.weights.(s{1}) = struct('file', w.weights, 'base', w.base, 'sha256', fileSha256(w.weights));
end
tight = @(m) setfield(o, 'dpMax', (1 - m)*o.dpMax); %#ok<SFLD>

switch q.part
%% ------------------------------------------------------------------ smoke
case 'smoke'
    % K-B'1: F with dpBackoffTrue == fullOrderRun on the tightened problem, bit for bit
    o2 = tight(0.05);
    Rf = fullOrderRun(L.I.I2, FE, o2, struct('maxIter',12,'verbose',0,'label','KBp1-F'));
    Rs = skipRun(L.I.I2, FE, o, struct('method','F','maxIter',12,'checkpoints',[],'verbose',0,'label','KBp1-S', ...
                                       'dpBackoff',0.05,'dpBackoffTrue',true));
    kb1 = struct('J', isequal(Rf.hist.J, Rs.hist.J), 'gV', isequal(Rf.hist.gV, Rs.hist.gV), 'gp', isequal(Rf.hist.gp, Rs.hist.gp), ...
                 'step', isequal(Rf.hist.stepRms, Rs.hist.stepRms), 'kkt', isequal(Rf.hist.kkt, Rs.hist.kkt), ...
                 'mBackAll', all(Rs.hist.mBack == 0.05), 'gpOrigRecorded', all(~isnan(Rs.hist.gpOrig)));
    kb1.pass = kb1.J && kb1.gV && kb1.gp && kb1.step && kb1.kkt && kb1.mBackAll && kb1.gpOrigRecorded;
    fprintf('\nK-B''1（F + 全程收紧 5%% 与 fullOrderRun(o₂) 12 步逐位相同）：J %d gV %d gp %d 步长 %d KKT %d | mBack 全 0.05 %d gpOrig 有记录 %d -> %s\n', ...
            kb1.J, kb1.gV, kb1.gp, kb1.step, kb1.kkt, kb1.mBackAll, kb1.gpOrigRecorded, tern(kb1.pass,'通过','**未通过**'));
    % K-B'2: the experiment-B path is untouched
    opt = base;  opt.dpBackoffTrue = false;  opt.method = 'NN';  opt.dpBackoff = 0.05;  opt.maxIter = 30;
    opt.nn = nnS('I1');  opt.label = 'KBp2 I1-NN m5% B-path';
    R2 = skipRun(L.I.I1, FE, o, opt);
    Ref = load(fullfile(q.outDir, 'B_NN_m005_I1.mat'));
    kb2 = struct('sameXsum', isequal(R2.hist.xsum(1:30,:), Ref.R.hist.xsum(1:30,:)), 'sameGp', isequal(R2.hist.gp(1:30), Ref.R.hist.gp(1:30)), ...
                 'sameMBack', isequal(R2.hist.mBack(1:30), Ref.R.hist.mBack(1:30)));
    kb2.pass = kb2.sameXsum && kb2.sameGp && kb2.sameMBack;
    fprintf('K-B''2（dpBackoffTrue = false 的前 30 步与已存 B_NN_m005_I1 逐位相同）：xsum %d gp %d mBack %d -> %s\n', ...
            kb2.sameXsum, kb2.sameGp, kb2.sameMBack, tern(kb2.pass,'通过','**未通过**'));
    S = struct('KBp1', kb1, 'KBp2', kb2, 'pass', kb1.pass && kb2.pass, 'provenance', prov);
    writeJson(fullfile(q.outDir, 'smoke_prime.json'), S);
    fprintf('冒烟 %s\n', tern(S.pass, '全部通过', '**有未通过项，不得进入 run**'));

%% -------------------------------------------------------------------- run
case 'run'
    S = {};
    for s = q.starts
        for lv = q.levels
            fn = fullfile(q.outDir, sprintf('Bp_NN_%s_%s.mat', lv{1}, s{1}));
            if exist(fn, 'file'); fprintf('  已存在，跳过：%s\n', fn); else
                opt = base;  opt.method = 'NN';  opt.dpBackoff = LV.(lv{1});  opt.nn = nnS(s{1});
                opt.label = sprintf('%s-NN-%s-全程', s{1}, lv{1});
                R = skipRun(L.I.(s{1}), FE, o, opt);
                R.start = s{1};  R.level = lv{1};  R.mValue = LV.(lv{1});  R.provenance = prov;
                save(fn, 'R');  S{end+1} = summarise(R); %#ok<AGROW>
            end
            if ~strcmp(lv{1}, 'adapt')
                fn = fullfile(q.outDir, sprintf('Bp_F_%s_%s.mat', lv{1}, s{1}));
                if exist(fn, 'file'); fprintf('  已存在，跳过：%s\n', fn); else
                    Rf = fullOrderRun(L.I.(s{1}), FE, tight(LV.(lv{1})), struct('maxIter',1000,'verbose',200, ...
                                      'label', sprintf('%s-F_m-%s', s{1}, lv{1})));
                    Rf.start = s{1};  Rf.level = lv{1};  Rf.mValue = LV.(lv{1});  Rf.provenance = prov;
                    save(fn, 'Rf');
                end
            end
        end
    end
    if ~isempty(S); S = [S{:}]; end

%% ----------------------------------------------------------------- fadapt
case 'fadapt'
    S = {};
    for s = q.starts
        Ln = load(fullfile(q.outDir, sprintf('Bp_NN_adapt_%s.mat', s{1})));  Rn = Ln.R;
        mEnd = Rn.hist.mBack(end);                            % the m in force at the last step
        if mEnd == 0; mEnd = max(Rn.hist.mBack); end
        fn = fullfile(q.outDir, sprintf('Bp_F_madapt_%s.mat', s{1}));
        if exist(fn, 'file'); fprintf('  已存在，跳过：%s\n', fn); continue; end
        Rf = fullOrderRun(L.I.(s{1}), FE, tight(mEnd), struct('maxIter',1000,'verbose',200,'label',sprintf('%s-F_madapt', s{1})));
        Rf.start = s{1};  Rf.level = 'adapt';  Rf.mValue = mEnd;  Rf.provenance = prov;
        save(fn, 'Rf');  S{end+1} = struct('start', s{1}, 'mEnd', mEnd, 'kEnd', Rf.kEnd, 'J', Rf.final.J, 'converged', Rf.converged); %#ok<AGROW>
    end
    if ~isempty(S); S = [S{:}]; end

%% ----------------------------------------------------------------- report
case 'report'
    FEf = abSetupThermofluid(reference_case(192));
    rows = {};  Frows = {};
    for lv = LVORDER
        for s = {'I1','I2','I3','I4'}
            % F_m
            if strcmp(lv{1}, 'adapt'); fnF = fullfile(q.outDir, sprintf('Bp_F_madapt_%s.mat', s{1}));
            else; fnF = fullfile(q.outDir, sprintf('Bp_F_%s_%s.mat', lv{1}, s{1})); end
            Fm = struct('level', lv{1}, 'start', s{1}, 'm', NaN, 'kEnd', NaN, 'J', NaN, 'converged', false, 'dp', NaN, 'priceJ', NaN);
            if exist(fnF, 'file')
                Lf = load(fnF);  Rf = Lf.Rf;
                Fm.m = Rf.mValue;  Fm.kEnd = Rf.kEnd;  Fm.J = Rf.final.J;  Fm.converged = Rf.converged;  Fm.dp = Rf.final.dp;
                Fm.priceJ = (Rf.final.J - JSTAR)/JSTAR;
            end
            Frows{end+1} = Fm; %#ok<AGROW>
            % NN
            fn = fullfile(q.outDir, sprintf('Bp_NN_%s_%s.mat', lv{1}, s{1}));
            if ~exist(fn, 'file'); continue; end
            Lr = load(fn);  R = Lr.R;  r = summarise(R);
            r.F = Fm;
            r.lossVsFm = NaN;  r.ratio335 = NaN;  r.ratio39 = NaN;  r.marginOrig = NaN;
            r.cost335 = R.nTrue + 0.335*R.nSkip;  r.cost39 = R.nTrue + 0.39*R.nSkip;  r.JrefNote = '';
            r.crisp = struct('V',NaN,'gV',NaN,'dp96',NaN,'gpOrig96',NaN,'J96',NaN,'feasibleOrig96',false);
            if R.converged
                Jref = Fm.J;  r.JrefNote = '同起点 F_m';
                if ~Fm.converged || isnan(Fm.J)
                    % fall back to the best converged F_m of the same level
                    allF = [Frows{:}];  cand = allF(strcmp({allF.level}, lv{1}) & [allF.converged]);
                    if ~isempty(cand); Jref = min([cand.J]); r.JrefNote = '同档收敛 F_m 的最小 J（同起点 F_m 未收敛）'; else; Jref = NaN; r.JrefNote = '无 F_m 可比'; end
                end
                r.lossVsFm = (R.final.J - Jref)/Jref;
                r.cost335 = R.nTrue + 0.335*R.nSkip;  r.cost39 = R.nTrue + 0.39*R.nSkip;
                r.ratio335 = r.cost335/Fm.kEnd;  r.ratio39 = r.cost39/Fm.kEnd;
                r.marginOrig = -(R.final.dp/o.dpMax - 1);
                E = evalDesign(R.xFinal, FE, o);
                C = crispReanalysis(E.rho, FE, FEf, o, 'vol');
                r.crisp = struct('V',C.V,'gV',C.gV,'dp96',C.coarse.dp,'gpOrig96',C.coarse.gp,'J96',C.coarse.J, ...
                                 'feasibleOrig96', max(C.gV, C.coarse.gp) <= 1e-3);
            end
            rows{end+1} = r; %#ok<AGROW>
        end
    end
    rows = [rows{:}];  Frows = [Frows{:}];
    % the adaptive F rows (fadapt) may be missing if run before 'fadapt'
    V = struct();  V.perLevel = struct('level',{},'nConvNN',{},'nConvF',{},'kEndNN',{},'kEndF',{},'mEndMedian',{});
    for lv = LVORDER
        nn = rows(strcmp({rows.level}, lv{1}));  ff = Frows(strcmp({Frows.level}, lv{1}));
        V.perLevel(end+1) = struct('level', lv{1}, 'nConvNN', nnz([nn.converged]), 'nConvF', nnz([ff.converged]), ...
                                   'kEndNN', [nn.kEnd], 'kEndF', [ff.kEnd], 'mEndMedian', median([nn.mEnd]));
    end
    passLv = {V.perLevel([V.perLevel.nConvNN] >= 3).level};
    V.HBp1 = ~isempty(passLv);  V.mStar = '';
    if V.HBp1
        % smallest m; adaptive ordered by its median m_end
        mval = cellfun(@(l) tern(strcmp(l,'adapt'), V.perLevel(strcmp({V.perLevel.level},'adapt')).mEndMedian, LV.(l)), passLv);
        [~, i] = min(mval);  V.mStar = passLv{i};
        cv = rows(strcmp({rows.level}, V.mStar) & [rows.converged]);
        V.HBp2 = median([cv.lossVsFm]) <= 1e-3;
        V.HBp3 = nnz([cv.ratio335] <= 0.9) >= 3;
        V.mStarLossMedian = median([cv.lossVsFm]);  V.mStarRatio335 = [cv.ratio335];
    else
        V.HBp2 = NaN;  V.HBp3 = NaN;
    end
    fprintf('\n=== 实验 B′ 判定 ===\n');
    for i = 1:numel(V.perLevel)
        pl = V.perLevel(i);
        fprintf('  %-6s NN 收敛 %d/4（kEnd %s）  F_m 收敛 %d/4（kEnd %s）  自适应 m_end 中位 %.4f\n', pl.level, pl.nConvNN, mat2str(pl.kEndNN), pl.nConvF, mat2str(pl.kEndF), pl.mEndMedian);
    end
    fprintf('  H-B′1（存在某档 NN ≥ 3/4 收敛）：%s', tern(V.HBp1,'成立','不成立'));
    if V.HBp1
        fprintf('，m* = %s\n  H-B′2（m* 档 (J − J*_m)/J*_m 中位 ≤ 0.1%%）：%s（中位 %+.4f%%）\n  H-B′3（m* 档 cost/cost_Fm ≤ 0.9 于 ≥ 3/4）：%s（%s）\n', ...
                V.mStar, tern(V.HBp2,'成立','不成立'), 100*V.mStarLossMedian, tern(V.HBp3,'成立','不成立'), mat2str(round(V.mStarRatio335,3)));
    else
        fprintf('\n');
    end
    S = struct('rows', rows, 'F', Frows, 'verdict', V, 'jStar', JSTAR, 'r', [0.335 0.39], 'provenance', prov);
    writeJson(fullfile(q.outDir, 'backoff_prime.json'), S);
    writeTables(fullfile(q.outDir, 'Bp_tables.md'), rows, Frows, V, LVORDER);
    fprintf('写出 backoff_prime.json、Bp_tables.md\n');
otherwise
    error('b3_backoff_prime:part', '未知 part %s', q.part);
end
end

%% ------------------------------------------------------------------ helpers
function r = summarise(R)
H = R.hist;  t = H.isTrue;  late = (1:numel(t)).' > 20;  sk = ~t;
if isfield(H, 'err'); own = median(abs(H.err.dpRel(sk & ~isnan(H.err.dpRel)))); else; own = NaN; end
mb = H.mBack;  mEnd = mb(end);  if mEnd == 0; mEnd = max(mb); end
r = struct('method', R.method, 'level', R.level, 'start', R.start, 'converged', R.converged, 'kEnd', R.kEnd, ...
           'nTrue', R.nTrue, 'nSkip', R.nSkip, 'Jfinal', R.final.J, 'dpFinal', R.final.dp, 'VFinal', R.final.V, ...
           'gpViolTight', mean(H.gp(t & late) > 1e-3), 'gpViolOrig', mean(H.gpOrig(t & late) > 1e-3), ...
           'gVViolTrue', mean(H.gV(t & late) > 1e-3), 'ownAbsDpRel', own, ...
           'mMedian', median(mb(mb > 0)), 'mEnd', mEnd, 'cEnd', double(H.c(end,:)), 'kktEnd', H.kkt(find(t, 1, 'last')));
if isempty(r.mMedian); r.mMedian = 0; end
fprintf('  NN %-6s %s（全程）：%s k=%3d（真实 %3d / 跳过 %3d）J %.5f | 真实步超限：收紧上限 %3.0f%%，原上限 %3.0f%% | m 中位 %.4f 末 %.4f | 自身轨迹|dp 误差| %.4f\n', ...
        r.level, r.start, tern(r.converged,'收敛  ','未收敛'), r.kEnd, r.nTrue, r.nSkip, r.Jfinal, 100*r.gpViolTight, 100*r.gpViolOrig, r.mMedian, r.mEnd, r.ownAbsDpRel);
end

function writeTables(fn, rows, Frows, V, LVORDER)
fid = fopen(fn, 'w', 'n', 'UTF-8');
fprintf(fid, '# 实验 B′ 结果表（由 b3_backoff_prime(''part'',''report'') 生成，%s）\n\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));
fprintf(fid, 'J* = 5.06320（原问题）。F_m = 全求解解同一收紧问题；cost = nTrue + r·nSkip，r = 0.335（括号内 0.39），对照 F_m 的步数。\n\n');
fprintf(fid, '## F_m（对照）\n\n| 档 | 起点 | m | 收敛 | 步数 | J*_m | (J*_m − J*)/J* |\n|---|---|---|---|---|---|---|\n');
for i = 1:numel(Frows)
    f = Frows(i);
    if isnan(f.kEnd); fprintf(fid, '| %s | %s | 缺 | | | | |\n', f.level, f.start); continue; end
    fprintf(fid, '| %s | %s | %.4f | %s | %d | %.5f | %+.3f%% |\n', f.level, f.start, f.m, tern(f.converged,'是','否'), f.kEnd, f.J, 100*f.priceJ);
end
fprintf(fid, '\n## NN（全程收紧）\n\n| 档 | 起点 | 收敛 | kEnd | 真实 | 跳过 | J | (J − J*_m)/J*_m | cost/cost_Fm | 真实步超限（收紧 / 原） | 原上限余量 | m 中位 / 末 | 清晰化(保体积) gV / gp(原) | J*_m 来源 |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for i = 1:numel(rows)
    r = rows(i);
    fprintf(fid, '| %s | %s | %s | %d | %d | %d | %.5f | %s | %s | %.0f%% / %.0f%% | %s | %.4f / %.4f | %s | %s |\n', r.level, r.start, tern(r.converged,'是','否'), ...
            r.kEnd, r.nTrue, r.nSkip, r.Jfinal, tern(r.converged, sprintf('%+.4f%%', 100*r.lossVsFm), '—'), ...
            tern(r.converged, sprintf('%.3f (%.3f)', r.ratio335, r.ratio39), '—'), 100*r.gpViolTight, 100*r.gpViolOrig, ...
            tern(r.converged, sprintf('%.2f%%', 100*r.marginOrig), '—'), r.mMedian, r.mEnd, ...
            tern(r.converged, sprintf('%+.1e / %+.1e%s', r.crisp.gV, r.crisp.gpOrig96, tern(r.crisp.feasibleOrig96,'',' **越界**')), '—'), ...
            tern(r.converged, r.JrefNote, '—'));
end
fprintf(fid, '\n## 按档汇总\n\n| 档 | NN 收敛 | F_m 收敛 | 自适应 m_end 中位 |\n|---|---|---|---|\n');
for i = 1:numel(V.perLevel)
    fprintf(fid, '| %s | %d/4 | %d/4 | %.4f |\n', V.perLevel(i).level, V.perLevel(i).nConvNN, V.perLevel(i).nConvF, V.perLevel(i).mEndMedian);
end
fprintf(fid, '\nH-B′1 %s', tern(V.HBp1,'成立','不成立'));
if V.HBp1
    fprintf(fid, '（m* = %s）；H-B′2 %s（(J − J*_m)/J*_m 中位 %+.4f%%）；H-B′3 %s（cost/cost_Fm %s）\n', V.mStar, tern(V.HBp2,'成立','不成立'), ...
            100*V.mStarLossMedian, tern(V.HBp3,'成立','不成立'), mat2str(round(V.mStarRatio335,3)));
else
    fprintf(fid, '\n');
end
fclose(fid);
end

function writeJson(fn, S); fid = fopen(fn, 'w');  fwrite(fid, jsonencode(S));  fclose(fid); end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
