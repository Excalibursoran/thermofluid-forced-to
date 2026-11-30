function S = b1_backoff(varargin)
% b1_backoff  Experiment B: pressure-drop constraint back-off at skipped steps
% (registered docs/preregistration.md, 2026-10-17 13:06:11, before any code change).
%
%   S = b1_backoff('part', 'smoke')              % K-B1, K-B2 (must pass before 'run')
%   S = b1_backoff('part', 'run', 'starts', {'I1'})   % the registered grid, or a slice of it
%   S = b1_backoff('part', 'report')             % B1-B4 tables, remedy runs, crisp check
%
%   Grid (48 runs, fixed): levels m = 0.5 / 1 / 2 / 5 / 10.7 % and 'adaptive',
%   starts I1-I4, methods NN (whole physics skipped, leave-one-start-out weights,
%   base 32) and H (hold) as the control.  Protocol = the N-line closed loop
%   (P4: warmup 20, period 4, maxIter 600, jStar 5.06320, 3 threads, diagnostic
%   mode on -- the truth is recorded at every step and never used).  F and ANN
%   are not re-run: results/P3/run_I*.mat and results/nn/cl_ANN_I*.mat.
%
%   'run' may be split over several MATLAB processes (one start each); the
%   wall-clock of these runs is used for NOTHING.  Existing result files are not
%   recomputed (a crashed process is resumed, never re-rolled).
%
%   Output: results/backoff/B_<method>_<level>_<start>.mat, smoke.json,
%           backoff.json, B_tables.md (markdown tables for docs/backoff_B.md).

p = inputParser;
p.addParameter('part', 'run');
p.addParameter('starts', {'I1','I2','I3','I4'});
p.addParameter('methods', {'NN','H'});
p.addParameter('levels', {'m0005','m001','m002','m005','m0107','adapt'});
p.addParameter('threads', 3);
p.addParameter('outDir', fullfile('results','backoff'));
p.parse(varargin{:});  q = p.Results;

LV = struct('m0005',0.005,'m001',0.01,'m002',0.02,'m005',0.05,'m0107',0.107,'adapt','adaptive');
LVORDER = {'m0005','m001','m002','m005','m0107','adapt'};
JSTAR = 5.06320;
maxNumCompThreads(q.threads);
if ~exist(q.outDir, 'dir'); mkdir(q.outDir); end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
runsDir = fullfile(root, 'ml', 'runs');
Sum = jsondecode(fileread(fullfile(runsDir, 'summary.json')));
nnS = @(s) struct('weights', fullfile(runsDir, sprintf('fold_%s_b%d.pt', s, Sum.folds.(s).pick)), ...
                  'base', Sum.folds.(s).pick);
o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
base = struct('jStar', JSTAR, 'verbose', 200, 'diag', true, 'warmup', 20, 'period', 4, 'maxIter', 600);
prov = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, 'threads', q.threads, ...
              'version', strtrim(fileread(fullfile(root,'VERSION'))), ...
              'sha256_skipRun', fileSha256(which('skipRun')), 'sha256_evalPredicted', fileSha256(which('evalPredicted')), ...
              'sha256_nnPredict', fileSha256(which('nnPredict')), 'sha256_script', fileSha256([mfilename('fullpath') '.m']), ...
              'weights', struct());
for s = {'I1','I2','I3','I4'}
    w = nnS(s{1});  prov.weights.(s{1}) = struct('file', w.weights, 'base', w.base, 'sha256', fileSha256(w.weights));
end

switch q.part
%% ------------------------------------------------------------------ smoke
case 'smoke'
    % K-B1: m = 0 reproduces the stored NN closed loop bit for bit
    opt = base;  opt.method = 'NN';  opt.label = 'K-B1 I1-NN m0';  opt.nn = nnS('I1');  opt.dpBackoff = 0;
    R = skipRun(L.I.I1, FE, o, opt);
    Ref = load(fullfile('results','nn','cl_NN_I1.mat'));
    kb1 = struct('sameXsum', isequal(R.hist.xsum, Ref.R.hist.xsum), 'sameGp', isequal(R.hist.gp, Ref.R.hist.gp), ...
                 'sameWeights', strcmp(R.nn.sha256, Ref.R.nn.sha256), 'kEnd', R.kEnd, 'kEndRef', Ref.R.kEnd, ...
                 'mBackAllZero', all(R.hist.mBack == 0));
    kb1.pass = kb1.sameXsum && kb1.sameGp && kb1.sameWeights && kb1.mBackAllZero;
    fprintf('\nK-B1（m = 0 与已存 cl_NN_I1 逐位相同）：xsum %d  gp %d  权重 %d  mBack 全 0 %d -> %s\n', ...
            kb1.sameXsum, kb1.sameGp, kb1.sameWeights, kb1.mBackAllZero, tern(kb1.pass, '通过', '**未通过**'));
    % K-B2: the back-off does exactly what it says, at skipped steps only
    opt = base;  opt.method = 'NN';  opt.label = 'K-B2 I1-NN m5% 30 steps';  opt.nn = nnS('I1');
    opt.dpBackoff = 0.05;  opt.maxIter = 30;
    R2 = skipRun(L.I.I1, FE, o, opt);  H = R2.hist;  sk = ~H.isTrue;  t = H.isTrue;
    relScale = max(abs((H.gp(sk) + 1)*(1 - 0.05) - (H.gpPred(sk) + 1)) ./ abs(H.gpPred(sk) + 1));
    tt = t & ~isnan(H.err.gpTrue);
    kb2 = struct('nSkip', nnz(sk), 'relScale', relScale, 'mBackTrueZero', all(H.mBack(t) == 0), ...
                 'mBackSkip', all(H.mBack(sk) == 0.05), 'gpTrueEqual', isequal(H.gp(tt), H.err.gpTrue(tt)), 'nTrueChecked', nnz(tt));
    kb2.pass = kb2.nSkip > 0 && relScale <= 1e-12 && kb2.mBackTrueZero && kb2.mBackSkip && kb2.gpTrueEqual;
    fprintf('K-B2（m = 5%%，30 步）：跳过步 %d，(g_p+1)(1-m) 对 (g_pred+1) 相对差 %.1e，真实步 m = 0 %d，跳过步 m = 0.05 %d，真实步 g_p = 真值 %d（核对 %d 步）-> %s\n', ...
            kb2.nSkip, relScale, kb2.mBackTrueZero, kb2.mBackSkip, kb2.gpTrueEqual, kb2.nTrueChecked, tern(kb2.pass, '通过', '**未通过**'));
    S = struct('KB1', kb1, 'KB2', kb2, 'pass', kb1.pass && kb2.pass, 'provenance', prov);
    writeJson(fullfile(q.outDir, 'smoke.json'), S);
    fprintf('冒烟 %s\n', tern(S.pass, '全部通过', '**有未通过项，不得进入 run**'));

%% -------------------------------------------------------------------- run
case 'run'
    S = {};
    for s = q.starts
        for mth = q.methods
            for lv = q.levels
                fn = fullfile(q.outDir, sprintf('B_%s_%s_%s.mat', mth{1}, lv{1}, s{1}));
                if exist(fn, 'file')
                    fprintf('  已存在，跳过：%s\n', fn);  continue;
                end
                opt = base;  opt.method = mth{1};  opt.dpBackoff = LV.(lv{1});
                opt.label = sprintf('%s-%s-%s', s{1}, mth{1}, lv{1});
                if strcmp(mth{1}, 'NN'); opt.nn = nnS(s{1}); end
                R = skipRun(L.I.(s{1}), FE, o, opt);
                R.start = s{1};  R.level = lv{1};  R.mValue = LV.(lv{1});  R.provenance = prov;
                save(fn, 'R');
                S{end+1} = summarise(R, JSTAR); %#ok<AGROW>
            end
        end
    end
    S = [S{:}];

%% ----------------------------------------------------------------- report
case 'report'
    FEf = abSetupThermofluid(reference_case(192));
    % F reference per start (P3 full-order runs)
    Fk = struct();  FJ = struct();
    for s = {'I1','I2','I3','I4'}
        Lf = load(fullfile('results','P3',sprintf('run_%s.mat', s{1})));  f = fieldnames(Lf);  Rf = Lf.(f{1});
        Fk.(s{1}) = Rf.kEnd;  FJ.(s{1}) = Rf.final.J;
    end
    rows = {};  missing = {};
    for mth = {'NN','H'}
        for lv = LVORDER
            for s = {'I1','I2','I3','I4'}
                fn = fullfile(q.outDir, sprintf('B_%s_%s_%s.mat', mth{1}, lv{1}, s{1}));
                if ~exist(fn, 'file'); missing{end+1} = fn; continue; end %#ok<AGROW>
                Lr = load(fn);  R = Lr.R;
                r = summarise(R, JSTAR);
                r.kF = Fk.(s{1});  r.JF = FJ.(s{1});
                r.cost335 = R.nTrue + 0.335*R.nSkip;  r.cost39 = R.nTrue + 0.39*R.nSkip;
                r.ratio335 = r.cost335/r.kF;  r.ratio39 = r.cost39/r.kF;
                if ~R.converged; r.ratio335 = NaN; r.ratio39 = NaN; end
                % B4: crisp feasibility of the converged design (volume-preserving threshold, 96 only)
                r.crisp = struct('V',NaN,'gV',NaN,'dp96',NaN,'gp96',NaN,'J96',NaN,'feasible96',false);
                r.remedy = struct('kAdd',NaN,'J',NaN,'converged',false,'loss',NaN);
                if R.converged
                    E = evalDesign(R.xFinal, FE, o);
                    C = crispReanalysis(E.rho, FE, FEf, o, 'vol');
                    r.crisp = struct('V',C.V,'gV',C.gV,'dp96',C.coarse.dp,'gp96',C.coarse.gp,'J96',C.coarse.J, ...
                                     'feasible96', max(C.gV, C.coarse.gp) <= 1e-3);
                end
                rows{end+1} = r; %#ok<AGROW>
            end
        end
    end
    rows = [rows{:}];
    if ~isempty(missing); fprintf('缺 %d 个结果文件（报告为部分结果）\n', numel(missing)); end

    % remedy runs (recorded separately, not part of B1/B2): F from the converged
    % back-off design with the ORIGINAL dpMax
    for i = 1:numel(rows)
        if ~rows(i).converged; continue; end
        fnR = fullfile(q.outDir, sprintf('Bremedy_%s_%s_%s.mat', rows(i).method, rows(i).level, rows(i).start));
        if exist(fnR, 'file')
            Lx = load(fnR);  Rr = Lx.Rr;
        else
            Lr = load(fullfile(q.outDir, sprintf('B_%s_%s_%s.mat', rows(i).method, rows(i).level, rows(i).start)));
            Rr = fullOrderRun(Lr.R.xFinal, FE, o, struct('maxIter', 600, 'verbose', 200, ...
                              'label', sprintf('remedy %s-%s-%s', rows(i).start, rows(i).method, rows(i).level)));
            Rr.from = struct('method', rows(i).method, 'level', rows(i).level, 'start', rows(i).start);
            save(fnR, 'Rr');
        end
        rows(i).remedy = struct('kAdd', Rr.kEnd, 'J', Rr.final.J, 'converged', Rr.converged, ...
                                'loss', (Rr.final.J - JSTAR)/JSTAR);
    end

    % ---- verdicts (registered 2026-10-17 13:06:11) ----
    V = struct();
    V.perLevel = struct('level',{},'m',{},'nConvNN',{},'nConvH',{},'kEndNN',{},'kEndH',{});
    for lv = LVORDER
        nn = rows(strcmp({rows.method},'NN') & strcmp({rows.level},lv{1}));
        hh = rows(strcmp({rows.method},'H')  & strcmp({rows.level},lv{1}));
        V.perLevel(end+1) = struct('level', lv{1}, 'm', LV.(lv{1}), 'nConvNN', nnz([nn.converged]), 'nConvH', nnz([hh.converged]), ...
                                   'kEndNN', [nn.kEnd], 'kEndH', [hh.kEnd]);
    end
    passLv = {V.perLevel([V.perLevel.nConvNN] >= 3).level};
    V.HB1 = ~isempty(passLv);
    V.mStar = '';
    if V.HB1
        num = passLv(~strcmp(passLv, 'adapt'));
        if ~isempty(num); V.mStar = num{1}; else; V.mStar = 'adapt'; end   % LVORDER is ascending in m
    end
    V.HB1ctrl = NaN;  V.HB2 = NaN;  V.HB3 = NaN;  V.HB4 = NaN;
    if V.HB1
        nnS_ = rows(strcmp({rows.method},'NN') & strcmp({rows.level},V.mStar));
        hS_  = rows(strcmp({rows.method},'H')  & strcmp({rows.level},V.mStar));
        V.HB1ctrl = nnz([hS_.converged]) >= 3;
        cv = nnS_([nnS_.converged]);
        V.HB2 = median([cv.loss]) <= 0.01;
        V.HB3 = nnz([cv.ratio335] <= 0.9) >= 3;
        V.HB4 = median([nnS_.gpViolTrue]) <= 0.10;
        V.mStarLossMedian = median([cv.loss]);  V.mStarRatio335 = [cv.ratio335];  V.mStarGpViol = [nnS_.gpViolTrue];
    end
    fprintf('\n=== 实验 B 判定 ===\n');
    for i = 1:numel(V.perLevel)
        pl = V.perLevel(i);
        fprintf('  %-6s NN 收敛 %d/4（kEnd %s）  H 收敛 %d/4（kEnd %s）\n', pl.level, pl.nConvNN, mat2str(pl.kEndNN), pl.nConvH, mat2str(pl.kEndH));
    end
    fprintf('  H-B1（存在某档 NN ≥ 3/4 收敛）：%s', tern(V.HB1, '成立', '不成立'));
    if V.HB1
        fprintf('，m* = %s\n  H-B1-ctrl（m* 档 H 也 ≥ 3/4）：%s\n  H-B2（m* 档损失中位 ≤ 1%%）：%s（中位 %+.3f%%）\n  H-B3（m* 档 cost/cost_F ≤ 0.9 于 ≥ 3/4）：%s（%s）\n  H-B4（m* 档真实步压降超限中位 ≤ 10%%）：%s（%s）\n', ...
                V.mStar, tern(V.HB1ctrl,'是','否'), tern(V.HB2,'成立','不成立'), 100*V.mStarLossMedian, ...
                tern(V.HB3,'成立','不成立'), mat2str(round(V.mStarRatio335,3)), tern(V.HB4,'成立','不成立'), mat2str(round(V.mStarGpViol,3)));
    else
        fprintf('\n');
    end

    S = struct('rows', rows, 'verdict', V, 'F', struct('kEnd', Fk, 'J', FJ), 'r', [0.335 0.39], 'jStar', JSTAR, ...
               'missing', {missing}, 'provenance', prov);
    writeJson(fullfile(q.outDir, 'backoff.json'), S);
    writeTables(fullfile(q.outDir, 'B_tables.md'), rows, V, Fk, LVORDER, LV);
    fprintf('写出 %s、%s\n', fullfile(q.outDir,'backoff.json'), fullfile(q.outDir,'B_tables.md'));
otherwise
    error('b1_backoff:part', '未知 part %s', q.part);
end
end

%% ------------------------------------------------------------------ helpers
function r = summarise(R, jStar)
H = R.hist;  t = H.isTrue;  late = (1:numel(t)).' > 20;  sk = ~t;
if isfield(H, 'err'); own = median(abs(H.err.dpRel(sk & ~isnan(H.err.dpRel)))); else; own = NaN; end
mb = H.mBack(sk);
r = struct('method', R.method, 'level', R.level, 'start', R.start, 'converged', R.converged, 'kEnd', R.kEnd, ...
           'nTrue', R.nTrue, 'nSkip', R.nSkip, 'Jfinal', R.final.J, 'loss', (R.final.J - jStar)/jStar, ...
           'gpViolTrue', mean(H.gp(t & late) > 1e-3), 'gVViolTrue', mean(H.gV(t & late) > 1e-3), ...
           'gpMaxTrue', max(H.gp(t & late)), 'ownAbsDpRel', own, ...
           'mMedian', median(mb(mb > 0)), 'mMax', max([mb; 0]), 'nSkipBackoff', nnz(mb > 0), ...
           'dpFinal', R.final.dp, 'VFinal', R.final.V, 'cEnd', double(H.c(end,:)), 'kktEnd', H.kkt(find(t, 1, 'last')));
if isempty(r.mMedian); r.mMedian = 0; end
fprintf('  %-3s %-6s %s：%s k=%3d（真实 %3d / 跳过 %3d）损失 %+.3e | 真实步压降超限 %3.0f%% 最大 %+.3f%% | m 中位 %.4f | 自身轨迹|dp 误差| %.4f\n', ...
        r.method, r.level, r.start, tern(r.converged,'收敛  ','未收敛'), r.kEnd, r.nTrue, r.nSkip, r.loss, ...
        100*r.gpViolTrue, 100*r.gpMaxTrue, r.mMedian, r.ownAbsDpRel);
end

function writeTables(fn, rows, V, Fk, LVORDER, LV)
fid = fopen(fn, 'w', 'n', 'UTF-8');
fprintf(fid, '# 实验 B 结果表（由 b1_backoff(''part'',''report'') 生成，%s）\n\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));
fprintf(fid, 'F 的步数（P3）：I1 %d、I2 %d、I3 %d、I4 %d；J* = 5.06320。cost = nTrue + r·nSkip，r = 0.335（括号内 r = 0.39）。\n\n', Fk.I1, Fk.I2, Fk.I3, Fk.I4);
for mth = {'NN','H'}
    fprintf(fid, '## %s\n\n| 档 | m | 起点 | 收敛 | kEnd | 真实 | 跳过 | (J−J*)/J* | cost/cost_F | 真实步压降超限 | 最大超限 | 自身轨迹 \\|dp 误差\\| 中位 | m 中位（自适应） | 清晰化(保体积) gV / gp96 | 补救：追加步 / (J−J*)/J* |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n', mth{1});
    for lv = LVORDER
        for s = {'I1','I2','I3','I4'}
            r = rows(strcmp({rows.method},mth{1}) & strcmp({rows.level},lv{1}) & strcmp({rows.start},s{1}));
            if isempty(r); fprintf(fid, '| %s | %s | %s | 缺 | | | | | | | | | | | |\n', lv{1}, mstr(LV.(lv{1})), s{1}); continue; end
            fprintf(fid, '| %s | %s | %s | %s | %d | %d | %d | %s | %s | %.0f%% | %+.3f%% | %.4f | %.4f | %s | %s |\n', ...
                    lv{1}, mstr(LV.(lv{1})), s{1}, tern(r.converged,'是','否'), r.kEnd, r.nTrue, r.nSkip, ...
                    pct(r.loss, r.converged), ratiostr(r), 100*r.gpViolTrue, 100*r.gpMaxTrue, r.ownAbsDpRel, r.mMedian, ...
                    crispstr(r), remedystr(r));
        end
    end
    fprintf(fid, '\n');
end
fprintf(fid, '## 按档汇总\n\n| 档 | m | NN 收敛 | H 收敛 |\n|---|---|---|---|\n');
for i = 1:numel(V.perLevel)
    fprintf(fid, '| %s | %s | %d/4 | %d/4 |\n', V.perLevel(i).level, mstr(V.perLevel(i).m), V.perLevel(i).nConvNN, V.perLevel(i).nConvH);
end
fprintf(fid, '\nH-B1 %s', tern(V.HB1,'成立','不成立'));
if V.HB1
    fprintf(fid, '（m* = %s）；H-B1-ctrl %s；H-B2 %s（损失中位 %+.3f%%）；H-B3 %s；H-B4 %s\n', V.mStar, tern(V.HB1ctrl,'是','否'), ...
            tern(V.HB2,'成立','不成立'), 100*V.mStarLossMedian, tern(V.HB3,'成立','不成立'), tern(V.HB4,'成立','不成立'));
else
    fprintf(fid, '\n');
end
fclose(fid);
end

function s = mstr(m); if ischar(m); s = m; else; s = sprintf('%.1f%%', 100*m); end; end
function s = pct(v, conv); if conv; s = sprintf('%+.3f%%', 100*v); else; s = '—'; end; end
function s = ratiostr(r); if r.converged; s = sprintf('%.3f (%.3f)', r.ratio335, r.ratio39); else; s = '—'; end; end
function s = crispstr(r)
if r.converged; s = sprintf('%+.1e / %+.1e%s', r.crisp.gV, r.crisp.gp96, tern(r.crisp.feasible96,'',' **越界**')); else; s = '—'; end
end
function s = remedystr(r)
if r.converged && ~isnan(r.remedy.kAdd); s = sprintf('%d / %+.3f%%%s', r.remedy.kAdd, 100*r.remedy.loss, tern(r.remedy.converged,'',' (未收敛)')); else; s = '—'; end
end
function writeJson(fn, S); fid = fopen(fn, 'w');  fwrite(fid, jsonencode(S));  fclose(fid); end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
