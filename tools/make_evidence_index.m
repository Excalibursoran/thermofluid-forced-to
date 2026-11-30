function make_evidence_index(varargin)
% make_evidence_index  P6: bind every figure and every run to the exact data,
% source and configuration that produced it.
%
%   make_evidence_index()      % run from the project root after init_project
%
%   Writes
%     results/runs_index.csv   one row per saved optimisation run (P3, P4, P5):
%                              phase, run id, file SHA-256, cell, method, start, mesh,
%                              threads, skipRun/physics source hashes recorded AT RUN
%                              TIME, and the true final state (converged, k, true
%                              solves, skipped steps, J, g_V, g_p)
%     results/manifest.csv     one row per figure: generating script (+ SHA-256 now),
%                              every input data file (+ SHA-256), and what it shows
%
%   Determinism: no optimisation run draws random numbers; the only seeds are the
%   fixed ones inside the tests.  A rerun reproduces a stored run bit for bit only
%   at the SAME thread count (sparse direct solves), which is why the thread count
%   is a column here.

root = pwd;
assert(exist(fullfile(root,'VERSION'),'file') == 2, '请在项目根目录运行');
ver = strtrim(fileread(fullfile(root,'VERSION')));

%% ---------------- runs ----------------
rows = {};
add = @(phase, id, fn, R) [{phase, id, fileSha256(fn)}, runFields(R)];
% P3
for k = {'I1','I2','I3','I4'}
    fn = fullfile('results','P3', ['run_' k{1} '.mat']);
    if exist(fn,'file'); S = load(fn); rows(end+1,:) = add('P3', ['P3_' k{1}], fn, S.R); end %#ok<AGROW>
end
% P4 performance + diagnostic
d = dir(fullfile('results','P4','*_I*_*.mat'));
for i = 1:numel(d)
    fn = fullfile(d(i).folder, d(i).name);  S = load(fn);
    [~, id] = fileparts(d(i).name);
    rows(end+1,:) = add('P4', id, fn, S.R); %#ok<AGROW>
end
% P5 test cells and tuning
for sub = {'', 'tune'}
    d = dir(fullfile('results','P5', sub{1}, '*_I*.mat'));
    for i = 1:numel(d)
        fn = fullfile(d(i).folder, d(i).name);  S = load(fn);
        [~, id] = fileparts(d(i).name);
        ph = 'P5';  if ~isempty(sub{1}); ph = 'P5-tune'; end
        rows(end+1,:) = add(ph, id, fn, S.R); %#ok<AGROW>
    end
end
hdr = {'phase','run_id','file_sha256','cell','method','start','nelx','threads', ...
       'sha256_skipRun_or_loop','sha256_physThermofluidSens','converged','k_end','n_true','n_skip', ...
       'J_final','gV_final','gp_final','date'};
writeCsv(fullfile('results','runs_index.csv'), hdr, rows);
fprintf('runs_index.csv：%d 个运行\n', size(rows,1));

%% ---------------- figures ----------------
F = {};
fig = @(path, script, inputs, shows) {path, script, fileSha256(which(script)), ...
        strjoin(inputs, ';'), strjoin(cellfun(@(x) fileSha256(x), inputs, 'uni', 0), ';'), shows};
lst = @(pat) cellfun(@(n) fullfile(fileparts(pat), n), {dir(pat).name}, 'uni', 0);
F(end+1,:) = fig('results/P6/fig_setup.pdf', 'p6_fig_setup', {'configs/reference_case.m'}, ...
                 'Problem set-up, drawn from the setup the solver uses (abSetupThermofluid)');
F(end+1,:) = fig('results/P2/taylor.png', 'p2_taylor_export', {'results/P2/taylor_checks.mat'}, ...
                 'P2 full-chain Taylor remainders, 3 designs x 2 directions, J / dp / V');
p3in = [{'results/P3/simple_channels.mat'}, lst('results/P3/run_I*.mat')];
F(end+1,:) = fig('results/P3/figs/fields_TO.png', 'p3_report', p3in, ...
                 'P3 optimised designs (4 starts): represented density, crisp 192x96 speed and temperature');
F(end+1,:) = fig('results/P3/figs/fields_simple.png', 'p3_report', p3in, ...
                 'P3 simple channels S1/S2/S3/S2+: represented density, crisp 192x96 fields');
F(end+1,:) = fig('results/P3/figs/history.png', 'p3_report', p3in, ...
                 'P3 convergence histories: J, violation, eps_KKT, rms step');
p4in = lst('results/P4/perf_*.mat');
F(end+1,:) = fig('results/P4/figs/quality_time.png', 'p4_report', p4in, ...
                 'P4 best feasible true loss vs cumulative wall time, 7 methods x 4 starts');
F(end+1,:) = fig('results/P4/figs/cost.png', 'p4_report', p4in, ...
                 'P4 per-iteration cost; budget-300 quality vs time relative to F');
if exist(fullfile('results','P5','figs','boundary_map.png'),'file')
    p5in = [lst('results/P5/*_I*.mat'), {'results/P5/tuned.mat','results/P5/exploratory.mat'}];
    F(end+1,:) = fig('results/P5/figs/boundary_map.png', 'p5_report', p5in, ...
                     'P5 cost vs F and loss per cell: H, HC (frozen), HX (exploratory)');
end
writeCsv(fullfile('results','manifest.csv'), ...
         {'figure','script','script_sha256_now','inputs','inputs_sha256','shows'}, F);
fprintf('manifest.csv：%d 张图（版本 %s）\n', size(F,1), ver);
end

%% ------------------------------------------------------------------------
function c = runFields(R)
cellName = 'ref';  if isfield(R,'cell'); cellName = R.cell.name; end   % P3 / P4 ran the reference problem
method = '';    if isfield(R,'p5method'); method = R.p5method; elseif isfield(R,'method'); method = R.method; else; method = 'F(P3)'; end
start = '';     if isfield(R,'start'); start = R.start; elseif isfield(R,'label'); start = R.label; end
nelx = NaN;     if isfield(R,'problem') && isfield(R.problem,'nelx'); nelx = R.problem.nelx; end
thr = NaN;  shaLoop = '';  shaPhys = '';  dt = '';
if isfield(R,'provenance')
    P = R.provenance;
    if isfield(P,'threads'); thr = P.threads; end
    if isfield(P,'date'); dt = P.date; end
    if isfield(P,'files')
        iL = find(strcmp(P.files,'skipRun') | strcmp(P.files,'fullOrderRun'), 1);
        iP = find(strcmp(P.files,'physThermofluidSens'), 1);
        if ~isempty(iL); shaLoop = P.sha256{iL}; end
        if ~isempty(iP); shaPhys = P.sha256{iP}; end
    elseif isfield(P,'sha256_skipRun')
        shaLoop = P.sha256_skipRun;  shaPhys = P.sha256_physSens;
    end
end
conv = NaN; kE = NaN; nT = NaN; nS = NaN; J = NaN; gV = NaN; gp = NaN;
if isfield(R,'converged'); conv = R.converged; end
if isfield(R,'kEnd'); kE = R.kEnd; end
if isfield(R,'nTrue'); nT = R.nTrue; elseif isfield(R,'nSolve'); nT = R.nSolve; end
if isfield(R,'nSkip'); nS = R.nSkip; else; nS = 0; end
if isfield(R,'finalEval')                  % P3: the verified final design
    J = R.finalEval.J;  gV = R.finalEval.g(1);  gp = R.finalEval.g(2);
elseif isfield(R,'final') && isfield(R.final,'J')
    J = R.final.J;  gV = R.final.g(1);  gp = R.final.g(2);
end
c = {cellName, method, start, nelx, thr, shaLoop, shaPhys, conv, kE, nT, nS, J, gV, gp, dt};
end

function writeCsv(fn, hdr, rows)
fid = fopen(fn, 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', strjoin(hdr, ','));
for i = 1:size(rows,1)
    cells = cellfun(@fmt, rows(i,:), 'uni', 0);
    fprintf(fid, '%s\n', strjoin(cells, ','));
end
fclose(fid);
end

function s = fmt(v)
if ischar(v) || isstring(v)
    s = ['"' strrep(char(v), '"', '""') '"'];
elseif islogical(v)
    s = sprintf('%d', v);
elseif isnumeric(v) && isscalar(v)
    if isnan(v); s = ''; elseif v == round(v) && abs(v) < 1e9; s = sprintf('%d', v); else; s = sprintf('%.10g', v); end
else
    s = '';
end
end
