function t = r3_tsolve(outDir, nRep)
% r3_tsolve  The true-solve time that converts L2's training time into true-solve
% equivalents (registered 2026-10-10 13:38:40): median of nRep (20) evalDesign
% calls at p0, 3 threads, measured right after the isolated per-epoch calibration
% (ml/r3_train.py --calibrate) so that both see the same machine state.
%
%   t = r3_tsolve           % -> results/r3/ml/t_solve.json
if nargin < 1 || isempty(outDir); outDir = fullfile('results','r3','ml'); end
if nargin < 2; nRep = 20; end
maxNumCompThreads(3);
[o, FE] = r3Problem(struct('v',0.35,'beta',2,'k',32));
L = load(fullfile('results','r3','data','T064_C0.mat'));
x = L.rec.x;
evalDesign(x, FE, o);                                     % warm-up, not timed
ts = zeros(nRep, 1);
for i = 1:nRep
    a = tic;  evalDesign(x, FE, o);  ts(i) = toc(a);
end
t = struct('t_solve_s', median(ts), 'all_s', ts, 'nRep', nRep, 'threads', 3, ...
           'date', datestr(now,'yyyy-mm-dd HH:MM:SS'));
fid = fopen(fullfile(outDir, 't_solve.json'), 'w');  fwrite(fid, jsonencode(t));  fclose(fid);
fprintf('t_solve（p0，%d 次 evalDesign 中位，3 线程）= %.1f ms\n', nRep, 1e3*t.t_solve_s);
end
