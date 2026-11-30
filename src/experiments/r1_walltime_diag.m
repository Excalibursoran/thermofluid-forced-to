function D = r1_walltime_diag(outDir)
% r1_walltime_diag  EXPLORATORY follow-up of R1-0 (not registered; added after
% the R1-0 verdict, 2026-10-10).  R1-0 measured that a true step of K2mv20 x H
% costs 1.2-1.3x a true step of F in the same machine state, and a skipped step
% about 0.39 of H's own true step -- the cost model had assumed 1 and 0.335.
% This splits the step time into its parts to say where the difference comes
% from.  Nothing here changes the R1-0 verdict.
%
%   D = r1_walltime_diag            % -> results/r1/walltime_diag.json
%
%   Start I1, 2 threads, checkpoints off, in the order F10, H, F10, H (back to
%   back, so both arms see the same machine state).  Per arm and step type
%   (true / skipped): median of tIter, tPhys (physics solve), tMma, tChain +
%   tPred (filter, prediction), the rest, and the MMA dual cycles.
if nargin < 1; outDir = fullfile('results','r1'); end
maxNumCompThreads(2);
arms = {'F10','H','F10','H'};
cellOf = struct('H','K2mv20','F10','K2');  methOf = struct('H','H','F10','F');
D = struct('arm',{},'type',{},'n',{},'tIter',{},'tPhys',{},'tMma',{},'tChainPred',{},'tRest',{},'cycles',{},'tLoop',{});
for i = 1:numel(arms)
    a = arms{i};  c = p5_cells(cellOf.(a));  [o, FE, X0] = p5_problem(c);
    op = struct('method', methOf.(a), 'warmup', c.warmup, 'period', c.period, 'maxIter', 600, ...
                'checkpoints', [], 'label', sprintf('diag %s', a), 'verbose', 0);
    R = skipRun(X0.I1, FE, o, op);  H = R.hist;  t = logical(H.isTrue);
    for ty = {'true','skip'}
        m = t;  if strcmp(ty{1}, 'skip'); m = ~t; end
        if ~any(m); continue; end
        tr = H.tIter(m) - H.tPhys(m) - H.tMma(m) - H.tChain(m) - H.tPred(m);
        D(end+1) = struct('arm', a, 'type', ty{1}, 'n', nnz(m), 'tIter', median(H.tIter(m)), ...
            'tPhys', median(H.tPhys(m)), 'tMma', median(H.tMma(m)), ...
            'tChainPred', median(H.tChain(m) + H.tPred(m)), 'tRest', median(tr), ...
            'cycles', median(H.cycles(m)), 'tLoop', R.tLoop); %#ok<AGROW>
        fprintf('  %-3s %-4s n %3d：每步 %.1f ms = 物理 %.1f + MMA %.1f + 过滤/预测 %.1f + 其余 %.1f；对偶迭代 %.0f（循环 %.1f s）\n', ...
                a, ty{1}, nnz(m), 1e3*D(end).tIter, 1e3*D(end).tPhys, 1e3*D(end).tMma, ...
                1e3*D(end).tChainPred, 1e3*D(end).tRest, D(end).cycles, R.tLoop);
    end
end
S = struct('rows', D, 'date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'note', 'exploratory, not registered', ...
           'sha256_skipRun', fileSha256(which('skipRun')));
fid = fopen(fullfile(outDir, 'walltime_diag.json'), 'w');  fwrite(fid, jsonencode(S));  fclose(fid);
end
