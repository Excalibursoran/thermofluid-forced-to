function T = n4b_timing(varargin)
% n4b_timing  Measured cost of the ANN skipped step, against F (non-registered).
%
%   T = n4b_timing                    % starts I1, I3 (where ANN converged), 2 reps
%
%   The closed-loop runs of n4_closedloop were in diagnostic mode (an extra
%   truth solve at every skipped step), so their timings are not usable.  Here:
%   NO diagnostics, 3 threads, runs strictly serial on an otherwise idle machine,
%   method order alternated between repetitions (F-ANN, then ANN-F) so drift
%   does not favour either.  Reports per run: wall clock, median time of a true
%   and of a skipped step, the ratio r, the network's inference time, and the
%   true-solve equivalents nTrue + r*nSkip against F.

p = inputParser;
p.addParameter('starts', {'I1','I3'});
p.addParameter('reps', 2);
p.addParameter('threads', 3);
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(q.threads);

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
Sum = jsondecode(fileread(fullfile(root,'ml','runs','summary.json')));
o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
rows = struct('start',{},'rep',{},'method',{},'converged',{},'kEnd',{},'nTrue',{},'nSkip',{}, ...
              'tLoop',{},'tTrue_ms',{},'tSkip_ms',{},'tInfer_ms',{},'r',{},'equiv',{});
for s = q.starts
    w = fullfile(root,'ml','runs',sprintf('fold_%s_b%d.pt', s{1}, Sum.folds.(s{1}).pick));
    for rep = 1:q.reps
        order = {'F','ANN'};  if mod(rep,2) == 0; order = fliplr(order); end
        for mth = order
            opt = struct('method',mth{1},'jStar',5.06320,'label',sprintf('%s-%s-t%d',s{1},mth{1},rep),'verbose',0);
            if strcmp(mth{1},'ANN'); opt.nn = struct('weights',w,'base',Sum.folds.(s{1}).pick); end
            R = skipRun(L.I.(s{1}), FE, o, opt);
            H = R.hist;  t = H.isTrue;
            tT = 1e3*median(H.tIter(t));  tS = 1e3*median(H.tIter(~t));
            r = tS/tT;  if isnan(r); r = 0; end
            rows(end+1) = struct('start',s{1},'rep',rep,'method',mth{1},'converged',R.converged,'kEnd',R.kEnd, ...
                'nTrue',R.nTrue,'nSkip',R.nSkip,'tLoop',R.tLoop,'tTrue_ms',tT,'tSkip_ms',tS, ...
                'tInfer_ms',1e3*median(H.tPred(~t)),'r',r,'equiv',R.nTrue + r*R.nSkip); %#ok<AGROW>
            fprintf('  %s 第%d轮 %-3s：收敛=%d k=%d（真实 %d / 跳过 %d）墙钟 %.1f s | 真实步 %.0f ms，跳过步 %.0f ms（其中推理 %.0f ms），r = %.2f，当量 %.0f\n', ...
                s{1}, rep, mth{1}, R.converged, R.kEnd, R.nTrue, R.nSkip, R.tLoop, tT, tS, rows(end).tInfer_ms, r, rows(end).equiv);
        end
    end
end
T = struct('rows',rows,'threads',q.threads,'date',datestr(now,'yyyy-mm-dd HH:MM:SS'));
fid = fopen(fullfile('results','nn','timing_ANN.json'),'w');  fwrite(fid, jsonencode(T));  fclose(fid);
fprintf('\n写出 results/nn/timing_ANN.json\n');
end
