function p4_diag(varargin)
% p4_diag  P4 DIAGNOSTIC runs: the same runs as p4_perf, with the truth also
% computed at every step (prediction first, truth second, history last) and
% never handed to the optimiser.  NOT timed -- these may run in parallel.
%
%   p4_diag('starts', {'I1'})
%
%   The design trajectory must be bit-identical to the performance run
%   (registered H4); p4_report compares the per-iteration checksums.
%   Output: results/P4/diag_<start>_<method>.mat

p = inputParser;
p.addParameter('starts', {'I1','I2','I3','I4'});
p.addParameter('outDir', fullfile('results','P4'));
p.addParameter('threads', 3);
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
maxNumCompThreads(q.threads);

o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
for s = q.starts
    for mth = {'H','L','P','AH','AL','AP'}
        opt = struct('method', mth{1}, 'jStar', 5.06320, 'label', [s{1} '-diag'], ...
                     'verbose', 200, 'diag', true);
        R = skipRun(L.I.(s{1}), FE, o, opt);
        R.start = s{1};
        save(fullfile(q.outDir, sprintf('diag_%s_%s.mat', s{1}, mth{1})), 'R');
    end
end
end
