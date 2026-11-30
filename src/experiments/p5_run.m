function p5_run(cellName, methods, starts, varargin)
% p5_run  Run P5 methods on one cell and save each run.
%
%   p5_run('K8', {'F','H','HC'}, {'I1','I2','I3','I4'})
%   p5_run('ref', {'HC'}, {'I1'}, 'trig', struct('margin',0.02,'kkt',0.05,'drift',Inf), 'tag', 'tune_...')
%
%   'HC' is the corrected H: method 'HT' (held gradients, dp VALUE by a first-order
%   Taylor model in rho) plus the triggers in 'trig'.  Without 'trig' the frozen
%   thresholds are read from results/P5/tuned.mat (written by p5_tune).
%   Output: results/P5/<tag or cell>_<method>_<start>.mat
%
%   Registered protocol: docs/preregistration.md, P5.

p = inputParser;
p.addParameter('trig', []);
p.addParameter('moveSkip', []);
p.addParameter('tag', '');
p.addParameter('outDir', fullfile('results','P5'));
p.addParameter('threads', 3);
p.addParameter('maxIter', 600);
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
maxNumCompThreads(q.threads);

c = p5_cells(cellName);
[o, FE, X0, info] = p5_problem(c);
trig = q.trig;  moveSkip = q.moveSkip;
if any(strcmp(methods, 'HC')) && isempty(trig)
    T = load(fullfile(q.outDir, 'tuned.mat'));
    trig = T.tuned.trig;
    if isfield(T.tuned, 'moveSkip'); moveSkip = T.tuned.moveSkip; end
end
if isempty(moveSkip); moveSkip = NaN; end
if any(strcmp(methods, 'HX'))
    % EXPLORATORY arm (registered amendment): the best round-2 setting, which the
    % registered rule did not select; reported separately, outside B1-B4
    X = load(fullfile(q.outDir, 'exploratory.mat'));
    trigX = X.tuned.trig;  moveSkipX = X.tuned.moveSkip;
end
tag = q.tag;  if isempty(tag); tag = c.name; end
fprintf('\n########## P5 %s（%s）：dpMax %.4f，方法 %s ##########\n', c.name, c.factor, ...
        o.dpMax, strjoin(methods, ' '));

for s = starts
    for mth = methods
        opt = struct('warmup', c.warmup, 'period', c.period, 'maxIter', q.maxIter, ...
                     'checkpoints', 300, 'label', sprintf('%s %s', tag, s{1}), 'verbose', 200);
        switch mth{1}
            case 'HC'
                opt.method = 'HT';  opt.trig = trig;  opt.moveSkip = moveSkip;
            case 'HX'
                opt.method = 'HT';  opt.trig = trigX;  opt.moveSkip = moveSkipX;
            otherwise
                opt.method = mth{1};
        end
        R = skipRun(X0.(s{1}), FE, o, opt);
        R.cell = c;  R.start = s{1};  R.info = info;  R.p5method = mth{1};
        R.provenance = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'threads', q.threads, ...
                              'sha256_skipRun', fileSha256(which('skipRun')), ...
                              'sha256_predictors', fileSha256(which('predictors')), ...
                              'sha256_physSens', fileSha256(which('physThermofluidSens')));
        R = rmfield(R, intersect(fieldnames(R), {'budgetX'}));   % keep files small
        save(fullfile(q.outDir, sprintf('%s_%s_%s.mat', tag, mth{1}, s{1})), 'R');
    end
end
end
