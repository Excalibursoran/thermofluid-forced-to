function p4_perf(varargin)
% p4_perf  P4 PERFORMANCE runs: the timed ones.  7 methods x the given starts,
% one MATLAB process, run one after another so that no two runs compete for
% the machine (P3's four parallel runs measured 0.19-0.20 s per solve; alone the
% same solve takes 0.08 s -- parallel timing is not a cost measurement).
%
%   p4_perf()                       % all four starts
%   p4_perf('starts', {'I2'})
%
%   Registered protocol: docs/preregistration.md, P4 (2026-09-19 10:20:09).
%   Output: results/P4/perf_<start>_<method>.mat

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
methods = {'F','H','L','P','AH','AL','AP'};
allStarts = {'I1','I2','I3','I4'};

for s = q.starts
    i = find(strcmp(allStarts, s{1}));
    order = circshift(methods, -2*(i-1));             % registered rotation
    fprintf('\n########## P4 性能运行 %s：顺序 %s ##########\n', s{1}, strjoin(order, ' '));
    for mth = order
        opt = struct('method', mth{1}, 'jStar', 5.06320, 'label', s{1}, 'verbose', 100);
        R = skipRun(L.I.(s{1}), FE, o, opt);
        R.start = s{1};
        R.provenance = provenance(q.threads);
        save(fullfile(q.outDir, sprintf('perf_%s_%s.mat', s{1}, mth{1})), 'R');
    end
end
end

function P = provenance(threads)
src = {'skipRun','evalDesign','evalPredicted','predictors','kktResidual','mmaStep', ...
       'polishToFeasible','physThermofluidSens','brinkmanAssembly','abFilter','abFilterGrad', ...
       'setPassive','abSetupThermofluid','reference_case'};
P = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), 'matlab', version, 'threads', threads, ...
           'computer', computer, 'files', {src}, ...
           'sha256', {cellfun(@(f) fileSha256(which(f)), src, 'uni', 0)});
end
