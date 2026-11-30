function S = n7_mechanism(varargin)
% n7_mechanism  Mechanism controls M-A / M-B (registered 2026-10-03 15:06:13).
%
%   S = n7_mechanism                          % stage 1: starts I2, I1
%   S = n7_mechanism('starts', {'I3','I4'})   % stage 2, only if stage 1 agrees
%
%   Same network (fold without the start, base 32), same start, same P4
%   protocol as the NN / ANN closed-loop runs; only the source of the two
%   pressure-drop quantities at a skipped step changes:
%       NN    dp value = network, dp gradient = held      (existing run)
%       M-A   dp value = EXACT,   dp gradient = held
%       M-B   dp value = network, dp gradient = EXACT
%       ANN   dp value = exact,   dp gradient = exact     (existing run)
%   DIAGNOSTIC ONLY: M-A / M-B pay an extra exact solve per skipped step that no
%   real method could avoid -- no speed-up may be read from them.
%
%   Built-in check: in M-A the recorded dp-value error at skipped steps must be
%   exactly 0; in M-B the dp-gradient error must be exactly 0.

p = inputParser;
p.addParameter('starts', {'I2','I1'});
p.addParameter('mixes', {'A','B'});
p.parse(varargin{:});  q = p.Results;
maxNumCompThreads(3);
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
Sum = jsondecode(fileread(fullfile(root,'ml','runs','summary.json')));
o  = reference_case(96);
FE = abSetupThermofluid(o);
L  = load(fullfile('results','P3','initial_designs.mat'));
d  = fullfile('results','nn');
rows = {};
for s = q.starts
    w = fullfile(root,'ml','runs',sprintf('fold_%s_b%d.pt', s{1}, Sum.folds.(s{1}).pick));
    for mx = q.mixes
        opt = struct('method','NN','jStar',5.06320,'label',sprintf('%s-M%s',s{1},mx{1}),'verbose',200, ...
                     'diag',true,'nn',struct('weights',w,'base',Sum.folds.(s{1}).pick),'nnMix',mx{1});
        R = skipRun(L.I.(s{1}), FE, o, opt);
        R.start = s{1};  R.nnMix = mx{1};
        save(fullfile(d, sprintf('cl_NN-%s_%s.mat', mx{1}, s{1})), 'R');
        sk = ~R.hist.isTrue & ~isnan(R.hist.err.relDp);
        chk = tern(strcmp(mx{1},'A'), max(abs(R.hist.err.dpRel(sk))), max(R.hist.err.relDp(sk)));
        fprintf('  核对 M-%s：跳过步上被替换量的误差最大 %.1e（应为 0）\n', mx{1}, chk);
    end
    % the comparison set for this start, existing runs included
    for nm = {'NN', 'NN-A', 'NN-B', 'ANN'}
        Lr = load(fullfile(d, sprintf('cl_%s_%s.mat', nm{1}, s{1})));
        rows{end+1} = summarise(Lr.R, nm{1}, s{1}, 5.06320); %#ok<AGROW>
    end
end
S = struct('rows', {rows}, 'date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
           'sha256_skipRun', fileSha256(which('skipRun')));
fid = fopen(fullfile(d,'mechanism.json'),'w');  fwrite(fid, jsonencode(S));  fclose(fid);
end

function r = summarise(R, nm, s, jStar)
H = R.hist;  t = find(H.isTrue);  t = t(t > 20);  gp = H.gp(t);
feas = max(H.gp(t), H.gV(t)) <= 1e-3;
Jb = min(H.J(t(feas)));
last = t(end-min(9,numel(t)-1):end);  c = sum(H.c(last,:), 1);
viol = gp(gp > 1e-3);
r = struct('method',nm,'start',s,'converged',R.converged,'kEnd',R.kEnd, ...
           'violFrac',mean(gp > 1e-3),'violMed',median(viol),'violMax',max([gp; -Inf]), ...
           'bestLoss',(Jb - jStar)/jStar,'kktEnd',H.kkt(t(end)),'c',c);
if isempty(Jb); r.bestLoss = NaN; end
fprintf('  %-5s %s：收敛=%d k=%3d | 真实步压降超限 %3.0f%%（超限时中位 %+.3f%%，最大 %+.3f%%）| 可行最好损失 %+.2e | 末段 C1/C2/C3 %d/%d/%d | ε_KKT 末值 %.1e\n', ...
        nm, s, r.converged, r.kEnd, 100*r.violFrac, 100*r.violMed, 100*r.violMax, r.bestLoss, c(1), c(2), c(3), r.kktEnd);
end
function s = tern(c,a,b); if c; s = a; else; s = b; end; end
