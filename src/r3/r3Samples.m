function S = r3Samples(outFile)
% r3Samples  The R3-a sample sets, exactly as registered (2026-10-10 10:49:00).
%
%   S = r3Samples                       % struct array, one entry per point
%   S = r3Samples('results/r3/samples.csv')   % also write the table
%
%   train  64: (v, beta) = first 63 points of a scrambled Sobol sequence
%              (rng 1010, MatousekAffineOwen); k = repmat(22:42,1,3) permuted
%              with rng 1011; point 64 is p0 = (0.35, 2, 32), the P3 problem.
%   test   16: (v, beta) = lhsdesign maximin (rng 1012, 100 iterations);
%              k = randsample(22:42, 16) without replacement (rng 1013).
%   slice  15: around p0, one parameter at a time, at normalised coordinates
%              {0.05, 0.25, 0.45, 0.70, 0.90}; k rounded and 32 avoided.
%   S(i).order is the generation order inside its set: learning-curve subsets
%   are the first 16 / 32 / 64 training points in this order.
%
%   Every random draw is preceded by its own rng call, so the sets do not depend
%   on what ran before in the session.

vmap = @(u) 0.30 + 0.10*u;
bmap = @(u) 1.6 + 0.8*u;
S = struct('id',{},'set',{},'order',{},'v',{},'beta',{},'k',{});

% ---- training ----
rng(1010, 'twister');
P = scramble(sobolset(2), 'MatousekAffineOwen');
U = net(P, 63);
rng(1011, 'twister');
kk = repmat(22:42, 1, 3);  kk = kk(randperm(63));
for i = 1:63
    S(end+1) = mk(sprintf('T%03d', i), 'train', i, vmap(U(i,1)), bmap(U(i,2)), kk(i)); %#ok<AGROW>
end
S(end+1) = mk('T064', 'train', 64, 0.35, 2, 32);

% ---- test ----
rng(1012, 'twister');
L = lhsdesign(16, 2, 'criterion', 'maximin', 'iterations', 100);
rng(1013, 'twister');
kt = randsample(22:42, 16);
for i = 1:16
    S(end+1) = mk(sprintf('E%02d', i), 'test', i, vmap(L(i,1)), bmap(L(i,2)), kt(i)); %#ok<AGROW>
end

% ---- slices around p0 ----
c = [0.05 0.25 0.45 0.70 0.90];
vs = round(vmap(c), 6);  bs = round(bmap(c), 6);  ks = round(22 + 20*c);
ks(ks == 32) = 31;                         % 32 is p0 itself
for i = 1:5; S(end+1) = mk(sprintf('Sv%d', i), 'slice', i, vs(i), 2, 32); end %#ok<AGROW>
for i = 1:5; S(end+1) = mk(sprintf('Sb%d', i), 'slice', 5+i, 0.35, bs(i), 32); end %#ok<AGROW>
for i = 1:5; S(end+1) = mk(sprintf('Sk%d', i), 'slice', 10+i, 0.35, 2, ks(i)); end %#ok<AGROW>

% ---- registered checks (K-R3-2) ----
key = arrayfun(@(s) sprintf('%.12g|%.12g|%d', s.v, s.beta, s.k), S, 'uni', 0);
assert(numel(unique(key)) == numel(S), 'r3Samples:dup', '样本有重复点');
ktr = [S(strcmp({S.set},'train')).k];
cnt = histcounts(ktr(1:63), 21.5:1:42.5);
assert(all(cnt == 3), 'r3Samples:kstrat', '训练集前 63 点中 k 的分层不是每个位置 3 次');
assert(all([S.v] >= 0.30 & [S.v] <= 0.40 & [S.beta] >= 1.6 & [S.beta] <= 2.4 & ...
           [S.k] >= 22 & [S.k] <= 42), 'r3Samples:range', '样本越出登记范围');

if nargin >= 1 && ~isempty(outFile)
    d = fileparts(outFile);  if ~isempty(d) && ~exist(d,'dir'); mkdir(d); end
    fid = fopen(outFile, 'w');
    fprintf(fid, 'id,set,order,v,beta,k\n');
    for i = 1:numel(S)
        fprintf(fid, '%s,%s,%d,%.17g,%.17g,%d\n', S(i).id, S(i).set, S(i).order, S(i).v, S(i).beta, S(i).k);
    end
    fclose(fid);
end
end

function s = mk(id, set, order, v, beta, k)
s = struct('id', id, 'set', set, 'order', order, 'v', v, 'beta', beta, 'k', k);
end
