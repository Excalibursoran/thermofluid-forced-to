function rec = r3Run(p, x0, varargin)
% r3Run  One full-order optimisation of one R3 problem from a given start.
%
%   rec = r3Run(p, x0)                         % p = struct(v,beta,k), x0 = [NEL x 1]
%   rec = r3Run(p, x0, 'maxIter', 600, 'kSolid', 0.3, 'label', 'E03-C1', 'feas', true)
%
%   The optimisation is fullOrderRun with its defaults (P3's MMA settings and
%   stopping rule C1-C3); only maxIter, the label and verbose are set here.
%   'feas' (default true) also computes the registered feasibility metrics of the
%   final design (r3Feasibility), which costs two crisp re-solves.
%
%   rec keeps what the R3 analysis reads -- start, final design, convergence,
%   step count, values, timings and short histories -- not the full run struct.
ip = inputParser;
ip.addParameter('maxIter', 1000);
ip.addParameter('kSolid', []);
ip.addParameter('label', '');
ip.addParameter('feas', true);
ip.addParameter('verbose', 0);
ip.parse(varargin{:});  q = ip.Results;

[o, FE] = r3Problem(p, 'kSolid', q.kSolid);
t0 = tic;
R = fullOrderRun(x0(:), FE, o, struct('maxIter', q.maxIter, 'verbose', q.verbose, 'label', q.label));
tWall = toc(t0);
H = R.hist;  K = R.kEnd;
rec = struct();
rec.p = p;  rec.kSolid = q.kSolid;  rec.label = q.label;  rec.maxIter = q.maxIter;
rec.x0 = single(x0(:));
rec.x = R.x(:);  rec.rho = R.rho(:);
rec.converged = R.converged;  rec.kEnd = K;  rec.final = R.final;
rec.tRun = R.tRun;  rec.tWall = tWall;
rec.hist = struct('J', H.J(1:K), 'dp', H.dp(1:K), 'gV', H.gV(1:K), 'gp', H.gp(1:K), ...
                  'kkt', H.kkt(1:K), 'stepRms', H.stepRms(1:K), 'tSolve', H.tSolve(1:K));
rec.threads = maxNumCompThreads;
if q.feas
    [~, FEf] = r3Problem(p, 'nelx', 192, 'kSolid', q.kSolid);
    rec.feas = r3Feasibility(R.x, FE, FEf, o);
end
end
