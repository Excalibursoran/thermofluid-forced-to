function [o, FE] = r3Problem(p, varargin)
% r3Problem  One member of the R3 problem family (registered 2026-10-10 10:49:00):
% volume fraction v, pressure-drop budget beta, heat-block position k.
%
%   [o, FE] = r3Problem(p)                      % p = struct(v,beta,k) or [v beta k]
%   [o, FE] = r3Problem(p, 'nelx', 192)         % same geometry on the 2x2 refined mesh
%   [o, FE] = r3Problem(p, 'kSolid', 0.3)       % R3-c: conductivity ratio 30
%
%   Everything except three fields is reference_case's, so the family contains the
%   P3 problem exactly at p0 = (0.35, 2, 32):
%     o.volfrac = v                                   (max fluid fraction, active region)
%     o.dpMax   = beta * 308.9026813                  (308.90 = P0's represented straight
%                                                      channel, 96x48; beta = 2 is P3's 617.81)
%     o.heatBox = [k/96, (k+32)/96, 0, 1/8]           (block 1/3 wide; k = 22..42 puts its
%                                                      edges on element boundaries of both
%                                                      the 96 and the 192 mesh)
%   reference_case itself is not touched, so every stored result and every
%   bit-for-bit regression test of the earlier tracks is unaffected.
%
%   WHY NOT THE HEAT POWER.  The thermal problem is linear in the source with the
%   flow independent of temperature, so J scales with the power and the
%   constraints do not depend on it: the optimal layout is the same for every
%   power.  It is therefore not a design condition here.

DP_REF = 308.9026813;
ip = inputParser;
ip.addParameter('nelx', 96);
ip.addParameter('kSolid', []);
ip.parse(varargin{:});  q = ip.Results;

if isnumeric(p); p = struct('v', p(1), 'beta', p(2), 'k', p(3)); end
assert(p.v > 0 && p.v < 1, 'r3Problem:v', 'v = %g 不在 (0,1)', p.v);
assert(p.beta > 0, 'r3Problem:beta', 'beta = %g 必须为正', p.beta);
assert(p.k == round(p.k) && p.k >= 4 && p.k + 32 <= 92, 'r3Problem:k', ...
       'k = %g 须为整数，且热源块 [k, k+32] 列不能碰到进出口缓冲区（各 4 列）', p.k);

o = reference_case(q.nelx);
o.volfrac = p.v;
o.dpMax   = p.beta * DP_REF;
o.heatBox = [p.k/96, (p.k + 32)/96, 0, 1/8];
if ~isempty(q.kSolid); o.kSolid = q.kSolid; end

FE = abSetupThermofluid(o);

% the block must be represented exactly: 1/3 of the width, 1/8 of the height
nb = (q.nelx/3) * (q.nelx/2/8);
assert(numel(FE.heatEl) == nb, 'r3Problem:block', '热源块有 %d 个单元，应为 %d', numel(FE.heatEl), nb);
assert(abs(FE.Qin - o.heatPower) <= 1e-12*o.heatPower, 'r3Problem:power', '热源总功率 %.15g 不等于 %.15g', FE.Qin, o.heatPower);
end
