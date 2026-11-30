function x = simpleChannel(FE, kind, p)
% simpleChannel  Sharp (0/1) reference channels in PHYSICAL coordinates, so the
% same geometry results on every mesh.  Families registered for P3
% (docs/preregistration.md, 2026-09-19 09:37:23).
%
%   x = simpleChannel(FE, 'straight')
%   x = simpleChannel(FE, 'raised',  struct('w',w,'r',r))
%   x = simpleChannel(FE, 'branch',  struct('wl',wl,'wu',wu,'r',r))
%   x = simpleChannel(FE, 'uniform', struct('x',x0))
%
%   Coordinates: W = 1 wide, H = 0.5 high, Y measured DOWN from the top (the
%   heat block sits at the top centre, Y in [0, H/8]); openings are the middle
%   third, D = H/3.  Widths w, wl, wu are absolute (pass a fraction times D).
%
%   b(X) lifts a channel toward the heat block: 0 for X <= W/12 and X >= 11W/12,
%   1 across the block's span [W/3, 2W/3], cosine ramps in between.
%     straight  the band of the openings, width D
%     raised    one channel, centre H/2 - r*b(X)*amax; r = 1 puts its upper edge
%               exactly on the bottom of the heat block
%     branch    a lower branch hugging the lower edge of the opening band (width
%               wl) plus an upper branch that leaves from the upper edge of the
%               band (width wu) and rises by r*b(X) toward the block

h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;  D = Hh/3;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;
yBlock = Hh/8;                                   % bottom edge of the heat block
b = bump(X, W);
switch kind
    case 'straight'
        s = abs(Y - Hh/2) <= D/2;
    case 'raised'
        amax = (Hh/2 - p.w/2) - yBlock;
        yc = Hh/2 - p.r*b*amax;
        s = abs(Y - yc) <= p.w/2;
    case 'branch'
        yl  = Hh/2 + (D - p.wl)/2;
        yu0 = Hh/2 - (D - p.wu)/2;
        amax = (yu0 - p.wu/2) - yBlock;
        yu = yu0 - p.r*b*amax;
        s = abs(Y - yl) <= p.wl/2 | abs(Y - yu) <= p.wu/2;
    case 'uniform'
        s = p.x*ones(size(X));
    otherwise
        error('simpleChannel:kind', '未知类型 %s', kind);
end
x = setPassive(double(s(:)), FE);
end

function b = bump(X, W)
a = W/12;  c = W/3;
b = zeros(size(X));
up = X > a & X < c;           b(up)  = 0.5*(1 - cos(pi*(X(up) - a)/(c - a)));
b(X >= c & X <= W - c) = 1;
dn = X > W - c & X < W - a;   b(dn)  = 0.5*(1 - cos(pi*((W - a) - X(dn))/(c - a)));
end
