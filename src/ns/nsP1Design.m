function rho = nsP1Design(FE, kind, filt)
% nsP1Design  P1's two test channels, so V7 and V9 of the S line run on exactly
% the geometry P1.3 (mesh) and P1.4 (alpha_max) were judged on.
%
% Copied line for line from the local function design() of p1_verification
% (and mkDesign() of p1_alpha, which is the same for these two kinds); those are
% local functions and cannot be called from here.  Physical coordinates, so every
% mesh gets the same geometry.  Y is measured DOWN from the top.
h = FE.h;  W = FE.nelx*h;  Hh = FE.nely*h;
[I, Jj] = meshgrid(1:FE.nelx, 1:FE.nely);
X = (I-0.5)*h;  Y = (Jj-0.5)*h;
switch kind
    case 'straight'
        x = double(abs(Y - Hh/2) <= Hh/6);
    case 'curved'
        yc = Hh/2 + (Hh/10)*sin(2*pi*X/W);
        x = double(abs(Y - yc) <= Hh/6);
    otherwise
        error('nsP1Design:kind', '未知设计 %s', kind);
end
x = setPassive(x(:), FE);
if filt
    rho = abFilter(x, FE);
else
    rho = reshape(x, FE.nely, FE.nelx);
end
end
