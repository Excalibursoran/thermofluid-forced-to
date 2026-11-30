function X = r3MlInputs(p, FE)
% r3MlInputs  The seven input channels of L2 for one R3 problem (registered
% 2026-10-10 10:49:00 and 13:38:40), in ELEMENT order e = (col-1)*nely + row,
% single precision [7 x NEL]:
%
%   1  heat-block mask          FE.passiveSolid
%   2  fluid-buffer mask        FE.passiveFluid
%   3  active mask              FE.active
%   4  (v - 0.30)/0.10          constant
%   5  (beta - 1.6)/0.8         constant
%   6  x = (col - 0.5)/nelx
%   7  y = (row - 0.5)/nely
%
%   The masks come from the problem's own FE, so the network sees exactly the
%   regions setPassive will impose.  ml/r3_train.py rebuilds the same channels from
%   (v, beta, k) independently and compares (K-R3-4).
NEL = FE.NEL;
[row, col] = ndgrid(1:FE.nely, 1:FE.nelx);
q = r3Norm(p);
X = single([double(FE.passiveSolid(:)).'; double(FE.passiveFluid(:)).'; double(FE.active(:)).'; ...
            q(1)*ones(1, NEL); q(2)*ones(1, NEL); ...
            (col(:).' - 0.5)/FE.nelx; (row(:).' - 0.5)/FE.nely]);
end
