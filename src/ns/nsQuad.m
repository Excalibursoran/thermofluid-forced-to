function [N, dN, w] = nsQuad(h)
% nsQuad  2x2 Gauss data on a square Q1 element of side h, in the node order and
% (xi, eta) frame used everywhere in this project (abSetupStokes.elementOperators,
% abSetupThermofluid): local nodes 1..4 = top-left, top-right, bottom-right,
% bottom-left, eta increasing DOWNWARD.  So the "y" derivative here is d/d(y_down),
% and v is the velocity component along y_down -- the same frame the Stokes
% coupling block -(q, du/dx + dv/dy) is written in, which is what makes the
% convection term below consistent with it.
%
%   N  [4 x 4]      N(q, a)       shape function a at Gauss point q
%   dN [2 x 4 x 4]  dN(:, a, q)   physical gradient of shape function a at q
%   w  [1 x 4]      quadrature weight times |J|
%
% abSetupThermofluid builds FE.Nq / FE.dNq / FE.wq with the same formulas; this
% copy exists so the NS code does not depend on the thermal setup (the Kovasznay
% check runs on a pure-flow mesh).  testNS asserts the two agree bit for bit.
g  = 1/sqrt(3);
gp = [-g -g; g -g; g g; -g g];
N  = zeros(4,4);  dN = zeros(2,4,4);  w = (h/2)^2 * ones(1,4);
for q = 1:4
    xi = gp(q,1);  eta = gp(q,2);
    N(q,:) = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
    dNr = 0.25*[ -(1-eta),  (1-eta), (1+eta), -(1+eta)
                 -(1-xi),  -(1+xi),  (1+xi),   (1-xi) ];
    dN(:,:,q) = dNr * (2/h);
end
end
