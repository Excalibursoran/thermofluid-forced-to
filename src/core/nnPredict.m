function p = nnPredict(m, kT, rhoT, FE, o, p, ctx)
% nnPredict  The learned predictor at a skipped step (N track).
%
%   p = nnPredict(m, kT, rhoT, FE, o, p, ctx)
%
%   m     predictors() history of kind 'hold' -- used only as the container of
%         the LAST TRUE step: rho, dJ/drho, d(dp)/drho, dp, k
%   rhoT  physical density of the current design (exact at a skipped step)
%   p     the hold prediction; this function replaces p.gJ and p.dp and keeps
%         p.gdp (the pressure-drop GRADIENT stays held -- the network predicts
%         the objective sensitivity and the dp VALUE, the quantity whose
%         staleness broke feasibility in P4)
%   ctx   from nnBridge
%
%   INPUTS MUST MATCH ml/train.py build() EXACTLY -- channel order, scaling and
%   image layout.  testNNBridge pins this against a reference computed in Python.
%   Only quantities a skipped step can know are used: nothing from the truth.
%
%   Layout: an element vector v (index e = y + (x-1)*nely) is the image
%   reshape(v, nely, nelx); Python wants C-order (channel, y, x) with x fastest,
%   i.e. reshape(v, nely, nelx).' flattened column-major.

rl  = m.x(:,end);   gJ = m.gJ(:,end);   gd = m.gdp(:,end);
dpl = m.dp(end);    kl = m.k(end);
NEL = FE.NEL;  nely = FE.nely;  nelx = FE.nelx;

sJ = sqrt(NEL)/norm(gJ);
sD = sqrt(NEL)/norm(gd);
dr = rhoT(:) - rl;
ch = [rhoT(:), 10*dr, sJ*gJ, sD*gd, double(FE.active(:))];     % DRHO_SCALE = 10
X = zeros(NEL, 5);
for c = 1:5
    X(:,c) = reshape(reshape(ch(:,c), nely, nelx).', [], 1);
end
C = [(kT - kl)/3, kT/600, dpl/o.dpMax - 1, mean(rhoT(FE.active))/o.volfrac - 1, (gd.'*dr)/dpl];

out = ctx.mod.predict(ctx.key, py.bytes(typecast(single(X(:)).', 'uint8')), ...
                      py.bytes(typecast(single(C), 'uint8')), int32(nely), int32(nelx));
y = double(typecast(uint8(out), 'single'));
f = reshape(reshape(y(1:NEL), nelx, nely).', [], 1);

p.gJ = gJ + f/sJ;
p.dp = dpl*(1 + y(NEL+1));
end
