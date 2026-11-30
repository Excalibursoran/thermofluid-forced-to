function y = r3Shift(x, d, nely, nelx)
% r3Shift  Shift a design horizontally by d element columns (d > 0: to the right),
% on the nely x nelx grid; columns shifted in from outside copy the nearest edge
% column.  Used by C3 and L1a (registered): a design optimised for a heat block at
% column k_i is moved by (k - k_i) so that its block sits at the queried k.
%
%   y = r3Shift(x, d, nely, nelx)        % x, y are NEL x 1 (column-major, row 1 = top)
%
% The caller resets the fixed regions afterwards (setPassive); the shift itself
% knows nothing about them.  d = 0 returns x unchanged.
X = reshape(x, nely, nelx);
src = min(max((1:nelx) - round(d), 1), nelx);
y = reshape(X(:, src), [], 1);
end
