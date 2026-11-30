function [c, C] = nsConvection(U, FE)
% nsConvection  The Galerkin convection term of steady Navier-Stokes and its
% exact Jacobian, WITHOUT the density factor rho_f.
%
%   c      = nsConvection(U, FE)      % c(U)_(a,i) = int N_a (u . grad) u_i
%   [c, C] = nsConvection(U, FE)      % C = dc/dU, sparse ndof x ndof
%
%   U   flow state, 3 dof per node ordered (u, v, p) as in abSetupStokes
%   c   ndof x 1; non-zero only in velocity rows
%
%   FORM.  Convective (non-conservative) form, Galerkin, on the same Q1 velocity
%   and the same 2x2 Gauss rule as the Stokes and thermal operators.  With the
%   bilinear form c(w; a, b) = int w . (a . grad) b, the residual is c(w; u, u) and
%
%       dc/du [du] = c(w; du, u) + c(w; u, du)
%                    --- "A" ---   --- "B" ---
%
%   so for test function a (component i) and trial b (component j)
%
%       C(a i, b j) = sum_q w_q N_a [ N_b d_j u_i  +  delta_ij (u . grad N_b) ].
%
%   Because c is quadratic in U, the Taylor remainder of the residual is exactly
%   eps^2 c(w; W, W): V2 sees slope 2 to rounding, and with term A dropped
%   (FE.dbgNoConvA, a test-only switch) the slope falls to 1 -- the check that
%   the term is really there.
%
%   PRESSURE.  The convection term does not involve p, and the Brezzi-Pitkaranta
%   tau depends only on the design, so the pressure rows and columns of C are
%   zero: the Stokes-Brinkman matrix A carries everything else unchanged.

[N, dN, w] = nsQuad(FE.h);
NEL = FE.NEL;
Ue  = U(FE.edofMat);                     % NEL x 12
uxN = Ue(:, [1 4 7 10]);                 % nodal u of each element
uyN = Ue(:, [2 5 8 11]);                 % nodal v
wantJ = nargout > 1;
dropA = isfield(FE,'dbgNoConvA') && FE.dbgNoConvA;

re = zeros(NEL, 12);
if wantJ; Ce = zeros(NEL, 144); end
for q = 1:4
    Nq  = N(q,:);  dNq = dN(:,:,q);  wq = w(q);
    ux  = uxN*Nq.';           uy  = uyN*Nq.';
    uxx = uxN*dNq(1,:).';     uxy = uxN*dNq(2,:).';     % d u / dx, d u / dy
    uyx = uyN*dNq(1,:).';     uyy = uyN*dNq(2,:).';     % d v / dx, d v / dy
    cx  = ux.*uxx + uy.*uxy;  cy  = ux.*uyx + uy.*uyy;  % (u . grad) u
    for a = 1:4
        re(:,3*a-2) = re(:,3*a-2) + (wq*Nq(a))*cx;
        re(:,3*a-1) = re(:,3*a-1) + (wq*Nq(a))*cy;
    end
    if wantJ
        udN = ux*dNq(1,:) + uy*dNq(2,:);                % NEL x 4: u . grad N_b
        for a = 1:4
            wa = wq*Nq(a);
            rx = 3*a-2;  ry = 3*a-1;
            for b = 1:4
                cxb = 3*b-2;  cyb = 3*b-1;  Nb = Nq(b);
                mxx = rx + 12*(cxb-1);  mxy = rx + 12*(cyb-1);
                myx = ry + 12*(cxb-1);  myy = ry + 12*(cyb-1);
                Ce(:,mxx) = Ce(:,mxx) + wa*udN(:,b);
                Ce(:,myy) = Ce(:,myy) + wa*udN(:,b);
                if ~dropA
                    Ce(:,mxx) = Ce(:,mxx) + (wa*Nb)*uxx;
                    Ce(:,mxy) = Ce(:,mxy) + (wa*Nb)*uxy;
                    Ce(:,myx) = Ce(:,myx) + (wa*Nb)*uyx;
                    Ce(:,myy) = Ce(:,myy) + (wa*Nb)*uyy;
                end
            end
        end
    end
end
c = accumarray(FE.edofMat(:), re(:), [FE.ndof 1]);
if wantJ
    C = sparse(FE.iK, FE.jK, reshape(Ce.', 144*NEL, 1), FE.ndof, FE.ndof);
end
end
