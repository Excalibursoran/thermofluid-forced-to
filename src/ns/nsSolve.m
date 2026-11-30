function [U, S] = nsSolve(rho, FE, opt)
% nsSolve  Steady Navier-Stokes-Brinkman flow by Newton or chord iteration, with
% every unit of work counted and timed (the S-line gate is a cost comparison).
%
%   [U, S] = nsSolve(rho, FE)            % Newton from the Dirichlet lift
%   [U, S] = nsSolve(rho, FE, opt)
%
%   rho   (nely x nelx) physical density, 1 = fluid (as everywhere here)
%   FE    from abSetupThermofluid / abSetupStokes, plus FE.rhoF = rho_f = 9 Re_D
%         (absent = 0, i.e. Stokes solved with the Newton machinery)
%
%   EQUATIONS (docs/preregistration.md, S line).  R(U) = A U + rho_f c(U) on the
%   free dofs, A = the symmetrised Stokes-Brinkman matrix from brinkmanAssembly --
%   the SAME assembly the Stokes code uses, so rho_f = 0 reproduces it (V1) --
%   and c the Galerkin convection term (nsConvection).  Jacobian J = A + rho_f C.
%
%   opt fields (all optional)
%     init    'lift' (default) | 'stokes' (B0: solve Stokes first, LDL, counted)
%             | 'given' (use opt.U0)
%     U0      initial guess, ndof x 1 (Dirichlet entries are overwritten)
%     mode    'newton' (default): fresh LU of J at every iterate, backtracking
%             line search;  'chord': iterate with opt.M (the previous step's LU),
%             refactorise when the residual ratio exceeds 0.5 (rules below)
%     M       chord matrix: struct('dec', decomposition object of J(fd,fd))
%     A       prebuilt symmetric A (else assembled here and timed as asmA)
%     ensureAdj  true: on exit make sure a factorisation of J at the converged
%             state is available for the adjoint, timed as t.adj (default false)
%     maxIt 30, tolR 1e-10, tolU 1e-10, lsMin 1/256
%
%   CONVERGENCE (registered).  After each accepted update U <- U + lam*delta:
%   r = ||R_free|| / ||b|| <= tolR, ||lam delta_u||/||u|| <= tolU and
%   ||lam delta_p||/||p|| <= tolU, velocity and pressure blocks separately (the
%   pressure, up to 3e4 on grey designs, would otherwise dominate one combined
%   norm).  b = R(U_lift)_free.  At least one increment is always computed.
%
%   CHORD RULES (registered).  delta = -M \ R(U), trial Ut = U + delta,
%   q = ||R(Ut)|| / ||R(U)||:
%     q <= 0.5 or r(Ut) <= tolR  accept, keep M
%     0.5 < q < 1                accept; if not converged, refactorise at Ut
%     q >= 1                     reject; refactorise at U; one damped Newton step
%
%   ADJOINT FACTORISATION (registered cost rule).  S.adjReady is true when the
%   factorisation in hand was made, for THIS design, at the last iterate before
%   the final update -- then the final update met the 1e-10 step criterion and
%   that factorisation is the one the adjoint needs.  Newton always ends that
%   way; chord usually does not, and ensureAdj then pays one more assembly + LU.
%
%   S  converged, fail ('' | 'maxit' | 'linesearch'), nIt, nFact, nSolve, nRes,
%      nAsmJ, nReject, t.(asmA asmJ fact solve res stokes adj init total),
%      rHist, lamHist, M (factorisation in hand), adjReady, bnorm, dp, rFinal

if nargin < 3 || isempty(opt); opt = struct(); end
df = @(f, v) getf(opt, f, v);
init  = df('init', 'lift');   mode = df('mode', 'newton');
maxIt = df('maxIt', 30);      tolR = df('tolR', 1e-10);   tolU = df('tolU', 1e-10);
lsMin = df('lsMin', 1/256);   ensureAdj = df('ensureAdj', false);
rhoF = 0;  if isfield(FE,'rhoF') && ~isempty(FE.rhoF); rhoF = FE.rhoF; end

T = struct('asmA',0,'asmJ',0,'fact',0,'solve',0,'res',0,'stokes',0,'adj',0,'init',0,'total',0);
tAll = tic;
fd = FE.freedofs(:);  dd = FE.fixeddofs(:);
isP = false(FE.ndof,1);  isP(3:3:end) = true;
vel = ~isP;

% ---- A: the Stokes-Brinkman matrix, exactly as physThermofluidSens builds it ----
if isfield(opt,'A') && ~isempty(opt.A)
    A = opt.A;
else
    ta = tic;  A = brinkmanAssembly(rho, FE);  A = (A + A')/2;  T.asmA = toc(ta);
end

nRes = 0;  nFact = 0;  nSolve = 0;  nAsmJ = 0;  nReject = 0;
lastAsm = 0;  lastFact = 0;  refresh = false;

% ---- load norm: residual of the lift ----
Ul = zeros(FE.ndof,1);  Ul(dd) = FE.uD(dd);
Rl = resid(Ul);  bnorm = norm(Rl(fd));
if bnorm == 0; bnorm = 1; end

% ---- initial guess ----
ta = tic;
switch init
    case 'lift'
        U = Ul;
    case 'given'
        U = opt.U0(:);  U(dd) = FE.uD(dd);
    case 'stokes'
        ts = tic;
        dS = decomposition(A(fd,fd), 'ldl');
        U = Ul;  U(fd) = dS \ (-A(fd,dd)*FE.uD(dd));
        T.stokes = toc(ts);
    otherwise
        error('nsSolve:init', '未知初值方式 %s', init);
end
T.init = toc(ta) - T.stokes;

R = resid(U);  Rf = R(fd);  r = norm(Rf)/bnorm;

M = [];  mFresh = false;   % mFresh: M was formed for THIS design at the current U
if strcmp(mode, 'chord')
    assert(isfield(opt,'M') && ~isempty(opt.M), 'nsSolve:chord', '弦模式需要 opt.M');
    M = opt.M.dec;
end

rHist = r;  lamHist = [];  conv = false;  fail = '';  adjReady = false;
for it = 1:maxIt
    switch mode
        case 'newton'
            M = factorAt(U);  mFresh = true;
            [ok, U, R, Rf, r, dU, lam] = newtonStep(U, Rf, M);
            if ~ok; fail = 'linesearch'; break; end
            mAtPrev = true;                 % M was made at the point before the update
        case 'chord'
            mAtPrev = mFresh;
            ts = tic;  delta = -(M \ Rf);  T.solve = T.solve + toc(ts);  nSolve = nSolve + 1;
            Ut = U;  Ut(fd) = Ut(fd) + delta;
            Rt = resid(Ut);  Rtf = Rt(fd);  rt = norm(Rtf)/bnorm;
            qq = norm(Rtf)/max(norm(Rf), realmin);
            if rt <= tolR || qq < 1
                dU = zeros(FE.ndof,1);  dU(fd) = delta;  lam = 1;
                U = Ut;  R = Rt;  Rf = Rtf;  r = rt;
                refresh = (qq > 0.5) && (rt > tolR);
            else
                nReject = nReject + 1;
                M = factorAt(U);  mFresh = true;
                [ok, U, R, Rf, r, dU, lam] = newtonStep(U, Rf, M);
                if ~ok; fail = 'linesearch'; break; end
                mAtPrev = true;  refresh = false;
            end
        otherwise
            error('nsSolve:mode', '未知模式 %s', mode);
    end
    rHist(end+1) = r;  lamHist(end+1) = lam; %#ok<AGROW>
    du = norm(dU(vel))/max(norm(U(vel)), realmin);
    dpn = norm(dU(isP))/max(norm(U(isP)), realmin);
    if r <= tolR && du <= tolU && dpn <= tolU
        conv = true;  adjReady = mAtPrev;  break;
    end
    mFresh = false;                          % U has moved past the point M was made at
    if strcmp(mode,'chord') && refresh
        M = factorAt(U);  mFresh = true;
    end
end
if ~conv && isempty(fail); fail = 'maxit'; end

% ---- the factorisation the adjoint needs ----
adjExtra = false;
if conv && ensureAdj && ~adjReady
    adjExtra = true;
    ta = tic;
    M = factorAt(U);  adjReady = true;
    T.adj = toc(ta);
    % factorAt added its own assembly/factor time to asmJ/fact; move it to adj
    T.asmJ = T.asmJ - lastAsm;  T.fact = T.fact - lastFact;
    nAsmJ = nAsmJ - 1;  nFact = nFact - 1;
end

T.total = toc(tAll);
S = struct('converged',conv,'fail',fail,'nIt',numel(lamHist),'nFact',nFact,'nSolve',nSolve, ...
           'nRes',nRes,'nAsmJ',nAsmJ,'nReject',nReject,'t',T,'rHist',rHist,'lamHist',lamHist, ...
           'adjReady',adjReady,'adjExtra',adjExtra,'bnorm',bnorm,'dp',NaN,'rFinal',r,'rhoF',rhoF,'mode',mode,'init',init);
S.M = struct('dec', M);
if isfield(FE,'cp'); S.dp = FE.cp' * U; end

%% ---------------- nested ----------------
    function Rv = resid(V)
        tr = tic;
        Rv = A*V;
        if rhoF ~= 0; Rv = Rv + rhoF*nsConvection(V, FE); end
        T.res = T.res + toc(tr);  nRes = nRes + 1;
    end

    function D = factorAt(V)
        tj = tic;
        if rhoF ~= 0
            [~, Cm] = nsConvection(V, FE);
            J = A + rhoF*Cm;
        else
            J = A;
        end
        Jff = J(fd,fd);
        lastAsm = toc(tj);  T.asmJ = T.asmJ + lastAsm;  nAsmJ = nAsmJ + 1;
        tf = tic;  D = decomposition(Jff, 'lu');  lastFact = toc(tf);
        T.fact = T.fact + lastFact;  nFact = nFact + 1;
    end

    function [ok, Un, Rn, Rnf, rn, dUn, lamn] = newtonStep(V, Rvf, D)
        % one Newton increment with backtracking on ||R||
        ts2 = tic;  dl = -(D \ Rvf);  T.solve = T.solve + toc(ts2);  nSolve = nSolve + 1;
        lamn = 1;  r0 = norm(Rvf);  ok = false;
        while lamn >= lsMin
            Un = V;  Un(fd) = Un(fd) + lamn*dl;
            Rn = resid(Un);  Rnf = Rn(fd);  rn = norm(Rnf)/bnorm;
            if rn <= tolR || norm(Rnf) <= (1 - 1e-4*lamn)*r0
                ok = true;  break;
            end
            lamn = lamn/2;
        end
        dUn = zeros(FE.ndof,1);  dUn(fd) = lamn*dl;
        if ~ok; Un = V;  Rn = resid(V);  Rnf = Rn(fd);  rn = norm(Rnf)/bnorm; end
    end
end

function v = getf(s, f, d)
if isfield(s, f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end
