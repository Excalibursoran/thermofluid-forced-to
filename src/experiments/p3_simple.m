function S = p3_simple(varargin)
% p3_simple  P3 reference channels: the straight channel and the two registered
% families (raised single channel, two branches), each family reduced to its
% best feasible member by the registered rule; then the four paired initial
% designs I1..I4 are frozen to results/P3/initial_designs.mat.
%
%   S = p3_simple()
%
%   Every member is evaluated in the SAME representation the optimiser works in
%   (96x48, filter + projection + Brinkman) and against the same limits.  The
%   picks are then re-analysed as crisp no-slip geometry on 96x48 and 192x96.
%   Rule (docs/preregistration.md, P3): among members with max(g_V, g_p) <= 1e-3
%   take the smallest J; if none is feasible take the smallest max(g_V, g_p) and
%   report the family as infeasible under these limits.

p = inputParser;
p.addParameter('outDir', fullfile('results','P3'));
p.parse(varargin{:}); q = p.Results;
if ~exist(q.outDir,'dir'); mkdir(q.outDir); end
tol = 1e-3;

o   = reference_case(96);
FE  = abSetupThermofluid(o);
FEf = abSetupThermofluid(reference_case(192));
D   = FE.nely*FE.h/3;

fprintf('\n########## P3 · 简单流道 ##########\n');
fprintf('限值：V_max %.2f（活跃区），Δp_max %.4f；可行 = max(g_V, g_p) ≤ %.0e\n', o.volfrac, o.dpMax, tol);

S = struct();
S.straight = member(FE, o, 'straight', struct());
fprintf('\nS1 直通道：J %.5f  V %.4f  dp %.2f  g [%+.3e %+.3e]\n', S.straight.J, ...
        S.straight.V, S.straight.dp, S.straight.g);

% ---- S2 raised single channel ----
fprintf('\nS2 抬升单通道族（w/D × r）：\n');
fprintf('%6s %6s %10s %8s %10s %11s %11s\n', 'w/D','r','J','V','dp','g_V','g_p');
fam = struct('p',{},'J',{},'V',{},'dp',{},'g',{},'grey',{},'x',{});
for wf = [1.0 0.9 0.8 0.7 0.6]
    for r = [0.25 0.5 0.75 1.0]
        m = member(FE, o, 'raised', struct('w',wf*D,'r',r));
        m.p.wf = wf;
        fam(end+1) = m; %#ok<AGROW>
        fprintf('%6.2f %6.2f %10.5f %8.4f %10.2f %+11.3e %+11.3e %s\n', wf, r, m.J, m.V, m.dp, ...
                m.g(1), m.g(2), tern(max(m.g) <= tol, '', '  不可行'));
    end
end
[S.raisedFam, S.raised, S.raisedFeasible] = pick(fam, tol);
fprintf('-> S2 选中 w/D = %.2f, r = %.2f：J %.5f（%s）\n', S.raised.p.wf, S.raised.p.r, ...
        S.raised.J, tern(S.raisedFeasible, '族内可行', '**族内无可行成员**'));

% ---- S3 two branches ----
fprintf('\nS3 双分支族（w_l/D × w_u/D × r）：\n');
fprintf('%6s %6s %6s %10s %8s %10s %11s %11s\n', 'wl/D','wu/D','r','J','V','dp','g_V','g_p');
fam = struct('p',{},'J',{},'V',{},'dp',{},'g',{},'grey',{},'x',{});
for wl = [0.3 0.4 0.5 0.6]
    for wu = [0.3 0.4 0.5 0.6]
        for r = [0.5 1.0]
            m = member(FE, o, 'branch', struct('wl',wl*D,'wu',wu*D,'r',r));
            m.p.wlf = wl;  m.p.wuf = wu;
            fam(end+1) = m; %#ok<AGROW>
            fprintf('%6.2f %6.2f %6.2f %10.5f %8.4f %10.2f %+11.3e %+11.3e %s\n', wl, wu, r, ...
                    m.J, m.V, m.dp, m.g(1), m.g(2), tern(max(m.g) <= tol, '', '  不可行'));
        end
    end
end
[S.branchFam, S.branch, S.branchFeasible] = pick(fam, tol);
fprintf('-> S3 选中 w_l/D = %.2f, w_u/D = %.2f, r = %.2f：J %.5f，max g %+.3e（%s）\n', ...
        S.branch.p.wlf, S.branch.p.wuf, S.branch.p.r, S.branch.J, max(S.branch.g), ...
        tern(S.branchFeasible, '族内可行', '**族内无可行成员：在此限值下不可行**'));

% ---- crisp re-analysis of the three references ----
fprintf('\n清晰几何复算（0.5 阈值，显式无滑移）：\n');
fprintf('%-10s %9s %9s %10s %10s %10s %11s %11s %9s\n', '设计','J表示','J清晰192','ΔJ', ...
        'dp表示','dp清晰192','g_V清晰','g_p清晰192','PeMax');
names = {'straight','raised','branch'};
for i = 1:3
    m = S.(names{i});
    E = evalDesign(m.x, FE, o);
    C = crispReanalysis(E.rho, FE, FEf, o);
    C.coarse = rmfield(C.coarse, {'T','U'});         % keep the fine fields only
    S.(names{i}).crisp = C;
    fprintf('%-10s %9.5f %9.5f %+9.2f%% %10.2f %10.2f %+11.3e %+11.3e %9.3f\n', names{i}, ...
            m.J, C.fine.J, 100*(m.J - C.fine.J)/C.fine.J, m.dp, C.fine.dp, C.gV, C.fine.gp, C.fine.PeMax);
end

% ---- freeze the paired initial designs ----
I = struct();
I.I1 = setPassive(0.35*ones(FE.NEL,1), FE);   % uniform, x = volfrac
I.I2 = S.straight.x;
I.I3 = S.raised.x;
I.I4 = S.branch.x;
meta = struct('date', datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
              'rule', 'docs/preregistration.md P3 (2026-09-19 09:37:23)', ...
              'hash_simpleChannel', fileSha256(which('simpleChannel')), ...
              'hash_evalDesign', fileSha256(which('evalDesign')));
save(fullfile(q.outDir,'simple_channels.mat'), 'S', 'meta');
save(fullfile(q.outDir,'initial_designs.mat'), 'I', 'meta');
fprintf('\nsaved -> %s\n       -> %s\n\n', fullfile(q.outDir,'simple_channels.mat'), ...
        fullfile(q.outDir,'initial_designs.mat'));
end

function m = member(FE, o, kind, p)
x = simpleChannel(FE, kind, p);
E = evalDesign(x, FE, o);
m = struct('p',p,'J',E.J,'V',E.V,'dp',E.dp,'g',E.g,'grey',E.grey,'x',x);
end

function [fam, best, feasible] = pick(fam, tol)
viol = arrayfun(@(m) max(m.g), fam);
ok = viol <= tol;
feasible = any(ok);
if feasible
    J = [fam.J];  J(~ok) = inf;
    [~, i] = min(J);
else
    [~, i] = min(viol);
end
best = fam(i);
end

function s = tern(c,a,b); if c; s = a; else; s = b; end; end
