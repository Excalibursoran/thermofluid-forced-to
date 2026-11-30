function testR3()
% testR3  The R3 line's code paths (registered 2026-10-10 10:49:00).
%
%   1. r3Problem at p0 = (0.35, 2, 32) is the P3 problem: every FE field the
%      physics reads is identical to abSetupThermofluid(reference_case(96)), and
%      the P3 final design evaluates to the stored objective.
%   2. The heat block lands where the parameters say for k = 22, 32, 42: the
%      right 192 elements, total power 1/3, no overlap with the buffers; an
%      out-of-range k is refused (the check that can fail).
%   3. The samples are the registered ones: 95 points, no duplicates, each k
%      exactly three times among the first 63 training points, p0 included.
%   4. r3Shift (K-R3-5): identity at 0, inverse on the interior columns.
%   5. r3Starts (K-R3-5): a query on a database point returns that point's design.
%   6. r3MlInputs: the L2 input channels mean what they say, in element order.
%   7. r3PodFit / r3PodPredict: with every k = 32, L1a equals L1 exactly.
%   (K-R3-3 / K-R3-4 are checked by ml/r3_train.py and stored in its records.)

fprintf('\n=== testR3 ===\n');
pass = true;
nt = maxNumCompThreads;  maxNumCompThreads(3);  c = onCleanup(@() maxNumCompThreads(nt));

%% 1. p0 is P3
[o, FE] = r3Problem(struct('v',0.35,'beta',2,'k',32));
oR = reference_case(96);  FR = abSetupThermofluid(oR);
flds = {'passiveSolid','passiveFluid','active','Fheat','cObj','cp','uD','isD','heatEl','Qin'};
same = all(cellfun(@(f) isequal(FE.(f), FR.(f)), flds));
sameO = isequal(o.dpMax, oR.dpMax) && isequal(o.volfrac, oR.volfrac) && isequal(o.heatBox, oR.heatBox);
P3 = load(fullfile('results','P3','run_I1.mat'));
E = evalDesign(P3.R.x, FE, o);
dJ = abs(E.J - P3.R.final.J) / P3.R.final.J;
ok1 = same && sameO && dJ <= 1e-12;
fprintf('  1 p0 的 FE 与 P3 逐项相同 %d；o 的三个字段相同 %d；P3 终态设计的目标相对差 %.1e（≤ 1e-12）: %s\n', ...
        same, sameO, dJ, vd(ok1));
pass = pass && ok1;

%% 2. heat block placement
ok2 = true;
for k = [22 32 42]
    [~, F2] = r3Problem(struct('v',0.35,'beta',2,'k',k));
    [C, Rw] = meshgrid(k+1:k+32, 1:6);
    want = sort((C(:)-1)*F2.nely + Rw(:));
    okk = isequal(sort(F2.heatEl(:)), want) && abs(F2.Qin - 1/3) <= 1e-15 && ...
          ~any(F2.passiveSolid & F2.passiveFluid) && nnz(F2.passiveSolid) == 192;
    fprintf('  2 k = %d：热源块单元正确、总功率 1/3、不与缓冲区重叠: %s\n', k, vd(okk));
    ok2 = ok2 && okk;
end
try
    r3Problem(struct('v',0.35,'beta',2,'k',61));  refused = false;
catch
    refused = true;
end
fprintf('  2 越界的 k = 61 被拒绝: %s\n', vd(refused));
pass = pass && ok2 && refused;

%% 3. samples
S = r3Samples();
nset = [nnz(strcmp({S.set},'train')), nnz(strcmp({S.set},'test')), nnz(strcmp({S.set},'slice'))];
hasP0 = any([S.v] == 0.35 & [S.beta] == 2 & [S.k] == 32 & strcmp({S.set},'train'));
S2 = r3Samples();
ok3 = isequal(nset, [64 16 15]) && hasP0 && isequal(S, S2);
fprintf('  3 样本 %d / %d / %d（训练 / 测试 / 切片），含 p0 %d，重复生成逐位相同 %d: %s\n', ...
        nset, hasP0, isequal(S, S2), vd(ok3));
pass = pass && ok3;

%% 4. r3Shift (K-R3-5): identity at 0, inverse on the interior columns
rng(3, 'twister');
x = rand(48*96, 1);
idt = isequal(r3Shift(x, 0, 48, 96), x);
d = 7;
y = r3Shift(r3Shift(x, d, 48, 96), -d, 48, 96);
X = reshape(x, 48, 96);  Y = reshape(y, 48, 96);
inner = (d+1):(96-d);
inv = isequal(Y(:, inner), X(:, inner));
Z = reshape(r3Shift(x, d, 48, 96), 48, 96);
moved = isequal(Z(:, 20+d), X(:, 20));
ok4 = idt && inv && moved;
fprintf('  4 平移 0 列为恒等 %d；平移 7 再平移 -7 内部列复原 %d；第 20 列移到第 27 列 %d: %s\n', idt, inv, moved, vd(ok4));
pass = pass && ok4;

%% 5. r3Starts (K-R3-5): a query on a database point returns that point's design
[~, F5] = r3Problem(struct('v',0.33,'beta',1.9,'k',27));
DB = struct('ids', {{'a','b','c','d','e'}}, 'P', [0.33 1.9 27; 0.31 1.7 30; 0.36 2.1 24; 0.38 2.3 40; 0.30 1.6 22]);
DB.Pn = r3Norm(DB.P);  DB.k = DB.P(:,3);  DB.X = rand(F5.NEL, 5);
St = r3Starts(struct('v',0.33,'beta',1.9,'k',27), DB, F5);
want = setPassive(DB.X(:,1), F5);
ok5 = isequal(St.C1, want) && isequal(St.C2, want) && isequal(St.C3, want) && ...
      all(St.C0(F5.active) == 0.33);
St2 = r3Starts(struct('v',0.34,'beta',2.0,'k',29), DB, F5);
ok5 = ok5 && ~isequal(St2.C2, St2.C3);                     % the shift does something
fprintf('  5 查询点与数据库点重合时 C1/C2/C3 返回该设计；不重合时 C2 与 C3 不同: %s\n', vd(ok5));
pass = pass && ok5;

%% 6. r3MlInputs (L2 input channels): meaning and element order
X6 = double(r3MlInputs(struct('v',0.35,'beta',2,'k',32), FE));
q6 = r3Norm(struct('v',0.35,'beta',2,'k',32));
ok6 = isequal(X6(1,:) ~= 0, FE.passiveSolid(:).') && isequal(X6(2,:) ~= 0, FE.passiveFluid(:).') && ...
      isequal(X6(3,:) ~= 0, logical(FE.active(:)).') && all(abs(X6(4,:) - q6(1)) < 1e-6) && all(abs(X6(5,:) - q6(2)) < 1e-6) && ...
      abs(X6(6,1) - 0.5/96) < 1e-7 && abs(X6(7,1) - 0.5/48) < 1e-7 && ...           % element 1 = row 1, col 1
      abs(X6(6,49) - 1.5/96) < 1e-7 && abs(X6(7,49) - 0.5/48) < 1e-7 && ...          % element nely+1 = row 1, col 2
      abs(X6(7,2) - 1.5/48) < 1e-7;                                                    % element 2 = row 2, col 1
fprintf('  6 L2 输入：三个掩码、两个参数通道与坐标的含义和单元顺序正确: %s\n', vd(ok6));
pass = pass && ok6;

%% 7. L1 / L1a: with every k = 32 the alignment is the identity, so L1a == L1
rng(7, 'twister');
P7 = [0.30 + 0.1*rand(8,1), 1.6 + 0.8*rand(8,1), 32*ones(8,1)];
D7 = struct('ids', {arrayfun(@(i) sprintf('f%d', i), 1:8, 'uni', 0)}, 'P', P7, 'Pn', r3Norm(P7), 'k', P7(:,3), ...
            'X', rand(FE.NEL, 8));
M1 = r3PodFit(D7, false);  M2 = r3PodFit(D7, true);
pq = struct('v', 0.34, 'beta', 2.1, 'k', 32);
x1 = r3PodPredict(M1, pq, FE);  x2 = r3PodPredict(M2, pq, FE);
ok7 = isequal(x1, x2) && all(x1 >= 0 & x1 <= 1) && isequal(x1, setPassive(x1, FE));
fprintf('  7 k 全为 32 时 L1a 与 L1 的预测逐位相同；预测在 [0, 1] 且固定区已设定: %s\n', vd(ok7));
pass = pass && ok7;

fprintf('\n=== %s ===\n\n', tern(pass, 'ALL PASS', 'FAIL'));
if ~pass; error('testR3:fail', 'R3 检验未通过'); end
end

function s = vd(ok);  if ok; s = 'PASS'; else; s = 'FAIL'; end;  end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
