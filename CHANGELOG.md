# CHANGELOG — thermofluid-forced 〔Claude · 代码审查补丁：不改变已存论文结果〕

## v1.8.1-dev-review — 2026-11-08 — 代码审查补丁（不改变已存论文结果）

- 从 `v1.8.0-dev-backoff` 复制，清单 `docs/MANIFEST_freeze_backoff_2026-11-08.sha256`；**`v1.8.0-dev-backoff` 自此冻结**（实验 B/B′、Q1–Q6 重算，以及 2026-11-06 提交的论文 v2.9 引用的代码，均以该基线标签为准）。
- 依据：2026-11-08 对 `src/core`、`physics`、`opt`、`loop`、`ns`、`r3` 的代码审查。下面的改动不改变任何已存论文结果的数值；若重跑实验 B′ 的固定预算抛光，可行性判定会改用收紧上限。
- 新增 `src/tests/testThermalConsistency.m`，加入 `runAllTests`（现为 14 项）。`physThermofluid`（`crispSolve`、`nsThermo` 用）和 `physThermofluidSens`（优化器用）各自装配热算子，此前没有测试比较两者；现在要求同一流场下 J、T 逐位相同（adv、cons 两种形式 × 3 个设计）。反向检验：两种形式交叉时 T 必须不同。
- `skipRun`：B′（`dpBackoffTrue`）的固定预算抛光原来按原 dpMax 判可行，和运行所解的收紧问题不一致；现在用 `(1 − m)·dpMax`，m 取检查点那一步的回退量。已存的 B/B′ 报告不读 `R.budget`，不受影响。
- `physStokes`：流场用 `FE.Kstab` 里的常数 τ，伴随也没有 dτ/dρ 项，而 `abSetupStokes` 默认 `stab = 'brinkman'`；新增断言 `FE.stabMode == 'const'`。`testStokes` 的问题定义显式加 `'stab','const'`（physStokes 原本就用 `FE.Kstab`，测试数值不变）。
- `nsThermo`：把 `nsSolve` 实际用的 `S.rhoF` 传给 `nsCellRe`。原来 FE 没有 `rhoF` 字段时（`nsSolve` 按 0 处理），会在流场收敛后才报错。
- `physThermofluid`、`physThermofluidSens`：注释注明 SUPG 开启时右端热源缺稳定化项（参考算例 SUPG 关闭，不受影响）。
- `README.md` 补记出口两端节点的离散选择与实测影响、以及 MATLAB R2024b 复现环境要求。
- 2026-11-08 复制并修改后在 MATLAB R2024b Update 9 下 `runAllTests` 14/14 通过；另做三项一次性核对：B′ 抛光返回的 g_p 为 0.722884（原上限下为 0.636740），与收紧上限重算逐位一致；`physStokes` 遇 `'brinkman'` 报 `physStokes:stab`；`nsThermo` 对缺 `rhoF` 字段正常输出 `ReCellMax = 0`。

## v1.8.0-dev-backoff — 2026-10-17 — 分出实验 B

- 从 `thermofluid-forced-v1.7.0-r3` 完整复制，**2078 个文件逐一哈希核对一致**（`ml/__pycache__` 不计）；
  清单 `docs/MANIFEST_freeze_r3_2026-10-17.sha256`，同一份放进 R3 副本的 `docs/`（该文件本身不在清单内）。**R3 副本自此冻结**。
  复制后 `runAllTests` 13/13 通过（`results/allTests_backoff.log`）。
- 登记：`docs/preregistration.md` "实验 B"一节（2026-10-17 13:06:11，早于下面的任何代码改动与运行）。依据：导师 10-12 回信选项 (a)；
  设计稿在 `<supervisor-correspondence>` 第 4 节。
- **改动已有文件（唯一一处）**：`skipRun` 新增 `opt.dpBackoff`（标量 m 或 `'adaptive'`，默认 0）。只在跳过步把交给 MMA 的压降约束值与梯度
  按 dpMax_eff = (1 − m)·dpMax 重算；真实步、收敛判据、所有记录的误差（`corrErr`、`err.*`、`gpPred`）仍按原 dpMax。
  新记录 `hist.mBack`（每步实际用的 m，真实步为 0）。自适应档 m_k = 到该步为止真实步 `corrErr` 低估侧的 95% 分位（无观测时 0，上限 0.5）。
  m = 0 不进回退分支（K-B1 逐位核对）。
- 新增 `src/experiments/b1_backoff.m`：`part` = `smoke`（K-B1、K-B2）/ `run`（48 次网格，可按起点拆进程，已存在的结果不重算）/
  `report`（B1–B4、补救运行 `fullOrderRun`、保体积清晰化核对 → `results/backoff/backoff.json`、`B_tables.md`）。
- 运行与判定见 `docs/backoff_B.md`。**实验 B 判定 13:40：H-B1 不成立（NN 0/24、H 0/24 收敛）**；事后诊断 `b2_backoff_diag`。
- **实验 B′（同日，登记 13:45:52，用户指定）**：`skipRun` 加 `opt.dpBackoffTrue`（默认 false）——真实步也用 (1 − m)·dpMax，整个运行解收紧问题；
  算式与 `evalDesign` 改 dpMax 逐位相同（K-B′1）；实验 B 路径未变（K-B′2）；新记录 `hist.gpOrig`。新增 `b3_backoff_prime.m`（smoke / run / fadapt / report）；
  `b2_backoff_diag` 加文件模式与输出名参数。运行 NN 12 次 + F_m 12 次。**判定 14:0x：H-B′1 不成立（NN 0/12；F_m 12/12，目标代价 +0.33% / +0.85%）**。

## v1.7.0-dev-r3 — 2026-10-10 — 分出 R3 线

- 从 `thermofluid-forced-v1.6.0-ns` 完整复制，**643 个文件逐一哈希核对一致**；清单 `docs/MANIFEST_freeze_ns_2026-10-10.sha256`。
  复制后 S 线副本复核未变，**自此冻结**。计划：`..\R3主线_跨条件布局预测_落实与验证计划_v4.md`（五项决定 2026-10-10 已定）。
- 登记：`docs/preregistration.md` 的"R3 线"一节（2026-10-10 10:49:00，早于任何 R3 代码与运行）；
  关口操作细节补登（10:55:36，早于任何关口运行）。运行记录：`docs/r3_layout_prediction.md`。
- 新增 `src/r3/`（只新增，已有函数不改）：`r3Problem`（参数 (v, β, k) → (o, FE)）、`r3Samples`（登记的 64 / 16 / 15 点）、
  `r3Run`、`r3Feasibility`、`r3Shift`、`r3Norm`、`r3Database`、`r3Starts`（C0–C3）、`r3U1`（修复，20 次真实求解含第一次检查）、
  `r3GateReport`（关口 G-R3 与只报告的量）。
- 新增实验：`r3_dataset`（S-3，先做 K-R3-1）、`r3_gate`（S-5）、`r1r2_support`（支撑任务 R1-1、R2-c，只读已存结果）。
- 新增测试 `testR3`（5 项），`runAllTests` 加入它（13 项）。`init_project` 的说明加上 R3 文件。
- K-R3-1 通过（10:52）：p₀ 上的 C0 运行逐位复现 P3 的 I1（240 步，J = 5.0632078693941844，最终设计逐位相同）。
- 又新增：`r1_walltime`（R1-0 配对墙钟，操作细节 11:10:32 补登）、`r1_walltime_diag`（R1-0 判定后的探索性耗时拆分，不登记）、
  `r3_tables`（从结果生成 `results/r3/R3_tables.md`）；`r3_gate` 加 `report` 参数（并行拆分时不出部分报告）；
  `r3GateReport` 加只报告的量（与 C0 最优设计的差异、400 步内收敛、F20 复现核对），关口公式未变。
- 运行（2026-10-10）：S-3 数据 95/95 收敛；测试 13/13；S-5 关口 **G-R3 成立（只有热启动一项）**；R1-1、R2-c 完成；
  **R1-0 不成立**（P5b 的"17–33%"按登记撤回）。详见 `docs/r3_layout_prediction.md`。
- S-6 至 S-8（2026-10-10 下午至 22:40；用户变更 D-Z1，操作细节 13:38:40 补登）：
  - 新增 `src/r3/r3MlInputs`、`r3PodFit`、`r3PodPredict`、`r3EvalReport`；实验 `r3_ml_export`、`r3_learned`、`r3_tsolve`、`r3_hard`、`r3_walltime_r3`；
  - 新增 `ml/r3_net.py`、`ml/r3_train.py`：按单元并行训练，用锁文件领取，结果与拆分无关；
  - `testR3` 增至 7 项，全部通过。
- 结果：
  - H-R3-1、H-R3-2 成立（L2）；
  - 学习曲线：L2 用 16 个样本即优于非 ML；
  - 回本：L2 训练约为数据成本的 11–12 倍；
  - H-R3-3 不成立；墙钟抽样与步数一致。
  - 训练开始后改过 `ml/r3_train.py` 的组装步骤，启动时的版本存为 `results/r3/ml/r3_train_at_launch.py`。

## v1.6.0-dev-ns — 2026-10-08 — 分出 S 线

- 从 `thermofluid-forced-v1.5.0-ml` 完整复制，**602 个文件逐一哈希核对一致**；清单 `docs/MANIFEST_freeze_ml_2026-10-08.sha256`。
  复制后 ML 副本复核未变，**自此冻结**（N 线、G 线证据以它为准）。计划：`..\NS在线初值落实与验证计划.html`。
- 新增 `src/ns/`：`nsSolve`（牛顿 / 弦，逐项计次计时）、`nsConvection`（对流项与精确雅可比）、`nsQuad`、`nsThermo`、`nsFlow`、
  `nsCellRe`、`nsLoadFrames`、`nsP1Design`。
- 改动已有文件，均为默认为空的可选参数：`physThermofluid(rho, FE, Uin)`（给定流场）、`crispSolve(rho, FE, flowFun)`（流动求解句柄）；
  `runAllTests` 加 `testNS`，**12/12 通过**（逐位回归测试全过，默认路径未变；日志 `results/allTests_ns.log`）。
- 新增实验：`ns_s1_verify`（V1–V10 与 T_rest）、`ns_v5_diag`、`ns_gate0`（关口 0 重放）、`ns_gate0_report`；
  `ml/ns_init_model.py`（InitCNN）、`ml/ns_tg.py`（t_g 计时）。结果在 `results/ns/`。
- 登记：`docs/preregistration.md` 的 S 线各节；运行记录：`docs/ns_initial_guess_S.md`。
- S1：V1–V4、V6–V9 通过，**V5 未通过**（直通道 NS 与 Stokes 压降差 0.110% > 0.1%；诊断为共用离散的一阶误差，随网格减小）。
  按 V8，Re 15.7 的重放用 192×96。继续 S2 是偏离登记的决定，用户 2026-10-09 00:34 确认。
- S2（2026-10-09）：**G0 不成立**（Re 15.7 判定集 S(0.9) = 0.02%，门槛 10%；预算中位 6.0 s < 最小训练 17.4 s），ML 初值路线按登记停止，S3–S5 不做。
  三档 Re 只报告：S(0.9) −1.1% / −1.0% / 0.02%，S(1) 约 29%，与 Re 无关。结果 `results/ns/gate0/`。
  `ns_gate0_report` 加 `out` 参数（判定集先出 `report_decision.*`）与计时离群检测；`ns_gate0` 无改动。
- 2026-10-10：新增 `ns_s_tables`（从结果直接生成 Markdown 表格 → `results/ns/S_tables.md`）与数据汇编 `docs/S线数据汇编_2026-10-10.md`；
  核对：结果里记录的源文件哈希与当前代码全部一致，输入设计序列哈希与 ML 副本冻结清单一致。

## v1.5.0-dev-ml — 2026-09-20 — 分出 ML 工作线

- 从 `thermofluid-forced-v1.1.0-noml`（v1.4.1-dev）完整复制，**447 个文件逐一哈希核对一致**；
  清单存为 `docs/MANIFEST_freeze_source_2026-09-20.sha256`。复制后源项目原样未动（逐一复核过）。
- **源项目就地冻结**：P0–P6 与 P5b 的登记证据以它为准；本副本只做 N 线（学习型灵敏度代理），
  方案见 `..\ML实施计划.html`。两边数字冲突时以源项目为准。
- 本副本的改动从这条以下开始记录；以下条目继承自源项目。

### G 线 · 数据几何分析，描述性（2026-10-08）

- 新增 `ml/manifold.py`（K2–K6 核对与 Q1–Q5）、`ml/manifold_figs.py`（3 张图）、`src/experiments/n9_snap.m`（按 `n4_closedloop` 的 N3 原样重跑 NN，只多存每步快照）。
  不改动任何已有源文件，测试集不受影响。
- 核对：保持与网络误差复算与登记值一致；重跑的 4 次 NN 闭环在 600 步上 `hist.xsum` 与已存运行全部相同；`--q5` 重跑时 A 阶段输出逐行相同。
- 输出：`results/manifold/`（JSON、日志、图、输入数据哈希 `data_sha256.json`）、`results/nn/snap/`（NN 闭环每步的 ρ 与真值灵敏度）。
- 登记 22:10:11、判定 22:40:20，见 `docs/preregistration.md`；运行记录见 `docs/learned_surrogate_N.md` 的 G 线一节。

### N2–N6 · 训练、闭环、泛化、计时（2026-09-24 至 10-03）；N 线结束

- `ml/`：`model.py`（第一阶段 U-Net 的副本，零初始化输出层）、`train.py`（留一起点、`--bases`/`--tag`）、
  `bridge.py`、`make_ref.py`、`analyze.py`；`src/core/nnBridge.m`、`nnPredict.m`；`skipRun` 新增方法 NN / ANN 与 `opt.nn`。
- 新增 `testNNBridge`（MATLAB 与 Python 输入构造相差 1.8e-9；零输出模型等于保持式），全部测试 **11/11**。
- 新增 `n4_closedloop`、`n4b_timing`、`n6_cell`。闭环对照（H 在 K2mv20 × I2）与 P5b 已存运行逐位相同；
  导热比 10 的在策略数据与 P5 已存运行逐位相同。
- 判定见 `docs/preregistration.md`：H-N1 成立，H-N2 放弃，H-N3 不成立，H-N4 按口径成立而读法更正，H-N5、H-N6 成立。
- `docs/boundary_P5.md` 追加 9.5 节，更正 9.4 节对 I2 极限环的读法。
- 运行记录与结论：`docs/learned_surrogate_N.md`。

### N1 · 数据与零成本基准（2026-09-24）

- `fullOrderRun`：`snapSens`（默认关闭）——快照时一并记录 ρ 空间的 dJ/dρ 与 dΔp/dρ。
- `skipRun`：`snapEvery` / `snapSens`（默认关闭）——诊断模式下每步记录（状态, 真值），即**在策略**数据。
- 新增 `n1_dataset`（D-off，1105 样本）、`n1b_onpolicy`（D-on，2400 帧）、`n1c_baselines`（零成本预测器在同一批状态上的精度）、
  `ml/data.py`（Python 读取与体检）。
- 核对：`runAllTests` 10/10、0 条警告；D-off 重跑终值与冻结项目逐位一致；D-on 轨迹与 P4 已存诊断运行**逐位相同**；
  numpy 复算与 MATLAB 逐格一致；合并后的保持式压降值误差 0.198 与 P4 登记值相同。
- `docs/preregistration.md` 追加 N 线一节（11:23:19，早于任何训练）。
- `docs/learned_surrogate_N.md`：运行记录，含三项发现（训练分布不对、离线精度不能预测闭环、POD 等于线性）与一处更正。

## v1.4.1-dev-claude（动画）— 2026-09-20 — 优化过程的动画数据

- `fullOrderRun` 新增 `opt.snapEvery`（默认 0）：大于 0 时每隔若干步把物理密度记进 `R.snap`。
  默认关闭时行为完全不变——`runAllTests` 10/10 通过，其中 `testP3Loop`、`testP4Skip`、`testP5Triggers` 都是逐位比较。
- 新增 `src/experiments/p3_animate.m`：用快照重跑 I1、I2（每 3 步一帧），对每帧另解一次状态得到温度与速度场，
  导出 PNG 图集与 `frames.json` 到 `results/anim/`。**可视化用途，不进入登记证据。**
- 重跑与已存运行一致（3 线程）：I1 第 240 步收敛 J 5.063208、I2 第 375 步收敛 J 5.063205，
  与 `results/P3` 中对应运行的差都是 **0.00e+00**。
- 页面：`forced-convection-TO\动画_优化过程.html`（图已内嵌，约 0.5 MB）。

## v1.4.1-dev-claude（迁移）— 2026-09-19 — 移入 <project-root>/<tool>/forced-convection-TO

- 应用户要求，把本项目与论文大纲集中到新文件夹 `<project-root>/<tool>/forced-convection-TO`：
  本项目 → `forced-convection-TO\thermofluid-forced-v1.1.0-noml\`；大纲 → `forced-convection-TO\thesis\07_论文大纲_v1.1.md`。
  用的是**移动**而不是复制，免得出现两份都会被修改的 Claude 副本。
- 移动前后 438 个文件哈希逐一相同；代码、配置、结果文件都未改动，`VERSION` 不变。
  `results/manifest.json` 与证据索引只存相对路径，不需要重新生成。
- 在新位置重跑全部测试：10/10 通过，0 条警告；`which` 解析到新位置；测试没有新建或改动任何文件。
  `results/allTests.log` 换成这次的输出。
- Codex 原件按复制时的清单复核：437 个文件都未变。
- 改动：README 的 `cd` 路径、核对命令、大纲路径与来源说明；本条目。

## v1.4.1-dev-claude — 2026-09-19 — 复制到 <project-root>/<tool> 并标注

- 应用户要求，从 `<project-root>/<tool>/thermofluid-forced-v1.1.0` 完整复制到 `<project-root>/<tool>/thermofluid-forced-v1.1.0-noml`。
  437 个文件逐一哈希核对一致；复制时的清单存为 `docs/MANIFEST_from_Codex_2026-09-19.sha256`。
  **Codex 原件保持原样**（沿用热弹性项目 2026-09-17 复制时的做法）。
- 本副本的改动：README 标题与标注、新的 `cd` 路径与来源说明；`init_project` 横幅加〔Claude〕；本条目。
  代码、配置、结果文件都未改动。
- 复制后在新位置重跑了全部测试，并重新生成 `results/manifest.json` 与证据索引。

## v1.4.1-dev — 2026-09-19 — P5b 组合实验：间隔 2 × 移动限

- 判据 20:57:08 登记，早于任何组合运行；`p5_cells` 增加 K2mv05、K2mv20（默认列表不含它们，P5 的登记结果不受影响）；
  新增 `p5b_report`。20 个新运行，F 复用 P5。
- **登记判定**：C1 成立（K2mv05 × H 3/4）；C2 不成立（泰勒压降值三格都更差）；C3 不成立，方向相反（移动限 0.2 最好）。
- **事后公平性检查（非登记）**：与各起点三种移动限里最好的 F 比较，K2mv05 的节省不能保留（节省来自 F 变慢）；
  **K2mv20 × H 保留：3/4 个起点省 17–33%**，1/4 不收敛，r = 0.5 时 2/4。
- 论文大纲写在 `<project-root>/<tool>/docs/07_论文大纲_v1.0.md`。

## v1.4.0-dev — 2026-09-19 — P5 完成、P6 证据包：计划 P0–P6 全部完成

### P5 适用边界与纠偏（判据 11:29:47 登记；修订 11:45:05、14:21:59，均早于任何测试格运行）

- 新增：`abSetupThermofluid` 的 `flowScale`（默认 1，逐位不变）；`skipRun` 的方法 `HT`（压降值用一阶泰勒模型）、
  触发 `trig`（余量 / 漂移 / 收尾）与 `moveSkip`；`p5_cells`、`p5_problem`、`p5_tune`、`p5_run`、`p5_report`；`testP5Triggers`
  （默认选项与 P4 逐位相同；总是触发时与 F 逐位相同；泰勒值精确；流量缩放精确）。
- 调参第一轮 18 组在调参数据上全部退化为 F，是设计疏漏；修订第二轮后，仍无组合优于 F。
  按规则冻结的 HC 等同于 F；第二轮的最好组合作为探索臂 HX 单独报告。
- **结果**：B1 成立（主口径下 H 在 12 格都无效；r = 0.19 时 K2 有效）；B2 不成立（HC 一步未跳）。
  **唯一接近有效的是校正间隔 2**：4/4 收敛，省 5–26%。流量 ×2 时单元 Pe = 1.04，终态均无下冲。

### P6 证据包

- `docs/research_summary.md`：全部阶段的结论、可主张的内容、局限、未通过的检查、未开展的扩展。
- `tools/make_evidence_index.m` → `results/runs_index.csv`（每个运行的配置、网格、线程数、运行时源码哈希、真实终态）
  与 `results/manifest.csv`（每张图的脚本与输入数据哈希）。
- `p6_fig_setup` → `results/P6/fig_setup.pdf`：问题设置图，由求解器用的同一套设置画出。

### 发现：逐位复现依赖线程数

`testPortRegression` 在 3 线程下失败（U 差 1e-12），但代码并没有改。原因是冻结快照在 12 线程下录制。
现在凡是做逐位比较的测试，都在内部设定录制时的线程数；每个运行的出处里记录线程数。

## v1.3.0-dev — 2026-09-19 — P4 完成：无净收益

- 判据 2026-09-19 10:20:09 登记，先于任何 P4 运行（冒烟运行事先声明，不计入分析）。
- 新增 `skipRun`（F / H / L / P / AH / AL / AP；`F` 与 `fullOrderRun` 逐位相同）、`evalPredicted`
  （跳过的步：只由设计决定的量精确计算，ρ 空间预测后用当前设计精确走滤波/投影链）、
  `p4_perf`（单进程顺序计时）、`p4_diag`（诊断运行）、`p4_report`；`testP4Skip`。
- `evalDesign` 增加 ρ 空间灵敏度与分项计时输出（原有数值不变，`testP3Loop` 逐位检验）。
- `physThermofluidSens`：注释更正（单元 Pe 的门槛是 1 不是 2），代码未改。
- **结果**：H1 不成立（0/4，所有方法）；H2 不成立（体积也违反）；H3、H4（24/24 无泄漏）、H5（闭合 ≤ 0.85%）成立。
  按计划停止规则，神经网络阶段不启动。
- **计时教训**：P3 的四进程并行计时偏高约 2.4 倍；单进程持续运行又比短冒烟慢 1.5–1.9 倍（很可能降频）。
  只在同一批运行内部比较；P5 起用"真实求解当量"成本模型。

## v1.2.0-dev — 2026-09-19 — P3 完成：全求解基线（交付基线 P0–P3 齐备）

### P3 之前的收尾

- **投影选择在最终数值下重跑**：第一次扫描（2026-09-16 16:01）早于稳定化修改（16:07）。
  重跑后规则仍选 β = 4、W/48（Δp 误差 +8.4% / +3.1%）。验证文档第 6 节原先的 +3.6%、+53% 已更正；
  旧结果另存为 `projection_choice_constTau.mat`。
- **Δp_max = 2 × 308.9026813 = 617.8053626**（原来手写 617.806）。
- **P2 交付物补齐**：`results/P2/taylor_checks.mat` 与 `taylor.png`。数据直接取自 `testFullChain` 的返回值。
- **P1 补报**：热点温度随网格的变化（最细两档 0.02%）；min(T) = 0，无下冲。
- **文档更正**：单元 Pe_h = |u|h/(2a) 的振荡门槛是 1，验证文档原写"远小于 2"；直通道 J 原写 7.0565，实为 7.0568。

### 发现并修复：移植的 `polishToFeasible` 算的是旧问题

它仍用旧项目的求值链：不投影，体积按全部单元平均（含热源块和缓冲区），体积梯度当常数传入。
在本问题上三处都错，而且都不报错。现在新增 `evalDesign` 作为**唯一的求值链**
（就是 P2 验证过的那条），循环、打磨和测试共用；打磨只更新活跃分量。

### P3（判据 2026-09-19 09:37:23 登记，先于任何 P3 代码）

- 新增 `fullOrderRun`（每步真实求解；按 C1 可行 / C2 步长 / C3 KKT 停止，目标曲线不参与判断）、`kktResidual`、
  `simpleChannel`（直通道、抬升单通道族、双分支族）、`crispReanalysis`（阈值化 → 96 与 192 两套网格显式无滑移，几何不变）。
- 新增 `testP3Loop`：求值数值与独立计算逐位相同，中心差分 ≤ 5e-9，KKT 残差双向检验，循环记账，打磨，清晰复算，几何。
  全部测试 8/8 通过。
- **结果**：四个配对初始设计全部收敛（174–375 步），终态为同一设计（清晰几何两两最多差 1 个单元）；
  清晰 J = 5.0929，比最强简单流道低 12.5%，比直通道低 28.3%。双分支族整族不可行（32/32）。
  清晰体积检验 0.5 阈值下 2/4 通过，登记的保体积补救 4/4 通过。
- **交给 P4/P5**：MMA 约占每步 29%，成本核算必须包含；单元 Pe 终态 0.93、采样最大 1.005，
  SUPG 关闭的前提已到边界。
- **协议修改（2026-09-19 10:08:10 登记，经用户同意）**：P4 起清晰体积检验以保体积阈值为主口径，
  0.5 阈值作参考。不追溯 P3；代码默认值不变。

## v1.1.0-dev — 2026-09-16 — P0–P2 完成：问题冻结、物理验证、全链梯度

按 v1.0 计划新建项目，代码移植自已冻结的 `<project-root>/Thermofluid`。

### 移植与冻结

- 旧项目 80 个文件的哈希写入 `docs/freeze_Thermofluid_2026-09-15.json`；旧项目未作任何改动。
- 移植 23 个文件，`docs/port_manifest.tsv` 记录来源与哈希。
- `testPortRegression`：旧问题定义下，梯度、Δp、Δp 梯度、T、U **逐位相同**，J 相对差 ≤ 2.3e-16。
  这是"复用"两个字的全部依据。

### 问题定义（P0）

- 热源由顶壁边界热流改为**非设计固体块内的体积热源**，总功率不变（1/3）；
  目标改为块内**面积平均**温升（权重由形函数积分构成，对双线性 T 精确）。
- 新增**固定区域**：热源块（固体）、进出口缓冲区（流体）。滤波后强制、梯度置零、不计入体积。
- 压降改为**截面平均**（Q1 压力沿边线性，梯形权重精确）。
- 网格档位 96 / 144 / 192（nelx 须为 48 的倍数），滤波半径按**物理尺度** rmin = nelx/48。
- Δp_max = 2 × 直通道压降（冻结参数下 96×48：308.9）= 617.8。
- 无量纲数：Pe_D = 11.1、k_s/k_f = 3；适用范围 Pr ≳ 11 的液体（水 Re_D = 1.59，惯性已可见）。

### 两处被测量逼出来的数值修改（P1）

1. **压力稳定化改为 Brinkman 感知** τ_e = h²/(12μ + α_e h²)。
   原因：α_max 提到 1e6 后，纯 Stokes 的常数 τ 让灰区离散速度远非无散，热收支差 55%。
   效果：近二值设计 −1.08% → −0.47%。τ 因此与设计相关，**其导数进入流体伴随**。
2. **对流项改为守恒形式** ∫w∇·(uT)。效果：热收支在所有设计上闭合到 1.3e-14。
   但预登记的 A3（"灰设计上解会改变"）**不成立**——J 只变 0.2%，
   所以它的价值是让热收支成为可用的验收量，**不是提高了解的精度**。

### 按登记规则选定的两个参数（P1）

- **α_max = 1e6**：同几何对比下 Δp 误差 −1.5% / −2.6%，固体区对流 ≤ 0.26%。
  第一次的对比口径（滤波解对锐边无滑移解）混了两种效应且非单调，已作废。
- **投影 β = 4、rmin = W/48**：滤波表示与阈值化几何的 Δp 差 +8.4% / +3.6%（符号偏保守）。

### 验证结果

- **P1**：质量 4.3e-15；纯导热极限 1e-13；热收支 ≤ 1.3e-14；最细两档 J ≤ 0.01%、Δp ≤ 0.71%；
  无回流；对流使热点温升降到纯导热的三分之一。
- **P2**：18 项全链 Taylor 全部通过（原始斜率 2.00、相对 1.00、中心差分 ≤ 2e-8）；
  新增的 dτ 与守恒耦合项均有"去掉则失败"的反向检验（斜率降到 1.00）。

### 移植中发现的缺陷（继承代码）

| # | 缺陷 | 处理 |
|---|---|---|
| P0-1 | 朴素热收支把入口导热项的符号写反（只打印、从未判定） | 显式命名 `QcondInlet` 并改正 |
| P0-2 | 梯度链内联 `H*(g./Hs)`，有被动区时会把热源块的灵敏度推给邻居 | 新增 `abFilterGrad` |
| P0-3 | `abSetupThermofluid` 默认 SUPG 开启 | 默认关闭并写入冻结配置 |
| P0-4 | `init_project` 横幅对已存在的文件写"待写" | 横幅只写真实状态 |
| P0-5 | 旧网格研究 rmin 固定在单元单位（四档是四个问题） | 改用物理半径 |

### 本轮自己犯并改正的错

- P1.4 第一版把滤波解与锐边无滑移解对比，混了 Brinkman 软度与滤波灰带，且非单调 —— 作废重做。
- 把网格档位改成 72×36，但 36 不能被 8 整除（热源块深 1/8）—— 由断言排除，改为 96/144/192。
- P2 第一版步长区间落在求解舍入地板上，把正确的梯度读成错的 —— 改区间并保留最小两步以显示地板。
- testFullChain 第一版断言"被动分量梯度为零" —— 该断言本身是错的，已改为可成立的三条。

## 2026-10-03 · 机制对照 M-A / M-B
- `skipRun` 新增 `opt.nnMix`（'A'：跳过步压降值取精确值；'B'：压降梯度取精确值），仅供诊断用。
- `n7_mechanism`：四个起点，内置"被替换量误差为 0"的核对，全部通过。
- 判定：压降值误差是闭环失效的主因，压降梯度是次要因素（见 `docs/preregistration.md` 15:28:16）。

## 2026-10-05 · W0 无网络伴随修正压降
- 新增 `src/experiments/n8_dwr.m`：在 D-on 的 1740 个跳过帧上，比较保持值、保持加修正、外推加修正三种压降预测。内置恒等式、数据集、生产链三项核对，全部通过。
- 判定为"否"：修正只把误差降低 2.2 倍，没有点达到 1e-3，预警也无效。物理信息路线按登记停止（见 `docs/preregistration.md`）。

## 2026-10-05 · 源项目改名
- 冻结的源项目 `thermofluid-forced-v1.1.0-claude` 按用户要求改名为 `thermofluid-forced-v1.1.0-noml`，内容不变：447 个文件与 `docs/MANIFEST_freeze_source_2026-09-20.sha256` 逐一核对通过。本项目各文档中的引用已同步更新；冻结项目内部文件与历史日志中的旧名保持原样。
