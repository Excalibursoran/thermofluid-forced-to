# 强制对流散热拓扑优化：精确伴随有限元与机器学习加速全成本评估

> 本页为 [README.md](README.md) 的中文导读。仓库包含论文提交基线标签 `v1.8.0-dev-backoff` 与审查补丁 `v1.8.1-dev-review`（`main` 最新状态，**不改变任何已存论文结果数值**）。

---

## 核心定位与结论

本项目针对二维常物性强制对流冷却（Stokes–Brinkman 流动 + 守恒型对流扩散传热 + MMA 优化）开展**全成本控制实验**，系统评估三类机器学习加速路线在计入**数据生成与训练成本**后是否真正划算。核心结论为一项**机制性负结果（Mechanistic Negative Result）**：

- **物理基线**：用 MATLAB 实现流动与传热耦合的有限元程序，在以 **2 倍直通道压降为上限约束** 条件下，四个起点全部收敛（174–375 次真实求解）；清晰化复算目标温升比直通道低 **28.3%**、比最佳手绘通道低 **12.5%**（ANSYS Fluent 复核分别为 -28.50% 与 -12.66%）。
- **循环内代理与回退策略（实验 N / B / B′）**：六种廉价跳步代理 `0/4` 收敛；即使引入压降约束回退（实验 B：`0/48`；实验 B′：`0/12` vs 全阶对照 `12/12`），仍因“过时压降值导致 MMA 交叉定价买下约束违反”而无法收口。
- **循环外跨条件布局预测（R3）**：在 64 训练 + 16 测试 + 15 切片（共 95 工况）下，中位求解次数从从头优化的 **223 次** 降至非 ML 数据库的 **52.5 次**、8 折 CNN 热启动的 **44 次**（误差 0.078%）；但计入训练开销后，CNN 需 **2,300–22,000** 次新工况才相对数据库回本：

$$N^{*} = \frac{C_{\text{data}} + C_{\text{train}}}{\bar{C}_{\text{base}} - \bar{C}_{\text{ML}}}$$

---

## 一仓三入口（按模块浏览）

| 模块 | 核心内容 | 入口目录 |
|---|---|---|
| **1. 物理场、NS 扩展与精确伴随** | Stokes–Brinkman + 对流扩散离散伴随、NS–Brinkman 牛顿/弦求解器（验证至 $Re_D=15.7$）、自写 MMA 优化器 | [`src/physics/README.md`](src/physics/README.md) · [`src/ns/`](src/ns) · [`src/opt/`](src/opt) |
| **2. 机器学习代理与跨条件预测** | 条件 U-Net、InitCNN 初值网络、POD+GP vs 8 折 U-Net、MATLAB `pyenv` PyTorch CPU 桥接 | [`ml/README.md`](ml/README.md) · [`src/r3/`](src/r3) |
| **3. 全成本审计与测试基准** | 跳步调度器、KKT 残差监控、配对墙钟协议、14 项自动化验证测试与预先登记日志 | [`src/loop/README.md`](src/loop/README.md) · [`src/tests/runAllTests.m`](src/tests/runAllTests.m) · [`docs/`](docs) |

---

## 系统架构与全成本评估流程

```mermaid
flowchart LR
    subgraph P1["1. 物理求解与优化主循环 (src/physics · src/opt · src/loop)"]
        D["设计变量场 ρ（滤波 + 投影）"] --> E{"全阶求解或跳过步?"}
        E -- "fullOrderRun / 真实求解步" --> FEM["evalDesign.m\nStokes-Brinkman + 对流扩散 FEM\n精确离散伴随灵敏度"]
        FEM --> MMA["mmaStep.m\nSvanberg MMA 迭代更新"]
    end

    subgraph P2["2. 机器学习代理与布局热启动 (ml/ · src/r3)"]
        E -- "skipRun（跳步代理）" --> INLOOP["evalPredicted.m + bridge.py\n条件 U-Net via pyenv CPU"]
        INLOOP -->|"压降约束预测过时\n（0.5–1.8% vs 0.1% 容差）\nMMA 买下体积约束违反"| MMA
        R3["循环外跨条件预测 R3\nPOD+GP / 64 样本库 vs 8 折 U-Net"] -->|"热启动初值 ρ₀\n（223 降至 52.5 vs 44 次）"| D
    end

    subgraph P3["3. 全成本审计与独立验证 (src/loop · src/tests · docs/)"]
        MMA --> CRISP["crispReanalysis.m + Fluent 复核\n较直通道 -28.3%，较手绘 -12.5%"]
        INLOOP -. "N / B / B' 协议：\n0/4、0/48、0/12 收敛" .-> AUDIT
        R3 --> AUDIT["全成本盈亏平衡 N*\n循环内：无法回本\nR3 CNN vs 64 样本库：需 2,300–22,000 次"]
        CRISP --> AUDIT
        AUDIT --> VER["docs/preregistration.md\n14 项 runAllTests（R2024b）"]
    end
```

### 核心验证结果图

![流道温度场与 Fluent 对照](docs/figures/thermofluid_channels.png)

![跨条件布局预测学习曲线与全成本盈亏平衡](docs/figures/thermofluid_learning_cost.png)

---

## 运行与验证

在 **MATLAB R2024b Update 9**（含 Statistics and Machine Learning Toolbox）及 **Python 3.11**（`torch 2.12.0+cpu`）下运行：

```matlab
init_project;
runAllTests;   % v1.8.1 共 14 项测试，约 1 分钟（v1.8.0 为 13 项）
```

- 包含：冻结快照逐位回归（`testPortRegression`）、Stokes 与全链二阶泰勒梯度检验（`testFullChain`）、双热算子逐位一致性检验（`testThermalConsistency`）、MMA 定价、预测器因果性、NS 雅可比检验、PyTorch 桥接一致性及 R3 样本检验。
- 完整数据说明、预先登记规则与 SHA-256 清单见英文主文档 [README.md](README.md) 与 [CHANGELOG.md](CHANGELOG.md)。

---

## AI 协作说明

作者主导整体问题定义、数值实现、预先登记实验设计与结果分析；使用 **Claude（Anthropic）** 进行**代码审核、测试检查、方法验证**、文档结构梳理，以及将正文指标与已存结果文件和 CrossRef DOI 逐一核对。基础热流体与热弹性模型的早期原型参考了 OpenAI Codex 生成的起始代码并经后续验证与扩展；卷积网络结构沿用作者前期论文工作，MMA 优化方法按 Svanberg (1987) 自行实现。
