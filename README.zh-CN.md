# 强制对流散热拓扑优化：精确伴随与机器学习全成本评估

> [English README](README.md) · 基线标签 `v1.8.0-dev-backoff` · 审查补丁 `v1.8.1-dev-review`（新增测试，已存数值不变）

## 核心结论

在二维常物性 Stokes–Brinkman + 对流传热耦合拓扑优化（密度滤波 MMA、体积与 2 倍直通道压降约束）下，计入数据生成 $C_{\text{data}}$ 与训练开销 $C_{\text{train}}$ 后，盈亏平衡条件为：

$$N^{*} = \frac{C_{\text{data}} + C_{\text{train}}}{\bar{C}_{\text{base}} - \bar{C}_{\text{ML}}}$$

- **物理基线**：4 起点全收口（174–375 次求解），清晰化复算温升较直通道 **-28.3%**、较最佳手绘通道 **-12.5%**（Fluent 复核 -28.50% / -12.66%）。
- **循环内代理（N / B / B′）**：六种跳步代理 `0/4` 收敛；压降裕度回退（B `0/48`、B′ `0/12` vs 对照 `12/12`）因过时压降值诱导 MMA 交叉定价买下约束违反，单次运行即无净收益。
- **循环外预测（R3，95 工况）**：中位求解数从 **223 次** 降至非 ML 数据库 **52.5 次**、8 折 CNN **44 次**（差距 0.078%）；计入训练成本后相对数据库需 **2,300–22,000 次** 新工况回本。

## 一仓三入口与系统流程

| 模块 | 核心内容 | 入口 |
|---|---|---|
| **1. 物理求解与伴随** | MATLAB FEM、精确离散伴随、NS 扩展（验证至 $Re_D=15.7$）、自写 MMA | [`src/physics/README.md`](src/physics/README.md) · [`src/ns/`](src/ns) |
| **2. ML 代理与预测** | 条件 U-Net、InitCNN、POD+GP vs 8 折 U-Net、`pyenv` PyTorch CPU 桥接 | [`ml/README.md`](ml/README.md) · [`src/r3/`](src/r3) |
| **3. 成本审计与测试** | 跳步调度、KKT 监控、配对墙钟、14 项测试与预登记日志 | [`src/loop/README.md`](src/loop/README.md) · [`docs/`](docs) |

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

<table>
  <tr>
    <td width="50%" align="center" valign="top">
      <img src="docs/figures/thermofluid_channels.png" width="100%" alt="流道温度场与 Fluent 对照" /><br/>
      <sub><b>图 1：</b>流道拓扑构型、温升场与 ANSYS Fluent 共轭传热复核对照。</sub>
    </td>
    <td width="50%" align="center" valign="top">
      <img src="docs/figures/thermofluid_learning_cost.png" width="100%" alt="跨条件布局预测学习曲线与全成本盈亏平衡" /><br/>
      <sub><b>图 2：</b>R3 热启动学习曲线与全成本盈亏平衡次数 <code>N*</code>。</sub>
    </td>
  </tr>
</table>

## 运行与验证

环境：**MATLAB R2024b Update 9**（Statistics & Machine Learning Toolbox）+ **Python 3.11**（`torch 2.12.0+cpu`）：

```matlab
init_project;
runAllTests;   % v1.8.1 共 14 项全套验证（约 1 分钟），含泰勒梯度、双热算子一致、PyTorch 桥接等
```

数据范围、代码风格清单、文献溯源与 AI 协作说明见 [英文主 README](README.md) 及 [CHANGELOG.md](CHANGELOG.md)。
