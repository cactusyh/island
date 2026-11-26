# J114：有来源的脂肪腈 OPLS 覆盖扩展

本阶段分支为 `codex/j114-opls-source-expansion`，从 J113 的 `f5e836e` 建立。实现提交为 `c4ce22b`；调研报告及复现证据另行提交。本轮未推送 GitHub，也未修改旧的 J93 独立工作区或用户未跟踪文件。

新增显式 profile **`opls-polymer-v5`**，在 v4 基础上修复饱和脂肪腈的电荷及 α-C 的 Lennard–Jones 参数。详细文献、PolyJarvis 最新版本核对和后续路线见 [相关工作分析](opls_coverage_research_j114.md)。

## 实现及适用范围

固定原始来源是 EMC 分发的 `opls/2024/src/oplsaa.par`，SHA256 为 `dc9ac69f602f26b9454a1b05fe5bfd4dd8006dc6ff94c38f7a9fc2ec318f311d`。安装同时校验原生 `.top/.prm/.define`；`profile.json` 保存原始原子行和推导。

源 753–759 行规定腈 N/C 电荷为 −0.56/+0.46，α-C 根据氢数为 −0.08、−0.02、+0.04、+0.10，α-H 为 +0.06。旧增量只有在三个 α-H 补偿时近似守恒，推广到更长链或支化点会失败。新模型用以下守恒增量重建来源电荷：

```text
c2nr – n1      +0.56 / −0.56
c2nr – c4an    −0.10 / +0.10
c4an – h1cn    −0.06 / +0.06
```

新的腈碳类型 `c2nr` 具有与原生腈类相同的键合等价类；α-C 使用源对应的 `c4an`，σ=3.3 Å、ε=0.066 kcal/mol，而不是旧 `c4nn` 的 σ=3.5 Å。腈 C/N 和 α-H 的电荷、σ、ε 均逐原子与原始行核对。旧 v1–v4 profile 保持可选。

规则要求 α-C 的其他取代基为 H 或饱和碳。**没有新增键、角或扭转数值，也没有用零值填充缺项。** 苄基腈、芳香腈、共轭腈、α-杂原子取代和同碳双腈仍需专门模型。多腈链即使局域分型成功，也可能在相邻官能团接点缺项。

## 完整图覆盖

完整运行 **1,016/1,016** 项：固定 982 项及 34 个挑战输入。

| 面板 | J113 / v4 | J114 / v5 |
|---|---:|---:|
| 固定 DP4 聚合物输入 | 463/982 | **466/982** |
| 挑战输入 | 25/34 | **25/34** |

固定面板新增 **3** 项成功，未观察到原有成功项变为失败；成功项全部通过严格图检查。对全部成功状态/已成功类型计数变化运行当前代码、相同环境的 v4 对照，确认 **3 项 profile 增益、0 项 profile 回退**。新增 ID 为：

- **PI249**：PAN，`*C(C*)C#N`；
- **PI460**：带氰乙基侧链的丙烯酸酯，`*CC(*)C(=O)OCCC#N`；
- **PI483**：相应甲基丙烯酸酯，`*CC(*)(C)C(=O)OCCC#N`。

整体成功率从 **47.15% 到 47.45%**，提高约 0.31 个百分点。仍有 **516/982** 项失败。失败类别计数为：分型 388、扭转 78、电荷增量 47、角 11、图处理 9、构象 1、超时 1；类别可以重叠，不能相加。前一版的 3 项电荷平衡失败在本次修复后通过。

含 N 的整个输入成功数为 28/383，含 F 为 5/134，含 S 为 12/77，含 P 为 0/16。这些是重叠的全分子分组，不能解释为某元素的逐原子类型覆盖率。此结果表明改进真实但有限，尚未达到广泛任意聚合物的 OPLS 参数化目标。

计数仅针对这一固定的 DP4、氢封端、种子 2026 面板，不代表所有 pSMILES 的总体成功率。挑战集有单独输入定义，不能混为同一统计总体；所有失败仍在分母中。更换端基、序列、支点或聚合度，需要重新检查最终完整图。

## 数值与动力学证据

- J114 最终 **25 项测试通过**：4 种 α-C 原始电荷/LJ、5 个新增完整图及原子重排、6 个不支持环境负例、9 种旧化学环境的参数保持一致、1 项来源/键合项/入口限制检查。
- 另有 J107B/J111/J112/J113 的 **109 项回归通过**。它们与最初 16 项 J114 一起形成 `regression-125.log`；最终 25 项包含那 16 项，不能将 125 与 25 相加。两个成功测试集合合计 134 个不同测试。
- 加入的 9 项旧参数比较曾因导出文本中的 v4/v5 路径不同而失败；最终仅规范化这个准确路径字段，继续逐字比较其他参数内容。中间日志保留，没有改变参数值来通过测试。
- 丙腈、异丁腈、特戊腈和多腈 PAN 片段的原子排列不变性、有限差分力均通过。最大梯度误差 **1.286679×10⁻⁵ kcal/(mol·Å)**，最大置换力误差约 **1.07×10⁻¹⁴ kcal/(mol·Å)**。数值检查采用 Ewald 1e−10，关闭库仑查表。

以下均通过 schema 2 入口完成构建、PACKMOL 装箱、OPLS 分配、周期 LAMMPS MD 与相同输入续跑：

| 体系 | 构建定义 | 两分子总原子数 | NVT+NPT+生产总时长 |
|---|---|---:|---:|
| PAN | `*CC(C#N)*`，DP3 | 46 | 150 fs |
| α-甲基取代 PAN | `*CC(C)(C#N)*`，DP3 | 64 | 150 fs |
| PAN/PE 嵌段 | PAN₂–PE₂ | 56 | 150 fs |
| 含腈支链 | DP4 烃链，接枝 `*CCC#N` | 66 | 150 fs |

全部初始密度 0.3 g/cm³，氢封端，种子 173。结果保留 **`equilibrated="unmeasured"`**。这些低聚物、低初始密度和短时测试只用于确认流程与数值可执行，不能报告为 PAN 密度、Tg、模量已准确或网络已经平衡。本轮没有新增交联反应模型。

## 明确保留的限制

- `N#CCC#N` 的相邻腈环境仍缺角项；`N#Cc1ccccc1` 仍缺芳香腈扭转。没有将异腈的不同连接顺序当作芳香腈参数。
- `N#CCc1ccccc1` 苄基腈、`C=CC#N` 共轭腈、`OC(C)C#N` α-O 取代腈及 `N#CC(C#N)` 同碳双腈保持拒绝。
- DP3 的 α-甲基取代 PAN 在种子 173 下完成 MD，不意味着固定面板 PI250 的 DP4/种子 2026 构象问题被解决。
- 本轮没有放开全部含氟类型、酰亚胺或杂芳环，也没有混用 OPLS/2020、CM1A-LBCC 与原生库电荷。下一步应按模型家族扩展，具体顺序及验收条件见调研报告。

## 使用与复现

配方中显式选择：

```json
{"name": "opls", "profile": "opls-polymer-v5"}
```

可运行示例：`examples/recipes/j114_pan_opls.json`、`j114_pan_pe_block_opls.json`、`j114_nitrile_branch_opls.json`。新 profile 改变数值参数，需要重新分配并使用新输出目录，不能续跑旧 profile 检查点。

```bash
PYTHONPATH=src python -m island.workflows.recipe \
  examples/recipes/j114_pan_opls.json work/j114-pan \
  --lammps /path/to/lmp --packmol /path/to/packmol

PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  opls-polymer-v5 work/opls-v5
PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  pcff-polymer-v2 work/pcff-control
PYTHONPATH=.:src python scripts/benchmark_final_graphs.py \
  --pcff-field work/pcff-control --opls-field work/opls-v5 \
  --fields opls --graph-only --workers 6 --timeout 180 \
  --backend-timeout 30 --out work/j114-coverage
PYTHONPATH=.:src python scripts/validate_j114_controls.py \
  work/j114-coverage/results.jsonl.gz work/j114-controls
PYTHONPATH=.:src python scripts/validate_j114.py work/j114-native
PYTHONPATH=.:src python -m pytest tests/test_phase_4j114.py -q
python docs/evidence/phase_4j114/verify.py
```

原生验证需要 `ISLAND_ASSIGNMENT_LAMMPS`、`ISLAND_PACKMOL` 及固定 EMC 安装。覆盖/MD 使用 RDKit 2024.09.6，pytest 使用 2026.03.6；环境哈希、完整输入、逐项失败、原始来源、参数、轨迹及对照均见 [证据目录](evidence/phase_4j114/README.md)。
