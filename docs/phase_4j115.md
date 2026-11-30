# J115：按芳环取代环境扩展 OPLS 芳香氟

J114 已推送到 GitHub：[codex/j114-opls-source-expansion](https://github.com/cactusyh/island/tree/codex/j114-opls-source-expansion)，远端提交 `513f03860893141f00ed5defefc59dcbb507d288`。本阶段从该提交建立 `codex/j115-opls-fluorinated-groups`，新增显式 profile **`opls-polymer-v6`**。实现提交为 `b44cd1f`；报告与证据单独提交。

本次按 [J114 调研](opls_coverage_research_j114.md) 的建议，选择有明确原始模型的芳香氟，而没有将普通烷烃或单氟苯参数通配到所有含氟聚合物。

## 1. 实际新增能力

同一六元碳芳环上的氟数决定所用模型：

| 环环境 | 新 F 类型 | C–F 中 C/F 电荷 e | F 的 σ Å / ε kcal/mol | 原始原子行 |
|---|---|---|---|---|
| 单氟 | `f1a1` | +0.22 / −0.22 | 2.85 / 0.061 | 718/719 |
| 二氟，含邻/间/对位 | `f1a2` | +0.20 / −0.20 | 2.85 / 0.061 | 727/728 |
| 六氟 | `f1a6` | +0.13 / −0.13 | 2.85 / 0.061 | 720/721 |

C–F 中芳香 C 的 σ/ε 为 3.55 Å / 0.070 kcal/mol。其他环位只允许 H 或饱和碳取代。本轮把这组局域模型迁移到烷基取代的氟代苯和相应聚合物；这是来源明确的有限迁移，不是对每一种取代物重新完成量化或实验拟合。

电荷通过原生键增量生成，每个 C–F 对严格守恒；没有在分配后重新平均全分子电荷。每个环分别判断：同一分子里“一环单氟、一环二氟”不会被当作三氟苯，CF₃ 上的 F 也不会计入芳环直接连 F 的数量。原生芳基 CF₃ 的电荷与 LJ 保持不变。

### 完整环分型与规则深度

新规则明确展开六元环的两侧，覆盖其余五个碳位的取代环境。共生成 113 条 F 规则，以及一条芳香 C–F 的 C 规则，直接写入原生 EMC `.top`。没有改动图序列化、分配后电荷处理或缓存入口。

为了看到对位饱和碳的完整配位，`.prm` 中的 `FFDEPTH` 从 5 增到 6。这会影响原生分型搜索，因此全量面板和旧体系参数回归必须一起运行。旧 v1–v5 profile 不变。早期深度 5 候选能处理氟苯，却漏掉对位乙基取代物；该失败保留在探索证据中，正式结果来自深度 6 的最终 profile。

### 两条有来源的芳环扭转

原始 BOSS 条目 165 明确给出 `??-CA-CA-??`（in aromatic ring），V₂=7.25 kcal/mol。当前原生转换表已经包含多种实例，但缺少本阶段需要的：

- `F–CA–CA–F`，用于相邻氟取代；
- `F–CA–CA–CT`，用于相邻氟与烷基取代。

v6 只补这两个具体实例，没有增加全局通配回退。对应势能为 `0.5 × 7.25 × (1 − cos(2φ))`；EMC 导出的 `multi/harmonic` 系数为 `[7.25, 0, −7.25, 0, 0]`。测试核对多个扭转角的函数值，另用 LAMMPS 独立比较总扭转能，以检查系数、二分之一因子和相位。

原生键、角、自动角项、自动扭转项及 improper 节未改变。插入操作使用完整节结束行匹配，避免把 `TORSION` 与 `TORSION_AUTO` 的共同前缀误当成同一节；安装检查及回归均覆盖这一点。

## 2. 来源与可复现性

原始来源仍为固定 EMC 分发的 `opls/2024/src/oplsaa.par`，SHA256：

```text
dc9ac69f602f26b9454a1b05fe5bfd4dd8006dc6ff94c38f7a9fc2ec318f311d
```

安装同时校验原生 `.define/.prm/.top` 哈希，`profile.json` 保存 718–721、727–728 原子行、165 扭转行、继承的 v4/v5 来源、电荷推导和规则深度变化。目录名 `opls/2024` 不代表本阶段实现了文献中的 OPLS/2020；本次没有更换电荷方法或混入其他 OPLS 参数家族。

## 3. 完整图覆盖与旧版对照

完整运行 **1,016/1,016** 项，并对所有成功状态或已成功类型计数变化进行相同代码、环境下的 v5 对照。

| 面板 | J114 / v5 | J115 / v6 |
|---|---:|---:|
| 固定聚合物输入 | 466/982 | **472/982** |
| 挑战集 | 25/34 | **25/34** |
| 固定面板中含 F 的整个输入 | 5/134 | **11/134** |

同环境对照共 **6** 项，确认 **6 项 profile 增益、0 项 profile 回退**。新增成功输入：

- **PI112**：`*C(C*)c1c(cccc1)F`。
- **PI117**：`*C(C*)c1cc(ccc1)F`。
- **PI175**：`*C(C*)c1ccc(cc1)F`。
- **PI189**：`*C(C*)c1c(cc(cc1)F)C`。
- **PI196**：`*C(C*)c1c(ccc(c1)F)F`。
- **PI197**：`*C(C*)c1c(ccc(c1)C)F`。

固定面板成功率从 47.45% 到 **48.07%**，仍有 **510/982** 项失败。失败类别（可重叠）为：`{"atom_typing": 382, "graph": 9, "timeout": 1, "torsion": 78, "charge_increment": 47, "angle": 11, "geometry": 1}`。没有把失败移出分母。

按重复单元结构统计，含 F 输入中 **70** 项含酰亚胺片段，**20** 项含杂芳环原子，这两组本轮都未成功。这是重叠的结构共现统计，不能认定该片段是每一项的唯一失败原因，也不能预测修复后能救回相同数量的输入。直接芳香 C–F 的 9 项中本轮通过 6 项，另外 3 项为混卤或五氟芳环等范围外输入。更多含 F 输入的失败仍需要检查分子其他部位。


这里测的是固定完整图输入的参数分配，并非整个化学空间的覆盖率，也不是物性准确率。输入为 DP4、显式氢封端、种子 2026；挑战集单独计数。所有失败保留在分母里。含 F 分组按整个输入是否含 F 统计，不等于逐个 F 原子的成功分型比例。

## 4. 测试、数值与短程动力学

J107B/J111/J112/J113/J114/J115 联合回归：**179 passed**，其中 J115 为 **45 项**。此前 42 项及入口专项 4 项与最终运行重叠，不累加。静态检查和格式检查通过。

J115 测试包含全部 63 种非空 F/H 位点组合经对称去重后的 **12 种氟代苯结构**。其中单氟、三种二氟和六氟成功，三至五氟结构保持失败；另测烷基取代位置、分子内不同环、电荷/LJ 原始行、原子重排，以及 11 种旧化学模型的类型、电荷和导出参数保持一致。

pSMILES 入口、预构建图入口分别以 H/甲基端基验证同一芳香氟模型；原生 EMC repeat 入口也检查了氟类型、电荷和全分子电中性。repeat 入口有自己的历史端基语义，测试不把不同端基的分子当作同一结构比较。

5 个模型通过原子重排和有限差分力检查：单氟苯、邻二氟苯、六氟苯、邻乙基氟苯，以及含单氟/二氟两个独立芳环的分子。最大有限差分误差 **1.924×10⁻⁶ kcal/(mol·Å)**。前三个模型另将畸变构象中的全部芳环扭转能直接按原始 BOSS 公式求和，与 LAMMPS `edihed` 比较，最大误差 **4.13×10⁻¹⁴ kcal/mol**。数值检查采用 Ewald 1e−10、关闭库仑查表；这只是数值一致性，不是独立量化能量准确性。

四种 schema 2 配方均完成建链、OPLS 分配、PACKMOL 周期装箱、LAMMPS NVT/NPT/生产段和相同输入续跑：

| 体系 | 构建定义 | 两分子总原子数 |
|---|---|---:|
| 对氟苯乙烯低聚物 | DP3 | 100 |
| 二氟苯乙烯低聚物 | DP3 | 100 |
| 含氟苯乙烯/PE 嵌段 | A₂–B₂ | 92 |
| 含氟芳基支链 | DP4 烃链接枝 | 84 |


全部是两分子、初始密度 0.3 g/cm³、氢封端、种子 173 的短程流程验证，每个体系共 150 fs。结果保留 **`equilibrated="unmeasured"`**，没有据此报告实验密度、Tg 或模量的准确性。本轮没有新增交联反应模板。

## 5. 仍不支持什么，后续优先做什么

- 三至五个芳香 F 不能由单/双/六氟模型插值得到；稠环、含 N 等杂芳环、同环混卤，以及其他不在上述取代范围内的环境没有放开。
- 芳环直接 C–F 与 CF₃、全氟烷烃、PVDF、含氟醚不是同一参数模型。本次没有宣称补全 PTFE/PVDF。
- 即使局域芳香 F 被识别，分子其他官能团及其接点仍可能缺参数；完整图必须全部通过才能进入模拟。
- 含氟端基、更多芳香卤素及含氟醚应继续按独立模型扩充。更大范围的含氮缺口仍需酰亚胺、脲、芳香酰胺和杂芳环的完整电荷、LJ、improper 与连接扭转来源。
- 进入材料性质验证前，需要更长链和更大体系、多种初始构象、独立重复，以及熔体平衡和参考物性比较。参数分配覆盖与科学准确性分别推进。

## 6. 使用与复现

配方显式选择：

```json
{"name": "opls", "profile": "opls-polymer-v6"}
```

示例为 `examples/recipes/j115_*_opls.json`。应使用新的运行目录；v6 的类型、电荷、扭转和规则深度发生变化，不能续跑旧 profile 的检查点。

```bash
PYTHONPATH=src python -m island.workflows.recipe \
  examples/recipes/j115_para_fluorostyrene_opls.json work/j115-fluorostyrene \
  --lammps /path/to/lmp --packmol /path/to/packmol

PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  opls-polymer-v6 work/opls-v6
PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  pcff-polymer-v2 work/pcff-control
PYTHONPATH=.:src python scripts/benchmark_final_graphs.py \
  --pcff-field work/pcff-control --opls-field work/opls-v6 \
  --fields opls --graph-only --workers 6 --timeout 180 \
  --backend-timeout 30 --out work/j115-coverage
PYTHONPATH=.:src python scripts/validate_j115_controls.py \
  work/j115-coverage/results.jsonl.gz work/j115-controls
PYTHONPATH=.:src python scripts/validate_j115.py work/j115-native
PYTHONPATH=.:src python -m pytest tests/test_phase_4j115.py -q
python docs/evidence/phase_4j115/verify.py
```

原生验证需要设置 `ISLAND_ASSIGNMENT_LAMMPS`、`ISLAND_PACKMOL`，并具备固定 EMC 安装。覆盖与 MD 使用 RDKit 2024.09.6，pytest 使用 2026.03.6。逐项结果、失败、源文件哈希、数值参数和轨迹见 [证据目录](evidence/phase_4j115/README.md)。
