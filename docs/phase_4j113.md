# J113：继续扩展 OPLS，保留有来源的参数边界

本阶段从 J112 整合版本建立 `codex/j113-opls-coverage`。J111 已单独推送到 GitHub，分支为 `codex/j111-forcefield-coverage`，提交 `542a4aa`。

新增显式 profile `opls-polymer-v4`。参数实现绑定 `353d8fe`，最终数值及周期模拟验证绑定 `92fdf69`。本阶段扩充了可执行化学环境，但仍未实现任意聚合物的 OPLS 参数分配，也没有证明与其他项目全面等价。

## 实现与原始来源

- **硝基**：补充 C–NO₂ 的识别、电荷增量及专用 `h1no` 类型。芳香硝基 N/O 电荷为 +0.65/−0.37，脂肪硝基 N/O 为 +0.54/−0.37；α-C 根据氢数重现源中 762、764–766 类型的电荷。α-H 使用源中 763 的 σ=2.5 Å、ε=0.015 kcal/mol，不能替换成普通烷烃氢的 ε=0.030。
- **N-芳基三级酰胺**：由原始 987/988 类型重建 N-甲基-N-苯基乙酰胺的 N=−0.025、芳环 ipso-C=−0.045 电荷。限制胺 α-C/H 规则，避免覆盖酰胺。维持当前原生酰胺参数家族，不混入另一套 1035–1045 三级酰胺模型。
- **分型扩展**：补充部分 5–8 元环醚和双键碳上的双碳取代环境；解除部分芳香含硫规则中无关的邻位氢限制。
- **错误匹配收紧**：第二个酰基不能被当作 N 上的普通烷基。`CC(=O)N(C)C(C)=O` 在旧 profile 可错误地使用普通酰胺电荷，新 profile 拒绝；没有因此声称支持三级酰亚胺。芳基磺酸盐的邻位碳规则也不再匹配普通硫醚和中性芳基砜。二苯基砜、茴香硫醚的旧分配虽然成功，但分别有 8、4 个原子的类型或电荷与来源 residue 不一致；v4 均为 0 个不一致。
- **入口修复**：J111/J112 合并后覆盖脚本重复注册 `--fields`，导致 CLI 启动失败。删除重复注册并增加命令行回归；这不否定合并前已经归档的 J111 验证。

原始来源为已安装 EMC 分发中的 `opls/2024/src/oplsaa.par`，SHA256：

```text
dc9ac69f602f26b9454a1b05fe5bfd4dd8006dc6ff94c38f7a9fc2ec318f311d
```

安装时同时校验原始 `.par` 与原生 `.define/.prm/.top`。`profile.json` 保留相关原始原子行、哈希及电荷推导。这里是对源原子电荷的重建及有限化学环境迁移，不是新做的量化拟合或实验验证。

**与 J111 不同，本次 `.prm` 增加了电荷增量和 α-H 参数。** 原生键、角、扭转、improper、混合及 1–4 约定保持不变，缺失键合项仍然报错。旧 profile 保持可选。

## 完整图覆盖及对照

本轮完成 **1,016/1,016** 项：固定 982 个 DP4、氢封端输入及 34 个挑战输入，只测试完整图入口。

| 面板 | J111 / v3 | J113 / v4 |
|---|---:|---:|
| 固定聚合物输入 | 449/982 | **463/982** |
| 挑战输入 | 25/34 | **25/34** |

全部成功项通过严格图检查。固定面板新增 **14** 个成功案例，未观察到原有成功项转为失败。针对全部覆盖状态或原子类型计数变化，另做 **23** 个当前代码、相同 RDKit 2024.09.6 环境下的 v3 对照，确认 **14 项 profile 增益、0 项观测到的 profile 回退**。

新增成功 ID：PI369、PI392、PI394、PI395、PI396、PI517、PI518、PI522、PI68、PI69、PI77、PI81、PI881、PI882。另有 **9** 个原已成功输入改变类型计数：7 个固定输入及 polysulfone-H / polysulfone-methyl。它们的当前 v3 类型计数与 J111 一致，v4 将误用的芳基磺酸盐邻位 `c3aso` 改为中性芳基砜来源采用的 `c3a`；这些不是新增成功案例，也不能当成数值参数完全不变。

仍有 **519/982** 固定输入未成功。失败记录包括分型 388、扭转 78、电荷增量 47、键角 11、电荷平衡 3、图处理 9、构象 1、超时 1；类别可能重叠，不能相加。含 N 的整个输入成功数为 25/383、含 F 为 5/134、含 S 为 12/77、含 P 为 0/16；这些是重叠的全分子分组，不是逐元素分型率。

这次没有只报告新增正例，也没有把参数分配成功当作 MD 成功。整体覆盖约 47.1%，改善仍有限。

## 数值、来源和动力学检查

- J107B/J111/J112/J113 联合回归：**109 passed**。其中 J113 共 51 项；早期的 49 项是其子集，不应累加。
- J113 对 28 个原生来源小分子逐原子核对类型和电荷；另外核对新增硝基及 N-芳基酰胺原始原子行的电荷与硝基 α-H 导出的 LJ 参数。
- 6 个数值模型通过原子置换和有限差分检查，最大力梯度误差 **8.124×10⁻⁵ kcal/(mol·Å)**。模型包括异丙基硝基、乙基硝基苯、N-芳基酰胺、取代环醚、取代芳基砜和支化烯烃。数值检查使用 Ewald 1e−10、关闭库仑查表；生产 MD 默认设置未变。
- 为纯烃补充有限差分验证位置选择：无杂原子时使用第一个重原子。

以下使用 schema 2 输入，PACKMOL 装箱和 LAMMPS 周期动力学均完成，续跑结果完全一致：

| 体系 | 原子数 | NVT+NPT+生产总时长 |
|---|---:|---:|
| 支化烯烃重复单元低聚物 | 82 | 150 fs |
| 含硝基苯乙烯低聚物 | 112 | 150 fs |
| N-芳基三级酰胺侧链低聚物 | 160 | 150 fs |
| 环醚侧链低聚物 | 124 | 150 fs |
| 芳基砜侧链低聚物 | 214 | 150 fs |

全部为 DP3、两条链、初始密度 0.3 g/cm³ 的短程流程验证。结果保留 `equilibrated="unmeasured"`，不能用于宣称密度、Tg、模量准确或熔体已平衡。

## 保留的失败与边界

初次扩大验证分子的尝试中，`CCC(C)[N+](=O)[O-]` 及硝基烷基主链低聚物缺少 `c4:c4:c4:n3o2` 扭转；带终端醇的支化烯烃缺少 `c3=:c4:c4:o2h`；带甲基取代的联苯连接芳基砜主链缺角和扭转。这些日志均保留在探索归档中。后续选择的正例是不同的、范围内的结构，不能据此宣称上述失败已修复。

硝酸酯不能当作硝基烷烃；部分芳香酰胺仍缺 `CA-C-N-CT` 扭转。三级酰亚胺、部分含氟/磷环境、杂芳环、较长脂肪硝基侧链和更多混合官能团接点仍需独立来源及验证。通过分型或短时 MD 不是对完整化学族的覆盖证明。

## 使用及复现

```json
{"name": "opls", "profile": "opls-polymer-v4"}
```

```bash
PYTHONPATH=src python -m island.workflows.recipe \
  examples/recipes/j113_nitrostyrene_opls.json work/j113-nitrostyrene \
  --lammps /path/to/lmp --packmol /path/to/packmol

PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  opls-polymer-v4 work/opls-v4
PYTHONPATH=.:src python -m island.forcefields.emc_profiles \
  pcff-polymer-v2 work/pcff-control
PYTHONPATH=.:src python scripts/benchmark_final_graphs.py \
  --pcff-field work/pcff-control --opls-field work/opls-v4 \
  --fields opls --graph-only --workers 6 --timeout 180 \
  --backend-timeout 30 --out work/j113-coverage
PYTHONPATH=.:src python scripts/validate_j113_controls.py \
  work/j113-coverage/results.jsonl.gz work/j113-controls
PYTHONPATH=.:src python scripts/validate_j113.py work/j113-native
PYTHONPATH=.:src python -m pytest tests/test_phase_4j113.py -q
```

原生验证需要设置 `ISLAND_ASSIGNMENT_LAMMPS`、`ISLAND_PACKMOL`。覆盖和原生 MD 使用 RDKit 2024.09.6；pytest 使用 2026.03.6。逐案例结果、失败诊断、参数、轨迹、对照、环境和文件哈希见 `docs/evidence/phase_4j113/`。
