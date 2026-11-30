# J122：有来源的中性吡啶模型与明确的取代边界

分支 `codex/j122-opls-pyridine-source-model`，从 J121 分支继续开发；实现提交 `2794a1a`。新增显式选择的 `opls-polymer-v9`，继承 v8 并增加**未取代、中性、非稠合的吡啶分子**。这可用于含吡啶溶剂的有限分子/聚合物混合体系；它没有解决聚乙烯基吡啶或其他共价连接的吡啶聚合物。

七个新类型保留固定 BOSS `oplsaa.par` 520–526 号位点模型：N −0.678；邻/间/对位 C 分别 +0.473/−0.447/+0.227；对应 H 分别 +0.012/+0.155/+0.065。LJ 按原始行迁移，成键项通过原生 CA/NC/HA（EMC c3a/n2a6/h1a）别名解析，没有增加猜测的键角或扭转系数。这是原表的 CHELPG/6-31G* 位点电荷模型，不是本轮重新计算的 CM1A。

所有新增分型规则检查整个六元环以及每个 C 上的 H，明确排除烷基/芳基取代、稠合、多 N 环、N-氧化物和吡啶鎓。安装清单记录来源、推导和限制。v9 仍须显式选择；J119 的片段后端继续限制为已有 v6–v8，不借新模型自动扩大其资格范围。

为什么没有放行烷基吡啶：隔离试点中，原始 670/671 行可以提供部分取代碳的原子模型，2-乙基吡啶也有特定的 CT–CT–CA–NC 扭转行，但实际完整分配仍缺少 HC–CT–CA–NC 扭转。现有参数表中的 HC–CT–CA–CA 不能被默认为同一项。本阶段把试点记录为负面证据，没有把缺项填零，也没有将试点类型注册为正式模型。

数值与流程验证已经完成：

| 检查 | 结果 |
|---|---|
| 原始电荷/LJ、按与 N 的图距离独立识别位点、原子重排 | 通过 |
| 取代、稠合、离子负例与旧模型系数回归 | 通过；专项共 19 项测试 |
| 原始 165 号 CA–CA 与 NC–CA 环扭转函数，20 个扭转逐项独立求和 | 与 LAMMPS 能量误差约 2.49×10⁻¹⁴ kcal/mol |
| 重排能量分量/力 | 最大误差 0 / 1.78×10⁻¹⁵ kcal/mol/Å |
| 力与能量有限差分 | 最大误差 4.78×10⁻⁵ kcal/mol/Å |
| 4 个吡啶 + 2 条 PE DP3 低聚物 | 300 步、0.5 fs 步长，共 150 fs；短程流程和续跑一致性通过 |

J121 的同一 43 项探针由 **15/43 → 16/43**，唯一改变是未取代吡啶。其余失败保留。这不是代表聚合物空间的随机样本，不能将 16/43 作为总体覆盖率。

新的完整面板实际运行了 1016 项：固定图 **473/982**、挑战图 **25/34**，与 J117 的逐项成功状态及已成功案例的类型计数均相同。没有新增固定面板成功项，也没有发现回归。主运行后端超时为 15 秒，历史 J117 为 30 秒；因此不能把二者称为完全相同的运行条件。比较器对改变的案例预设同代码、同 30 秒超时的 v8/v9 对照，本轮改变案例数为零，未触发这些额外重跑。

上述检查验证来源转换、数值导出和短程执行，没有建立液体密度、汽化焓、聚合物构象或材料性质准确性。新增 profile 继续记录 `physical_validation: not_established`。本阶段没有执行新的 QM 拟合或真实 BOSS 参数化。

复现示例（需可用的 EMC、LAMMPS、PACKMOL；测试需 pytest）：

```bash
PYTHONPATH=.:src python -m island.forcefields.emc_profiles opls-polymer-v9 work/opls-v9
PYTHONPATH=.:src python -m pytest -q tests/test_phase_4j122.py
PYTHONPATH=.:src python scripts/validate_j122.py work/j122-native
PYTHONPATH=.:src python scripts/audit_opls_chemical_gaps.py probe \
  examples/validation/opls_chemical_environments_j121.json work/opls-v9 work/j122-probes
```

原生混合体系输入为 [pyridine_pe_smoke_j122.json](../examples/validation/pyridine_pe_smoke_j122.json)。完整证据与复现说明位于 [阶段归档](evidence/phase_4j122/README.md)。
