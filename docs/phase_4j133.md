# J133　对烷氧基单溴芳环的原生分配与卤键留出

配方可显式选择 OPLS profile `opls-para-bromo-aryl-ether-v1`。该研究配置继承 J131，只为一个独立苯环带一个 Br、一个对位烷氧基和至多一个额外饱和碳取代基的环境扩展分型。检查烷氧基的饱和碳配位需要 EMC 深度 7。Br 使用 J116 的原子中心模型。全部力常数、电荷增量和 LJ 参数继承父配置。

| 固定面板 | J131 首轮 | J133 首轮 |
|---|---:|---:|
| H 封端 DP4 | 688/982 | 696/982 |
| 独立挑战集 | 25/34 | 25/34 |

化学新增 7 条，PI198–PI204。PI1047 的 J131 首轮超时，先前复跑已成功。没有首轮成功变失败或在共同成功图中观测到类型计数变化。11 个结构对照的实际分配结果与预期全部一致，包括旧 PI136 模型、邻/间位、酚、酯、多溴、混卤、稠环及芳酮。DP2、DP4、与 PE 的嵌段和含芳基溴支链各完成两链周期盒及 100 步 NVT、100 步 NPT 和 100 步生产。

| 对溴苯甲醚与受体，Br···O = 3.4 Å | 角度 C–Br···O | SAPT0/jun-cc-pVDZ | 原子中心 OPLS |
|---|---:|---:|---:|
| 二甲醚 | 150° | −0.58 | +0.24 |
| 二甲醚 | 180° | −1.29 | +0.33 |
| 丙酮 | 150° | −0.15 | +0.75 |
| 丙酮 | 180° | −0.84 | +0.85 |

能量单位为 kcal/mol。这是固定孤立二聚体几何上的全分子相互作用。四点均给出相反的能量符号，两种受体的角度偏好也相反。独立烷基位置异构体三点刚性扫描的 QM/MM 相对能量 RMSE 为 4.70 kcal/mol。该配置可研究参数分配、拓扑导出和 MD 入口；使用它预测卤键方向、构象分布或凝聚相物性尚缺物理依据。

从仓库根目录复核。需配置 EMC、LAMMPS、支持 pbc 的 Packmol 和含 Psi4 的 Python 环境，且 dftd3 在 PATH。

    python -m island.workflows.recipe examples/validation/pi200_bromo_ether_j133.json work/pi200 --lammps "$ISLAND_ASSIGNMENT_LAMMPS" --packmol "$ISLAND_PACKMOL"
    python -m island.forcefields.emc_profiles opls-para-bromo-aryl-ether-v1 work/field
    python scripts/replay_j129_bridge.py work/field work/panel --workers 6
    python scripts/validate_j133_bromides.py work/field work/native
    python scripts/check_j133_contacts.py work/field work/contact COC 180

原始数据保留每例的完整上下文、输入与计数，以及原生导出、三点构象、SAPT 几何和输出。[逐图首轮结果](evidence/phase_4j133/results.jsonl.gz) · [前后对照与物理检验](evidence/phase_4j133/results.json) · [结构对照](evidence/phase_4j133/controls.json) · [原生证据](evidence/phase_4j133/native.tar.gz)
