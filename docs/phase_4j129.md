# J129　芳基双三氟甲基桥的局部 OPLS 扭转项

J126 有 54 个固定输入报告芳基–饱和碳–饱和碳–氟的扭转缺项。检查 H 封端后 DP4 图发现，除了 Ar–C(Ar/H)(CF₃)₂，还包含线性 CF₂、CHF 和带三个芳环的环境。新增氟类型 `f1bridge` 只匹配前一种局部结构。原有 Lennard-Jones、键电荷增量、键伸缩、角弯曲及关联的其他扭转项沿用原参数。源类型 `f1` 仍用于其他环境。

在带一个苯环的中性模型上取六个刚性构象，用 B3LYP-D3BJ/def2-SVP 与完整原生 MM 的相对能量残差拟合一个三重 Fourier 项。按分子中所有等价项求和，得到 V₃ = −0.31621 kcal/mol。用导出的 LAMMPS 系数重新计算，相对能量 RMSE 从零振幅试验库的 0.899 降到 0.448 kcal/mol。零振幅库是拟合基线，未作为发布参数。原子重排的最大力偏差约 1.4×10⁻¹⁴ kcal/(mol·Å)，中心差分与力的偏差为 5.1×10⁻⁶ kcal/(mol·Å)。

| 冻结参数后的独立构象检验 | 点数 | 同几何相对能量 RMSE，kcal/mol |
|---|---:|---:|
| 双芳基桥，刚性旋转 | 4 | 37.062 |
| 同一双芳基分子，先做 MMFF 约束最小化再做 QM 单点 | 4 | 0.655 |
| 对甲基苯基取代物，同一约束准备协议 | 4 | 0.298 |

双芳基刚性扫描的 QM 与 MM 跨度为 20.63 和 80.38 kcal/mol。几何准备会显著改变结论。表中没有量子优化的扭转自由能或液相性质。PI970（含 N-烷基酰亚胺）和 PI543（含砜）各用两个 H 封端 DP2 链完成 150 fs LAMMPS 及恢复检查。适用证据限于所列结构和协议。

在仓库根目录可复算

```sh
python -m island.forcefields.emc_profiles opls-fluoro-bridge-v1 work/j129-field
python scripts/replay_j129_bridge.py work/j129-field work/j129-panel
python scripts/prepare_j129_conformers.py work/j129-prepared
python scripts/qm_torsion_scan.py --manifest work/j129-prepared/manifest.json --out work/j129-qm
python scripts/compare_j117_qm.py work/j129-qm work/j129-mm --profile opls-fluoro-bridge-v1
```

从证据包解出 `qm/` 和 `baseline/` 后，`python scripts/fit_j129_bridge.py qm baseline` 可重现拟合系数。[扫描、零振幅对照、MD 和完整面板](evidence/phase_4j129/)

完整配对面板的严格分配为 **688/982**，挑战集 **25/34**。相对 J126 的 640/982 和 25/34，48 个新增成功均在指定的 54 个含氟候选中，原有成功没有退步。含 F 的整条输入为 64/134。仍有 294 个固定输入失败。类型、扭转、增量、角和图诊断可能在同一输入共同出现。[全部结果与前后差异](evidence/phase_4j129/panel/summary.json)
