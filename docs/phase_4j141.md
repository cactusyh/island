# J141　从乙烯基 PSMILES 到 PCFF 周期硅氧烷网络

公开配方用 `*O[Si](C)(C)*` 拼接两次，显式指定乙烯基端基，得到六条双乙烯基三硅氧烷。另加入四个三官能度 Si–H 交联剂。模板按反马氏加成生成 Si–CH₂–CH₂–Si 桥，并把原 Si–H 上的氢转移至内侧碳。配方按完整前体图匹配参考库，当前核验范围为这对前体的局部环境。几何接触规则控制建模事件，实际催化反应速率和区域选择性需要独立数据。

`pcff-vinyl-siloxane-v1` 继承 J139。在硅连两个甲基、一个氧和一个末端乙烯基时使用独立的硅类型，保留原 Si 价键等价关系及 LJ 自项。HF/6-31G* 的两个训练构象给出 −0.135242 e 的烯碳方向电荷增量。两个独立片段的 ESP RMSE 从 0.00449、0.00476 降到 0.00254、0.00264 Eh/e。四个导出模型的电荷差误差至多 0.000042 e。一个零增量对照和实际非零场用相同原子顺序核对，另做原子重排及力的中心差分。[拟合](evidence/phase_4j141/fit.json) · [量化数据](evidence/phase_4j141/esp.tar.gz) · [数值检查](evidence/phase_4j141/numerical.json)

J138 固定的 22 个含硅图和一个无硅对照均通过完整分配、原生力与 25 fs NVT。J139 的两个缺项是乙烯基二硅氧烷及乙烯基 PDMS。该面板已用于选择扩展目标。三个网络参考图在松弛、扰动和原子重排构型上做了九次整分子 EMC 与局部库的力和分项能量比较。[面板](evidence/phase_4j141/panel.json.gz) · [力与能量](evidence/phase_4j141/stencil-parity.json)

300 K 公开配方的目标转化率为 90%。602 个原子共形成 11 条桥，消耗两侧各 12 个官能团中的 11 个。最大连通组有 471 个原子，沿两个独立周期方向贯通；其余 131 个原子的组沿一个方向贯通。转化后完成 150 fs 的 NVT、NPT 及生产段。相同坐标平移并折回周期盒后，选择的反应位点相同，原生力最大偏差为 1.38 × 10⁻¹⁰ kcal mol⁻¹ Å⁻¹。附加的两次尝试将目标设为 100%，在 11/12 后因缺少合格接触终止。力场适用性、交联度和凝胶形态分别记录。[公开配方](../examples/validation/silicone_hydrosilylation_pcff.json) · [终点图](evidence/phase_4j141/network.json) · [周期检验](evidence/phase_4j141/periodic.json) · [事件、拓扑和热力学记录](evidence/phase_4j141/native.tar.gz)

复现时配置 RDKit、EMC、PACKMOL、LAMMPS 及 `PYTHONPATH=.:src`，拟合另需 Psi4。

```sh
python -m island.workflows.recipe examples/validation/silicone_hydrosilylation_pcff.json work/cure --lammps "$ISLAND_ASSIGNMENT_LAMMPS" --packmol "$ISLAND_PACKMOL"
python scripts/check_j141_network.py work/cure
python -m island.epoxy verify work/parity --library work/cure/reaction-library/compiled --lammps "$ISLAND_ASSIGNMENT_LAMMPS"
python -m island.epoxy verify-periodic work/periodic --cure work/cure/cure --library work/cure/reaction-library/compiled --lammps "$ISLAND_ASSIGNMENT_LAMMPS"
python scripts/fit_j139_silyl_ether.py work/vinyl-esp --vinyl
python scripts/check_j139_silicon.py --vinyl work/cure/field/installed work/vinyl-esp/zero work/charges
python scripts/benchmark_silicon.py work/panel pcff --field-dir work/cure/field/installed
```
