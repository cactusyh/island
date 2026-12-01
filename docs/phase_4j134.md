# J134　含氟酯缺项的分族拟合和留出结果

12 个 J131 未分配的完整图涉及三种扭转：酯 O–羰基 C–饱和 C–F、羰基 C–饱和 C–饱和 C–F，以及酯 O–饱和 C–饱和 C–F。在有限中性模型分子上，对种子 173 的训练扫描使用全分子原生 MM 相对能量拟合三个 V₃，依次为 +0.2799706、−0.5698272、+0.2434073 kcal/mol。通过第二次原生 LAMMPS 能量计算检验每个 Fourier 项的求和。参照为 B3LYP-D3BJ/def2-SVP；每条曲线独立平移至最低点。零振幅字段只用于计算残差。

完成 42 个 MMFF 约束准备几何的 QM 单点及 12 个约束 QM 优化。使用两个起始种子，保留不同官能团连接、独立取代物、原生 MM 重新松弛结果和全部参考坐标。

| 留出或控制 | 零振幅 → 拟合后的相对能量 RMSE（kcal/mol） |
|---|---|
| 乙基三氟乙酸酯，两个种子的 QM/MM 均松弛扫描 | 0.173 → 0.420 |
| 支化烷氧基六氟异丙酯，两种准备构象 | 1.033 → 1.491；0.506 → 0.903 |
| 线性 2,2,2-三氟乙基丙酸酯，准备构象 | 0.507 → 0.067；0.341 → 0.756 |
| 同一丙酸酯，两个种子的 QM/MM 均松弛扫描 | 0.630 → 0.113；0.468 → 0.048 |

对丙酸酯，两个准备构象的相邻 C(=O)–O–CH₂–CF₃ 转角分别约为 180° 和 −73° 至 −86°。松弛扫描各只有两个端点，无法决定中间角处的耦合。三扭转的通用拟合在支化与酰基侧的留出结果均有退步。

仅在临时试验库中，将第三个幅度限制到饱和酰基–O–CH₂–CF₃ 的氟位点，再用原 H 封端 DP4 输入实测。12 个目标中 PI429 完整分配，其他 11 个继续拒绝。线性酯为后续二维松弛扫描候选。J134 没有将这些系数接入用户配方，已发布研究配置的覆盖分子数维持 J133 水平。

复现需要 RDKit、Psi4、dftd3、EMC 及 LAMMPS，命令在仓库根目录运行。解开原始证据包后可从已有 QM 结果直接复算拟合：

    python scripts/fit_j134_esters.py work/sp work/fit
    python scripts/fit_j134_esters.py work/ind-relaxed work/hold --coefficients work/fit/fit.json
    python scripts/probe_j134_tfe.py work/target-replay
    python scripts/prepare_j134_esters.py work/new-starts
    python scripts/prepare_j134_esters.py work/new-holdout --linear-holdout

重新生成参考时，对准备脚本生成的 prepared.json 与 relaxed.json 分别使用 scripts/qm_torsion_scan.py 的 --manifest 和 --out 入口；dftd3 应在 PATH。

[逐扫描误差与收敛状态](evidence/phase_4j134/validation.json) · [54 个参考几何、原始 QM 输出及原生能量](evidence/phase_4j134/references.tar.gz) · [12 个完整图的实际诊断](evidence/phase_4j134/twelve.jsonl.gz)
