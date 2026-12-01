# J130　五元环芳醚

J126 的完整诊断中有 20 个固定面板输入报告 `increment pair {c4, o2e}` 缺项（包括同时报告其他缺项的输入）。逐个按原端基和 DP4 重算，只有 PI873（`*C1Oc2ccccc2C1*`）在这个定向集合中新增成功，其余 19 条仍保留失败。该官能团修复采用源库 ANIS 的芳醚和 BNME 的饱和醚环境，在五元环上分配原有 `c3a` 和 `c4oe`。与 J129 相比，数值参数文件的 SHA-256 完全相同。

母体和一对手性甲基取代物的醚氧电荷为 −0.285 e，毗邻氧的 CH₂ 和 CH 分别为 +0.140 和 +0.170 e。PI873 的 H 封端 DP4 有四个对应碳。DP2 双链完成原生 LAMMPS 最小化、NVT、NPT、生产段及断点复查，总积分时间 150 fs。原子重编号与数值梯度对照保存在证据中。

以固定参数预测 2-乙基衍生物的四个刚性构象，在相同坐标上比较 B3LYP-D3BJ/def2-SVP 和原生 LAMMPS。QM 与 MM 的采样能量跨度分别为 8.61、18.23 kcal/mol，相对能量 RMSE 为 **6.55 kcal/mol**。这项偏差限制其用于预测取代物构象比例。尚未得到该环系的多维势能面或凝聚相物性基准。

```sh
python -m island.forcefields.emc_profiles opls-cyclic-aryl-ether-v1 work/j130-field
python scripts/replay_j130_ethers.py work/j130-field work/j130-residual.jsonl.gz
python scripts/qm_torsion_scan.py --manifest docs/evidence/phase_4j130/reference.json --out work/j130-qm
python scripts/compare_j117_qm.py work/j130-qm work/j130-mm --profile opls-cyclic-aryl-ether-v1
```

[逐条缺项、数值验证、QM 与 MD 记录](evidence/phase_4j130/) · [可运行配方](../examples/validation/pi873_ether_j130.json)
