J159 · GAFF2 拓扑索引验收，2026-12-07

实际执行代码为 `c24dd1671158268800dbd2a7820fbf7342f1f7b1`。两组试验均在完成后核对源码；规模试验另核对 PACKMOL/LAMMPS 二进制与原始 packing、assignment、field 检查点。当前使用 RDKit 2026.03.6、RadonPy 0.2.11、GAFF2/Gasteiger。

固定图面板在同一进程内给原生和索引实现相同的显式氢图，使用 H 封端 DP4 的固定 982 图及原 34 个挑战输入。原子和键属性、电荷、原子顺序、立体化学、完整角度/扭转/反常扭转列表、1–4 缩放及诊断信息全部一致：**1,016/1,016 等价**。固定集为 **982/982 成功**；挑战集为 **29/34 成功**，5 个拒绝也保持相同错误，未计为成功赋参。逐例输入、状态和快照摘要见 `panel-results.json`。完整参数对象在运行时逐项比较，归档保存摘要用于重放核验。

规模试验复用上一轮 18 条 PE DP100、10,944 原子的源盒。完整赋参调用为 **6.4385 秒**，历史原生基线为 **484.7156 秒**，观测比值约 **75.28**。这是相同主机/输入的两个单次调用，没有重复采样误差估计。除新增算法来源字段外，完整赋参报告完全相同，`system.data`、`system.params`、`site-map.json` 三份文件的 SHA-256 与原生基线相同。

原始坐标和两组随机扰动（每轴 ±0.02 Å，种子 2026/2027）分别执行原生与索引导出的 LAMMPS `run 0`。总势能及七个分量、全部原子力的最大差值均为 **0**，预先阈值均为 10⁻⁸（能量 kcal/mol，力 kcal/mol/Å）。两边几何与盒尺寸逐元素相同。此验证只检验数值等价性，不检验参数的物理准确性。赋参恢复用时约 0.021 秒，检查点摘要保持不变。本次没有重新计算完整压缩轨迹。

`scale-raw.tar.gz` 包含新赋参及六次单点的全部输入、输出、原子力、日志和检查点。原生参照的完整归档仍在 [前轮规模证据](../phase_4j159_scale/README.md)，本目录 `summary.json` 绑定其结果文件摘要。`panel-raw.tar.gz` 包含面板输入清单、所有结果、环境及源码清单和执行后校验。顶层 JSON 为便于审阅的相同文件副本。

日志保留了整个验证过程：初始专项测试因比较 RDKit 缓存对象身份出现 38 个误报；修正测试的属性比较后 71 项通过。初次扩大回归有 20 个相对引擎路径错误及 1 个原有 EMC 元数据错位失败（145 通过、3 跳过）；改用绝对路径并以独立提交 `7f072b4` 修复 EMC 后，最终为 **168 通过、3 跳过**。另外 RDKit 2024.9.6 的最终专项为 **73 通过**；两个环境使用各自生成的图，不承诺跨版本分子 JSON 兼容。所有失败日志原样保留。

复现：

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. \
python scripts/validate_j159_topology_panel.py \
  docs/evidence/reference_assignment.csv.gz /tmp/new-indexed-panel

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMPI_MCA_btl=self,tcp \
OMPI_MCA_pml=ob1 UCX_TLS=tcp,self PYTHONPATH=src:. \
python scripts/validate_j159_topology.py /path/to/original-scale-run /tmp/new-indexed-scale \
  --packmol /path/to/packmol --lammps /path/to/lmp

PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j159_topology
```

[实现、适用范围与下一步](../../j159_gaff2_topology.md)
