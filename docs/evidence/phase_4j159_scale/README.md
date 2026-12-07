J159 · 10,944 原子压缩与恢复，2026-12-07

冻结执行源码为 `2f0f7f564e799d1a46ff13635e042843c0c5cc79`。本次新增一个规模样本：18 条甲基封端 PE DP100 链，种子 2026，GAFF2/Gasteiger，RDKit 2026.03.6、RadonPy 0.2.11。直接复用 J158 通过审计的 0.15 g/cm³ 源盒，没有重新运行 PACKMOL。原配方的 packing 设置原样保留；历史装箱耗时不计入本次运行。

八段压缩目标为 0.20、0.25、0.30、0.36、0.42、0.48、0.54、0.60 g/cm³，每段 5,000 步、0.25 fs。初始 NVT 为 0.5 ps，压缩合计 10 ps，末尾 NPT 为 1 ps。每段压缩暂停后调用公共入口恢复，首段检查点未改变，最终重放的所有检查点摘要也未改变。源装箱检查点、执行源码和引擎哈希在结束时再次验证。

该规模样本 **1/1 通过**。重新审计的源盒、NVT、八个压缩端点及 NPT 全部通过，共 11 次几何审计。NPT 末帧为 0.596813 g/cm³、301.70 K、瞬时压力 −11.64 atm。原子映射、周期键和接触合格不等于长链已松弛；瞬时压力接近设定值也不能证明平衡。此样本没有改变 J158 的 13/72 或 J159 原小面板的 6/6 分母。

| 调用阶段 | 墙钟秒 |
|---|---:|
| 源盒校验、重审计与复制 | 1.26 |
| 赋参 | 484.72 |
| 最小化与初始 NVT | 143.89 |
| 八段压缩及逐段恢复 | 1,166.20 |
| NPT | 161.69 |
| 已完成流程重放 | 0.45 |
| 全流程 | 1,958.23 |

几何审计合计 18.65 秒，已经包含在调用耗时内。每 0.1 秒采样的控制器及递归子进程 RSS 总和峰值为 307.68 MiB；共享页可能重复计数，短于采样间隔的峰值可能遗漏。具体阶段值见 `results.json`，原生末帧见 `summary.json`。

独立两链性能剖析见 `assignment-profile.tar.gz`：含剖析开销的 RadonPy `ff_assign` 累计 6.61 秒，其中角度与二面角分配合计 6.55 秒。这只用于定位后续优化候选，未剖析整个大体系调用，未改变本次执行代码。归档保留了剖析脚本初次因文件名遮蔽标准库而失败的日志及改名后的成功结果。

测试记录包括 RDKit 2026.03.6 的 64 项原生相关回归、新增的 2 项离线检查（同文件中的原生测试在这次离线调用中跳过），以及 RDKit 2024.9.6 的 3 项复用检查。旧版测试使用该环境新生成的盒子，不承诺旧版 RDKit 能读取新版 RDKit 的分子 JSON。Ruff 和 diff 检查通过。

`manifest.json` 绑定完整配方、源码、依赖、引擎与来源；`campaign-receipt.json` 绑定执行结果与执行后核验。每个阶段的归档保留其全部文件，包括输入、轨迹、restart、审计和检查点。`packing-raw.tar.gz` 内的 `reuse/1` 保存源配方、源检查点及重新审计的结果。阶段归档内保留相对于试验根目录的 `run/` 路径。

复现（源目录含原始 `recipe.json` 和 `packing/`）：

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
OMPI_MCA_btl=self,tcp OMPI_MCA_pml=ob1 UCX_TLS=tcp,self PYTHONPATH=src:. \
python scripts/validate_j159_scale.py /path/to/j158-scale18-600 /tmp/new-scale-trial \
  --packmol /path/to/packmol --lammps /path/to/lmp
```

核对归档摘要与每个成员：

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j159_scale
```

下一阶段先处理来源绑定的 GAFF2 拓扑分配性能及原生等价性验证，再推进 10⁵ 原子装箱/压缩。DP500/1000、多种子、穿环、较长压力/密度与链松弛诊断仍待完成。[阶段报告](../../phase_4j159.md)
