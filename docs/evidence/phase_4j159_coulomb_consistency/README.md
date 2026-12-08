# 库仑数值一致性与配对 CG 最小化证据

2026-12-08 完成，执行源码和归档/重放工具对应提交 `82faa90`。两个冻结 CG 终点、六种数值配置、九个位移组成 **12 组、108 次单点计算**；三个原始 assignment 各比较 `table 12` 与 `table 0`，组成独立的 **6 例最小化**。完整解释、参数与上游依据见[报告](../../j159_coulomb_consistency.md)。两组实验各自保留分母，不累加成材料样本数或并入首轮 16 组面板。

六例最小化全部完成、能量下降，初始和终点的完整周期几何全部通过，**0/6 达到既定 0.1 kcal/(mol Å) 系统力二范数门槛**。关闭库仑表明显减小了固定终点上的方向导数误差，但不足以解决线搜索提前停止。逐例结果见 [results.json](results.json)，单点差分、停止原因及耗时见 [summary.json](summary.json)。六例周期几何是在原生驱动完成后，由归档工具基于原图和原子映射独立补充的审计，不与驱动的粒子数/盒检查混淆。

相关回归 **97 项通过**，见 [final-tests.log](final-tests.log)。[恢复重放](replay-receipt.json)通过六例检查点复用、108 次原始单点差分复算和 12 次周期几何复算；核验 **47 个检查点**，引擎调用数 **0**，运行文件哈希不变。[兼容性检查](compatibility-receipt.json)验证新 API 能直接重用首轮全部 16 例结果。[输入修改负例](tamper-check.json)验证在恢复副本的 `system.data` 追加换行会被拒绝，随后恢复原始字节。

所有执行包资源、驱动、辅助脚本和引擎二进制按 SHA256 绑定。执行后补录的依赖版本见 [environment.json](environment.json)。归档包含执行时源码和[上游研究来源清单](research-sources.json)；研究文件固定于 LAMMPS `stable_29Aug2024`，用于解释数值机制，不能代替引擎的构建来源记录。

原始证据保存在仓库外共享目录，合计 **28,214,405 字节、1,012 个归档成员**，全部成员校验通过。Git 只保留索引、小型摘要和验收记录。`external-evidence.json` 的 `file:` 地址需要相应共享挂载权限，不能直接从 GitHub 下载该外部原始档案。

恢复命令（目标目录须不存在）：

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_coulomb_consistency/external-evidence.json /tmp/coulomb-fetched
PYTHONPATH=src:. python scripts/restore_j159_scale.py /tmp/coulomb-fetched /tmp/coulomb-restored
PYTHONPATH=/tmp/coulomb-restored/frozen-source/src:/tmp/coulomb-restored/frozen-source \
  python /tmp/coulomb-restored/frozen-source/scripts/replay_j159_coulomb.py \
  /tmp/coulomb-restored --lammps /path/to/the-same-lmp
```

通用解包工具只统计顶层 `run/` 下的检查点，因此本档案的解包日志显示 0；本档案的最小化、探针和几何记录分属子目录。完整 47 个检查点由专用重放工具递归校验，并重新计算单点差分及周期几何。引擎路径只用于身份核验，重放禁止调用引擎。原始归档保持不变，重放 receipt 单独保存。
