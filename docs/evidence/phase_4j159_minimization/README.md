# 固定输入最小化诊断与能量—力探针

2026-12-07，公共诊断实现及 16 例驱动冻结于 `a68649e`；补充探针、归档和恢复工具见 `b109f54`。执行的完整包资源、驱动、辅助脚本和 LAMMPS 均绑定 SHA256，执行结束再次核验。此轮未重新装箱、未重新赋参，也未执行 MD。

**16/16 完成诊断，16/16 初始及终点周期几何通过，16/16 能量下降，0/16 达到原定 0.1 kcal/(mol Å) 系统力二范数门槛。** 两个 1,216 原子样本各六种设置，10,944 原子样本四种设置；它们是三个固定输入上的敏感性对照。逐例结果见 [results.json](results.json)，力范数、停止原因、耗时及 8 组能量—力探针见 [summary.json](summary.json)。科学解释与后续顺序见[诊断报告](../../j159_minimization_diagnostics.md)。

探针使用两个 CG 基线终点，四档双向位移、两档 PPPM 精度和原始/平移 LJ 能量约定，共 72 次单点计算。零位移复现和周期坐标核对通过；LJ 平移对照的零位移力差为零。小位移仍有下降方向，但尚未定位实际 CG 线搜索失败的机制。首次脚本在调用原生引擎前因缺少输出子目录失败，修正后在新目录执行；该首次脚本及失败日志保留在外部包中，不计入 72 次单点。

最终相关测试 92 项通过，见 [final-tests.log](final-tests.log)。较早的 116 项测试和随后绑定强化的 7 项专项测试分别保留在外部档案，不累加测试数。

原始 assignment、完整 LAMMPS 输入输出、初始/终点力、检查点、探针坐标及日志均在仓库外共享目录中；Git 只保留小型索引、摘要和验收记录。`external-evidence.json` 的 `file:` 地址需要相应共享目录访问权限，不是 GitHub 公开下载地址。历史大文件原样保留，本轮没有新增原始计算负载到 Git。

恢复命令（目标目录须不存在）：

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_minimization/external-evidence.json /tmp/minimization-fetched
PYTHONPATH=src:. python scripts/restore_j159_scale.py \
  /tmp/minimization-fetched /tmp/minimization-restored
PYTHONPATH=/tmp/minimization-restored/frozen-source/src:/tmp/minimization-restored/frozen-source \
  python /tmp/minimization-restored/frozen-source/scripts/replay_j159_minimization.py \
  /tmp/minimization-restored --lammps /path/to/the-same-lmp
```

恢复重放需要同一引擎文件用于身份校验，脚本禁止调用原生引擎。重放 receipt 单独保留在 Git，原始归档不追加或覆盖。

本轮实际归档为 29,682,226 字节，1,109 个成员全部校验通过。原目录重放保持输入、运行文件和结果不变，见 [resume-receipt.json](resume-receipt.json)。从索引取回并在新目录恢复后，使用归档源码重放 **16/16**；核验 **57 个输入/运行检查点、10 个探针检查点**，原生引擎调用数为 **0**，所有运行文件哈希不变，见 [replay-receipt.json](replay-receipt.json)。额外的破坏性测试只修改恢复副本中的 `system.data`：追加换行立即被检查点校验拒绝，之后恢复原始字节，见 [tamper-check.json](tamper-check.json)。
