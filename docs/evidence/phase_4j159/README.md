J159 第一批压密验收

实际代码为 `55064c21c522a07d674c19b6aa588c4547719be4`。`manifest.json` 保存六份配方、实际版本、引擎摘要和源码摘要。`campaign-receipt.json` 绑定面板和执行后源码校验。`results.json` 保存全部 48 个压缩端点的原生结果、周期几何审核及 NPT 结果。各原生归档包含检查点链、日志、轨迹和恢复文件。

面板使用 RDKit 2026.03.6 和 RadonPy 0.2.11。`focused-final.log` 记录此环境的 70 项回归，`integration-2024.log` 记录另一环境的 199 项集成回归。两次运行均启用了实际的 PACKMOL 和 LAMMPS。

从冻结提交的工作树安装 `benchmark` 依赖，按本地引擎位置运行：

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. \
  python scripts/validate_j159.py --jobs 5 --output /tmp/j159-compression \
  --packmol /path/to/packmol --lammps /path/to/lmp
```

核对摘要及归档成员：

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j159
```

通过数采用公共 recipe 复用首段检查点并通过八段压缩和短 NPT 的结果。物性与平衡状态没有计入该通过数。[J159 阶段报告](../../phase_4j159.md)
