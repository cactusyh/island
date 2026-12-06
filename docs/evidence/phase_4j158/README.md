J158 周期几何与长链装箱证据

`manifest.json` 记录 72 个固定输入、源文件摘要、Python 环境、PACKMOL 摘要及每次 600 秒、最多四次尝试的运行设置。`results.json` 和 `campaign-receipt.json` 记录逐例结果与运行后校验，`dp100-raw.tar.gz`、`dp500-raw.tar.gz` 保留逐链构象、PACKMOL 日志和装箱审计。

`fit-diagnostic.py` 对原始面板的 258 次尝试进行尺寸检查。`fit-diagnostic.json` 保留超过立方盒对角线的原子对及间距。赋参、公开 recipe 检查点恢复和规模试跑各存原始归档，结果汇总在 `summary.json`。赋参环境使用 RadonPy 0.2.11、EMC 2026.11.19 和 RDKit 2026.03.6。RDKit 2024.9.6 读档失败的试跑单列。`island-j158-final-integration.log` 记录 189 项回归通过。

从冻结提交 `28d39a9faba7f2ad7ef3b04a55c124cb5f379d49` 的工作树运行固定面板：

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. \
  python scripts/validate_j158.py --output /tmp/j158-packing --jobs 7 \
  --packmol /path/to/packmol
```

从当前工作树复核七个归档及全部成员摘要：

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j158
```

当前功能范围与数据解释见 [J158 报告](../../phase_4j158.md)。

`radonpy-comparison/` 记录冻结提交 `8076de3` 的 36 个 DP100 对照案例，使用 RadonPy 0.2.11 和 RDKit 2026.03.6。复现时安装 `benchmark` 依赖，从该提交的工作树运行：

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=src:. \
  python scripts/compare_j158_radonpy.py --output /tmp/j158-radonpy \
  --packmol /path/to/packmol --jobs 7 --case-timeout 360
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j158/radonpy-comparison
```
