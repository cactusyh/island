J159 · 100,320 原子装箱、赋参及单点证据

2026-12-07，165 条甲基封端 PE DP100 链、种子 2026、目标密度 0.15 g/cm³。原始链和盒输入来自 J158 已归档的 `scale-100320-raw.tar.gz`，逐文件哈希先验核对。最终协议的一个规模样本通过；保留此前两次开发失败，不变更历史固定面板分母。[完整分析及下一步](../../j159_packmol_scale.md)

| 案例标签 | 冻结驱动提交 | 结局 |
|---|---|---|
| `native` | `29238ce` | 1,108.08 秒后触发连续 100 个循环无改善，115 个完整循环，无 packing 检查点 |
| `no-relocation` | `29238ce` | 3,542.18 秒后人工中止；182 个完整循环，仍在改善；结果未定 |
| `staged-type-failure` | `07d14c9` | 第一批引擎成功，审计接口拒绝 NumPy 密度标量 |
| `staged-boundary-failure` | `b898730` | 两批通过，第三批因固定前缀约 −0.000017 Å 的微小越界被引擎拒绝 |
| `staged-final` | `2db9607` | 新链预留 0.2 Å 边界余量；11/11 批独立审计通过，100,320 原子 |
| `assignment` | `9438adf` | 公共入口复用/复审、GAFF2/Gasteiger、原生 LAMMPS 单点、检查点重放全部通过 |
| `monitor-stagnation` | `29238ce` | 模拟停滞；子进程清理成功，无部分检查点 |
| `monitor-invalid` | `29238ce` | 模拟 NaN 目标值；监控异常清理成功，无部分检查点 |

`*-raw.tar.gz` 保留每个任务全部文件，包括原始输入、未通过的现场、阶段检查点、进展和资源采样。监控两例使用 `fake-packmol`，是控制流验证，不是物理装箱样本。`*-manifest.json` 绑定执行源码、驱动、引擎及环境；`*-receipt.json` 确认运行后哈希一致。`summary.json` 汇总结果；关闭重定位的原始驱动状态仍是 `failed`/`KeyboardInterrupt`，其 `operator_stop.outcome` 为 `censored`，不得解释为已证明不收敛。原始操作说明也在对应压缩包的 `operator-stop.json` 中。

最终装箱耗时 2,029.13 秒，采样进程树 RSS 峰值 546.78 MiB；每批固定已接受前缀且重新核验全部链。最终密度 0.14999999999974764 g/cm³，盒长 173.017067376034 Å，刚体配准最大残差 8.69×10⁻⁷ Å；周期键、映射和既定阈值下的接触检查通过。全部任务的 PACKMOL 墙钟限制为 `None`。整盒停滞判据与分批 `nloop 100` 是不同的数值停止协议，不作确定加速倍数比较。

下游验收耗时 427.54 秒，其中赋参 410.81 秒、单点 4.42 秒；RSS 峰值 1,109.16 MiB。`indexed-v1`、100,320 个原子和 165 条链均核对。LAMMPS 导出坐标和周期盒匹配源装箱，所有能量/力有限，重放未改变检查点摘要。最大绝对力分量 2,023.79 kcal/(mol·Å)，仍需最小化和松弛。未执行此规模的 MD、压密或平衡，穿环与物性也未测量。

专项回归日志记录 46 项通过。单线程环境及引擎哈希在 manifest 内；RSS 为控制器和递归子进程采样之和，共享页可能重复计入，不是独占内存。

归档使用 `scripts/archive_j159_packmol_scale.py`（`9f65d6a`），逐项核验运行收据、冻结驱动、所有检查点和压缩包成员。核验命令：

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j159_packmol_scale
```

`packing-progress.png` 来自 `scripts/plot_j159_packmol_scale.py`（`42d7c11`），从已归档的原始 JSONL/结果文件生成。左图只画整盒试验的最佳已观测目标值，右图只画通过审计的各批 PACKMOL 和审计耗时；不同停止条件及人工中止均明确标记。

```bash
PYTHONPATH=src:. python scripts/plot_j159_packmol_scale.py docs/evidence/phase_4j159_packmol_scale
```

![进展和逐批耗时](packing-progress.png)
