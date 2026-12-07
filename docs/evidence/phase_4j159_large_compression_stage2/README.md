J159 · 100,320 原子第二段压密与外部归档

2026-12-07，沿用第一段冻结配方与驱动 `ba58678`、同一 GAFF2/Gasteiger 体系和 4 个 OpenMP 线程，第三次调用恢复至 `compression-0002`。原始数据位于仓库外共享文件系统，当前目录仅包含摘要、清单和检查记录。[完整协议和限制](../../j159_large_compression.md) · [存储约定](../../evidence_storage.md)

| 验收项 | 实测结果 |
|---|---|
| 体系 | 165 条甲基封端 PE DP100 链，100,320 原子 |
| 本段协议 | 0.20→0.25 g/cm³，5,000 步 × 0.25 fs = 1.25 ps |
| 原生末密度 | 0.2499999779978615 g/cm³ |
| 图质量独立密度 | 0.25 g/cm³ |
| 末温 / 瞬时压力 | 298.709 K / 9.649 atm |
| 周期几何 | 通过；全部原子保留，未检出无效周期键或阈值内接触 |
| 有限采样 | 21 个 thermo 样本及端点力均有限 |
| 本次调用耗时 | 357.85 s；第二段 350.80 s，包含 15.92 s 几何审计 |
| 本次进程树 RSS 峰值 | 672.85 MiB（采样值，可能重复计算共享页） |

`results.json` 和 `summary.json` 的顶层耗时只对应此次调用，历史调用另列于 `summary.json` 的 `invocations`。初次完整准备与第一段耗时 1,171.19 s，第二次首段重放耗时 5.51 s；不能将恢复时跳过赋参或 NVT 的时间作为重新执行这些阶段的性能。

`continuation-proof.json` 来自独立检查器 `a5a9297`：父检查点绑定和 restart 字节相同，周期盒相同，坐标最大最小镜像差 5.68×10⁻¹⁴ Å，速度最大差为 0；原生日志确认恒温器状态恢复。首段到次段第零步的温度差约 −3.98×10⁻¹³ K，但势能差为 −1.810810 kcal/mol、压力差为 +12.693714 atm。原生日志同时记录压密末尾 PPPM 的 G 参数重新初始化，不作热力学量严格连续的声明。

第二段检查点 SHA256：`f53c890f9905151bf221f02981a8014e795673f568ebd5a865e0fd89f37a5cc1`。第一段以及更早的检查点未改变，原驱动的已完成阶段重放通过。`relaxation-analysis.json` 保留初始最小化达到迭代上限、初始 NVT 未充分热化的历史事实；压密至此只完成八段中的两段，剩余六段及短 NPT 尚未运行，平衡、穿环、物性准确性仍未测。

外部归档共 17 个文件、405,667,737 字节（386.87 MiB），838 个归档成员已通过验证。使用 gzip 完整保留轨迹，不分片、不删帧、不降低精度。原始数据位于：

```text
/inspire/ssd/project/sais-suiren-foundation-model-prediction/public/yh/island-data/evidence/j159-compression100320-stage2-2026-12-07
```

这一路径需要本项目共享挂载权限；没有将其发布为公开下载链接。`external-evidence.json` 记录每个文件的字节数和 SHA256；以后可通过 `--base-uri` 指定其他镜像，但必须保持哈希一致。原始归档输出由现有冻结驱动绑定核验，外部索引与拉取工具冻结于 `b03d477`，旧的 Git 内证据原样保留。

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_large_compression_stage2/external-evidence.json \
  /path/outside/repository/retrieved-stage2
PYTHONPATH=src:. python scripts/restore_j159_scale.py \
  /path/outside/repository/retrieved-stage2 \
  /path/outside/repository/restored-stage2
```

恢复后的模拟继续要求原冻结源码、引擎和源装箱路径绑定；拉取与恢复本身不需要运行 LAMMPS。PACKMOL 设置未改变，归档网络读取的等待上限不影响其计算墙钟策略。

实际恢复验证：从共享目录按清单拉取全部 17 个文件，重新校验 838 个归档成员；在全新目录重建后，17 个检查点文件与原任务摘要一致，原调用收据也一致。随后在恢复目录再次请求第二段，5.99 秒通过，所有检查点保持不变，没有生成第三段。详见 `restoration-proof.json` 和 `restored-replay-*`；这次恢复检查的耗时不计入原模拟调用。

新增工具回归共 33 项通过（外部归档 27 项、续跑边界 6 项），覆盖损坏/缺失文件、传输中断、镜像迁移、拒绝覆盖、路径检查、实际恢复及位置/速度/盒不连续的拒绝。HTTPS 路径使用模拟响应；本次大数据实测使用共享文件系统。Ruff、差异格式和新增证据存储策略检查均通过。
