J159 第一阶段 · 有限长链分段压密

有限链 recipe 可从通过周期审计的低密度盒出发，沿一组明确的密度目标压缩。力场后端完成赋参，LAMMPS 执行最小化和初始 NVT，再以恒温分段缩短正交盒的三个方向，最后接入配方已有的 NPT、可选平衡诊断和生产段。现有 PE DP100 示例使用甲基封端、两条链、GAFF2 和 Gasteiger 电荷。[完整示例](../examples/validation/j159_pe_dp100_compression.json)

`compression.density_targets_g_cm3` 是严格递增的目标列表，第一个值须高于 `density_g_cm3`。开启此功能需要启用有限链 `packing` 审计和一对一的显式原子映射。`steps_per_stage` 指每个密度阶段的积分步数。每个阶段调用一次 LAMMPS `run`，使指定的缩放因子在当前阶段只应用一次。温度和步长沿用 `md` 的设置。

每个压缩检查点保存实际密度、周期几何、LAMMPS 输入、轨迹、restart 和父检查点摘要。压缩使用经过审计的源盒密度来计算相对缩放。端点按赋参记录恢复原始 site 顺序，并检查粒子、周期键长、立体化学和接触。检查失败时保留现场，流程停在该阶段。相同配方重复调用 `stop_after="compression"` 会完成下一段并暂停，全数完成后仍可暂停在最后一段。改为 `stop_after="npt"` 继续到 NPT。

```bash
PYTHONPATH=src:. python -m island.workflows.recipe \
  examples/validation/j159_pe_dp100_compression.json /tmp/pe-compression \
  --packmol /path/to/packmol --lammps /path/to/lmp --stop-after compression
PYTHONPATH=src:. python -m island.workflows.recipe \
  examples/validation/j159_pe_dp100_compression.json /tmp/pe-compression \
  --packmol /path/to/packmol --lammps /path/to/lmp --stop-after npt
```

固定原生试验使用 PE、PEG、PE–PEG 嵌段各两个种子，GAFF2/Gasteiger，初始密度 0.15 g/cm³。步长为 0.25 fs，初始 NVT 0.5 ps，八段压缩共 10 ps，验收的 NPT 1 ps，压缩末目标为 0.60 g/cm³。所有案例按同一配方在第一段结束后暂停一次，再恢复至 NPT，并核对第一段检查点摘要。正式结果以 [冻结源码的逐例记录](evidence/phase_4j159/results.json) 为准。

冻结提交 `55064c2` 上的 **6/6** 个案例通过。48 个压缩端点全部达到各自的目标密度，所有压缩和 NPT 端点均通过周期审计，六个首段检查点在恢复中保持相同摘要。1 ps NPT 的末帧密度为 0.601–0.670 g/cm³，六个末帧的瞬时压力为 −1,301 至 1,049 atm，仍需长期压力和长链松弛诊断。相关集成回归在 RDKit 2024.9.6 下通过 199 项，RDKit 2026.03.6 下的专项回归通过 70 项。[汇总与证据核验](evidence/phase_4j159/README.md)

这组短流程验证了密度增长、恢复及端点几何。穿环、生产级平衡及物性准确性仍需独立试验。后续规模验收采用 10,944 原子的 J158 低密度盒作为输入。[源盒规模记录](evidence/phase_4j158_closeout/summary.json)

2026-12-07 已完成该规模验收：18 条 PE DP100 链、种子 2026，共 10,944 原子，在冻结源码 `2f0f7f5` 上复用 J158 的已审计盒，八段从 0.15 压至 0.60 g/cm³ 后继续至 1 ps NPT。八个压缩端点及 NVT/NPT 端点全部通过周期审计，首段检查点在逐段恢复中不变，最终重放的全部检查点摘要相同。NPT 末帧密度为 0.596813 g/cm³、温度 301.70 K、瞬时压力 −11.64 atm。这是新增的单个规模样本（1/1），不改变先前六案例压缩面板和 J158 72 案例装箱面板的分母。[完整规模证据](evidence/phase_4j159_scale/README.md)

本机单线程全流程耗时 1,958 秒（不含历史 PACKMOL 装箱）：赋参 484.72 秒，最小化与初始 NVT 143.89 秒，八段压缩 1,166.20 秒，NPT 161.69 秒，完成后的重放 0.45 秒。11 次几何审计合计 18.65 秒，已包含在各调用耗时中。采样的进程树 RSS 峰值 307.68 MiB。两链独立剖析中，RadonPy 原生 `ff_assign` 的 6.61 秒内，角度和二面角分配占 6.55 秒；这是含剖析开销的局部诊断，不能视为大体系各函数的直接计时。

已通过审计的有限链装箱可使用 `island.workflows.recipe_reuse.reuse_packing(source, destination, recipe)` 复制到全新的运行目录，再交给 `run_recipe`。只允许修改 `md`、`compression`、`equilibration`；材料、链数、种子、力场、构象和 packing 设置必须相同。此入口锁定源任务，校验源检查点中所有文件，并重新审计坐标、周期键与接触。源配方、源检查点、文件摘要和新审计一起纳入目标 packing 检查点；已有赋参和 MD 不会移入新任务。再次复用时保留完整来源链。

`scripts/validate_j159_scale.py` 使用该入口复用 J158 的 18 条 PE DP100 链，在八个压缩阶段逐段暂停与恢复，再运行 NPT 并重放已完成的检查点。驱动记录各次调用耗时（含恢复时的检查点校验）、单独的几何审计耗时，以及每 0.1 秒采样的 Python 与所有存活子进程 RSS 总和。RSS 可能重复计入共享页，不代表独占内存。正式结果需以冻结源码的归档为准。

后续 GAFF2 拓扑分配优化已交付：固定 982+34 图全部与原生行为一致，10,944 原子盒的赋参调用降至 6.44 秒，导出文件逐字节相同，三组 LAMMPS 能量/力对照差值为零。[优化验收与适用范围](j159_gaff2_topology.md)。下一步推进 100,320 原子的装箱与压缩资源试验，随后补穿环正负例、DP500/1000、多种子和更长的压力/密度/链松弛诊断。完整声明式退火协议、有限链 RESP/ESP 示例及物性资格仍属于未完成的后续范围。本次共 11.5 ps 的模拟不构成生产级平衡验收。

100,320 原子的低密度装箱及原生赋参验收现已完成：固定前缀、每批 15 条链的实验驱动以 11/11 批通过独立周期几何与刚体配准，165 条 PE DP100 链达到 0.15 g/cm³，耗时 2,029.13 秒、采样 RSS 峰值 546.78 MiB。公共入口完成 GAFF2/Gasteiger 赋参（410.81 秒）、LAMMPS `run 0`（4.42 秒）及重放一致性核对。赋参阶段 RSS 峰值 1,109.16 MiB。原始整盒对照触发预设数值停滞判据；关闭重定位的整盒对照在替代方案验证后人工中止，仍未收敛，其结局按未定记录。[方案、失败现场和完整证据](j159_packmol_scale.md)

这一新增单个规模样本不改变历史面板分母，也不表示 J159 全范围完成。10 万原子的最小化、压密和长时间平衡仍未执行；分批装箱仍是实验驱动，尚待自动恢复、重试/回退和多种子验收。下一阶段从该已审计盒开始最小化、初始 NVT 和逐段压密，另行剖析大体系赋参调用的耗时。
