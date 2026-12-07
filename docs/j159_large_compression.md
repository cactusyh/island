J159 · 10 万原子初始松弛与分段压密

本阶段从已审计的 165 条甲基封端 PE DP100 链、100,320 原子、0.15 g/cm³ 盒出发，先验收最小化、初始 NVT 和第一段 0.20 g/cm³ 压密。完整配方预先保留八个密度目标 0.20、0.25、0.30、0.36、0.42、0.48、0.54、0.60 g/cm³；后续七段和末尾短 NPT 在相同任务中继续，不能把通过第一段称为完整压密或平衡完成。[源盒验收](j159_packmol_scale.md)

公共 recipe 新增可选 `md.lammps_threads`，要求严格正整数，默认 1。大于 1 时向原生 LAMMPS 传递 `-sf omp -pk omp N`，需要引擎编译 OPENMP 包；没有对应 `/omp` 实现的势函数按 LAMMPS 规则使用原样式。因此不能假设每个计算步骤都并行加速。线程设置适用于赋参之后的 recipe MD 段，包括分段压密，不控制构象生成、PACKMOL、赋参或交联构建内部的计算。

单线程默认在 recipe 序列化和执行绑定中省略该新增字段，使历史配方和执行摘要保持兼容。多线程配置参与执行身份，并把实际启动参数保存到每个阶段的 `resources.json`；更改线程数不能直接恢复同一任务。LAMMPS 采用独立进程组，取消时沿现有清理路径终止该组。本机容器 CPU 配额为 8 核，本次明确选用 4 个线程，未自动占满可见的 224 个逻辑 CPU。

`scripts/validate_j159_threads.py` 将 4 线程单点与已归档的 100,320 原子单线程单点比较。固定源输入先按归档成员哈希校验；能量分量和逐原子力的绝对容差均为 10⁻⁸（分别采用 kcal/mol 和 kcal/(mol·Å)），坐标和周期盒要求完全相同。冻结驱动 `10af990` 的实测最大能量分量差为 8.03×10⁻⁹ kcal/mol，最大力分量差为 2.05×10⁻¹² kcal/(mol·Å)，全部通过。这是单点数值一致性，不要求不同线程的长时间轨迹逐位一致，也不作确定加速倍数声明。

压密驱动 `scripts/validate_j159_large_compression.py` 冻结于 `ba58678`。它通过公共 packing 复用入口重新审计源盒，然后重新赋参。最小化采用 CG、`dmax 0.08`、`minimize 1e-7 1e-5 2000 10000`；0.25 fs 时间步，初始 NVT 2,000 步（0.5 ps），每个压密阶段 5,000 步（1.25 ps），未来末尾 NPT 4,000 步（1 ps）。温度 300 K、压力目标 1 atm，继承既有八段协议。最小化原生日志必须保留；达到迭代预算不等于力收敛，应结合实际停止原因和后续稳定性报告。

每个调用指定 `--through`，例如 `nvt`、`compression-0001` 或 `npt`。每次调用保留独立的请求、源码环境、逐时资源采样、结果和收据；根目录结果只代表最新调用。阶段成功后独立审计周期几何、原子映射和目标密度，并校验检查点文件。再调用 NVT 停止入口检查先前阶段重放，确认已有摘要不变；这一重放不会推进下一压密阶段。实际压密阶段间恢复由下一次显式提高 `--through` 验证。

```bash
PYTHONPATH=src:. python scripts/validate_j159_large_compression.py \
  /path/to/verified-source-run /path/to/new-trial \
  --packmol /path/to/packmol --lammps /path/to/lmp \
  --threads 4 --through compression-0001

PYTHONPATH=src:. python scripts/validate_j159_large_compression.py \
  /path/to/verified-source-run /path/to/new-trial \
  --packmol /path/to/packmol --lammps /path/to/lmp \
  --threads 4 --through compression-0002 --resume
```

恢复要求已有完整调用收据，并保持源码、协议、源盒摘要和引擎一致；已接受检查点的摘要也必须匹配。重复请求已完成的阶段只校验和重放，不会自动推进。被强制终止、尚无完整收据的驱动调用不在当前 `--resume` 合同内，应先保留并检查现场；公共 recipe 的阶段检查点机制与此驱动收据是不同层次。

资源及压密相关原生回归 46 项通过；小体系独立试验完成 NVT 暂停、恢复至第一段、重复请求第一段，并验证更改线程数被拒绝且原有记录不变。10 万原子最终结果以归档收据为准。
