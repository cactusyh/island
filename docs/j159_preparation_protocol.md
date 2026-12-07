J159 · 显式最小化与恒密度保温

有限链 recipe 新增两个可选 MD 配置：`md.minimization` 控制初始最小化预算与力阈值，`md.preparation` 在初始 NVT 之后、每个压密阶段之后加入恒密度 NVT 保温。它们属于 J159 的制备协议工作，不代表原规划中 J160 高频化学域扩展已完成。

没有这两个字段时，历史配方、默认 LAMMPS 输入及执行身份保持兼容；显式选择后，全部设置进入配方和执行身份。修改预算、门槛或保温长度需要创建新任务，可复用经校验的装箱，不能改变正在恢复的冻结实验。当前入口支持有限分子/聚合物；交联 cure 内部最小化不在该功能范围。保温要求启用 `packing` 审计。

以下是独立试验的设置示例，预算和阈值用于验证流程，不是生产级平衡配方：

```json
{
  "minimization": {
    "style": "cg",
    "dmax_A": 0.08,
    "energy_tolerance": 0,
    "force_tolerance_kcal_mol_A": 0.1,
    "max_iterations": 5000,
    "max_evaluations": 20000,
    "require_force_convergence": false
  },
  "preparation": {
    "initial_hold_steps": 10000,
    "compression_hold_steps": 5000,
    "window_samples": 20,
    "temperature_tolerance_k": 15,
    "require_temperature": true
  }
}
```

把这两个对象放入 recipe 的 `md` 下。时间步、目标温度和采样间隔仍由 `md.timestep_fs`、`temperature_k`、`sample_every` 指定。示例步长为 0.25 fs、采样间隔 250 步，因此初始保温为 2.5 ps，压密后保温为 1.25 ps，温度窗口覆盖最后 1.25 ps。完整可执行配方见[示例](../examples/validation/j159_pe_preparation.json)。

最小化当前支持 `cg` 和 `sd`，`dmax_A`、迭代次数和力计算次数分别显式记录。能量和力容差可单独为零，但不能同时为零。采用明确的 `min_modify norm two`：力容差对应全部 3N 个力分量的系统二范数，不能与最大单个力分量、最大原子力范数互换。

初始 NVT 目录新增 `minimization.json` 和 `minimized.dump`，记录实际停止原因、迭代与力计算次数，以及以上三种力指标。`require_force_convergence: true` 会在未达到力阈值时、创建速度和执行 NVT 之前退出，保留在 `failed-nvt-*` 中；不会生成成功的 NVT 检查点。为 false 时，预算耗尽或线搜索停止会如实记录，允许后续数值运行，但不声明最小化已收敛。有限力指标本身也不证明物性准确。

保温顺序为：初始 NVT → `thermalization` → `compression-0001` → `compression-hold-0001` → 下一段压密……→ 最后一段保温 → NPT。没有压密时可只启用初始保温。每个保温段沿用上一段 restart，不重新生成速度，不缩放盒子，并执行独立周期几何审计；检查点绑定父摘要。只启用压密后保温时，初始 NVT 后直接进入第一段压密。

保温长度必须与采样间隔对齐。温度检查剔除 restart 的第零步，以最后 `window_samples` 个新样本的平均温度与目标比较；样本不足同样不通过。未通过时保留已完成的保温检查点，返回 `status: preparation_not_ready`，不继续压密、NPT 或生产采样。重复请求同一配方会重算并核对保存的诊断，然后返回相同状态；不会暗中延长预算。若显式选择 `require_temperature: false`，温度诊断仍保存，但它不再阻止推进。

保温记录区分三个层次：

| 字段 | 含义 |
|---|---|
| `advance_allowed` | 根据本次显式温度检查策略，是否允许进入下一制备阶段 |
| `stationarity` / `stationarity_passed` | 使用现有 `EquilibrationPolicy` 对新采样的温度、势能分别做统计诊断 |
| `equilibrium` / `physical_validation` | 本功能均为 `unmeasured`，不授予平衡或物性资格 |

`stationarity_policy` 可显式设置，省略时使用现有默认策略。该诊断覆盖整个保温段的新样本和预先声明的 burn-in，不根据结果反复挑选有利窗口。温度门槛通过不要求统计诊断通过，两者必须分别解读。长链结构松弛、压力/密度收敛以及多副本和物性资格仍由后续独立验收处理。

`stop_after="nvt"` 保持原有含义，在初始 NVT 后暂停；`stop_after="thermalization"` 在初始保温通过后暂停。启用压密后保温时，`stop_after="compression"` 在新完成的一组“压密＋保温”后暂停，返回的 stage 为对应 `compression-hold-NNNN`；温度检查失败则优先返回 `preparation_not_ready`。恢复保持各已接受检查点不变。

本功能在发布前通过 71 项配置、兼容性和原生回归，包含原生 SD 力门槛正对照及迁移未通过任务后的重放；包含故意过紧的力门槛、采样不足的初始保温，以及压密后保温拒绝推进。冻结实现与验证驱动为 `cca782e`。两个 1,216 原子样本与一个 10,944 原子样本已通过固定短协议；原始数据索引和具体范围见[配套证据](evidence/phase_4j159_preparation/README.md)。10 万原子的旧基线继续使用原冻结协议，不插入这些新阶段。


```bash
PYTHONPATH=src:. python -m island.workflows.recipe \
  examples/validation/j159_pe_preparation.json /path/to/new-run \
  --packmol /path/to/packmol --lammps /path/to/lmp --stop-after thermalization
PYTHONPATH=src:. python -m island.workflows.recipe \
  examples/validation/j159_pe_preparation.json /path/to/new-run \
  --packmol /path/to/packmol --lammps /path/to/lmp --stop-after npt
```

生产采样的统计准入仍由已有的可选 `equilibration` 策略控制；单独启用本次保温不增加生产级平衡资格。验证驱动当前名为 `scripts/validate_j159_preparation.py`，在冻结提交 `cca782e` 中历史文件名为 `validate_j160_preparation.py`，重命名没有改变其内容；归档器同时识别这两个历史路径。
