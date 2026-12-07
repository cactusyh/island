# J159：公共分批装箱与恢复

有限链 `run_recipe` 现在可显式选择 `packing.strategy: "staged"`。它将已有坐标作为 PACKMOL 固定前缀，每批只插入新链；默认仍是 `direct`，旧 recipe 的序列化内容保持不变。[完整示例](../examples/validation/j159_staged_packing.json)使用局部模板生成链、分批装箱，PACKMOL 墙钟时限为 `null`。

```python
from island.workflows.recipe import run_recipe
import json

recipe = json.load(open("examples/validation/j159_staged_packing.json"))
run_recipe(recipe, "/path/to/run", packmol="/path/to/packmol",
           lammps="/path/to/lmp", stop_after="packing")
# 中断后对同一目录调用同一个 recipe，即可继续。
```

| 设置 | 含义 | staged 默认值 |
|---|---|---|
| `batch_chains` | 每批新增链数，顺序取自确定性 recipe 展开 | 15 |
| `max_attempts` | 当前前缀下连续失败尝试预算，成功后重置 | 4 |
| `max_rollbacks` | 整次装箱允许的回退次数 | 2 |
| `rollback_batches` | 每次最多移除最近几个已接受批次 | 1 |
| `loops_per_batch` | 每次 PACKMOL 输入中的 `nloop` | 100 |
| `boundary_margin_A` | 新链相对于周期盒边界的内缩距离 | 0.2 Å |
| `packmol_timeout_seconds` | 单次原生进程墙钟时限，可设 `null` 取消 | 600 s |

`nloop` 沿用 PACKMOL 语义，涉及各结构类型及整体装箱阶段，并非整次装箱的总迭代次数。没有新增基于目标函数停滞的监控器；原生迭代耗尽归类为 `optimizer_iteration_budget`，不能由此断言优化器已达到数学意义上的停滞。

恢复状态保存在运行目录的 `packing-state/`，位于最终 `packing` 检查点的临时目录之外。输入链、各次尝试均有文件哈希清单。恢复重放顺序记录，核对 recipe、引擎哈希、前驱检查点、链范围、种子和文件内容，还原活动前缀及已消耗预算。运行目录锁阻止两个公共入口同时修改同一个状态目录。`progress.json` 是派生进度，实际恢复依据是不可变尝试记录。

成功批次必须通过元素/行数/有限坐标检查、固定前缀保持检查、逐链刚体放置检查及独立周期几何审计。部分盒的期望密度按已插入质量占比计算；最后审计完整盒的目标密度。原始输入构象在首次插入时复用；失败重试和回退后的插入重建新链构象，记录实际构象种子，已保留前缀不重建。原子顺序始终对应原始 recipe 展开顺序。

失败、回退移除的批次及未提交的临时目录均保留。Ctrl-C 记录为 `interrupted`；如果进程被强制终止，已预留但未提交的尝试在恢复时记为 `uncommitted_interruption`，占用一次预算，不采纳其中的坐标。已提交成功但来不及更新进度的批次会直接复用。刚体不可行、周期几何冲突、迭代耗尽及可配置的超时可以重试；身份/输入错误和引擎错误保留诊断并停止。预算耗尽后再次运行不会重置预算；改变设置需新建运行目录。

最终 `packing/` 包含完整状态快照以及标准 molecule、坐标、site map、chains 和审计输出，可以继续赋参和 MD。完成后的恢复只依赖最终检查点，可以在已核验完整备份后移除运行目录顶层的 `packing-state/` 副本。完整状态快照保留所有失败证据，会增加磁盘使用量；每批保存累积前缀，较多批次时开销随批次数增加。

此策略当前限定有限链。初始链构建失败仍保留失败检查点并停止，不走批次回退。它不执行穿环/动态穿链检查，也不替代压密、松弛、统计平稳和物性检验。历史 100,320 原子的实验性分批结果与本次公共入口验证分别记录，J158 固定整盒面板仍为 13/72。

验收驱动为 `scripts/validate_j159_public_staged.py`：PE、PEG、嵌段 DP20，六条链，两个种子，密度 0.15 g/cm³；每批两条链，未设 PACKMOL 墙钟时限。PE-2026 在第二批调用原生程序之前注入一次 Ctrl-C，并检查恢复后的首批哈希；该例另检查 GAFF2 赋参交接。原始数据使用 `scripts/archive_j159_public_staged.py` 归档至仓库外，可通过现有 `external_evidence.py` 和 `restore_j159_scale.py` 获取、恢复。
