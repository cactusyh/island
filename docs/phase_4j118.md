# J118：独立 LigParGen 后端与原生输出导入

分支 `codex/j118-opls-ligpargen-backend`，实现 `608e6d8`。**接口和公开原始产物的导入已验证；实时 BOSS 参数化验收仍待授权安装，不能记为完成。**

新增本地 `assign_ligpargen` 与统一入口的 `backend="ligpargen"`。显式选择 CM1A 或 CM1A-LBCC，拒绝混入 EMC field/profile、其他电荷方法和 EMC 缓存。输入要求单个有限连通分子；LBCC 限中性，当前未放行同位素。库、执行依赖、输入结构和原始输出分别绑定哈希，子进程有超时及进程组清理。输出记录 LigParGen 上游可能执行的最后原子净电荷舍入行为，island 不自行修补电荷。

导入器核对原始文件哈希、原子数和质量、源原子映射、完整键/角/扭转、平面中心 improper、系数数量/有限性及总电荷。保留 OPLS Fourier 系数、CVFF improper、几何 LJ 混合和 1–4 的 0.5 缩放。原生数据中的系数只迁移到 include 文件，没有重新拟合或填零。

`run_emc_md` 为兼容既有 API 保留函数名，现在也接受该独立结果类型。LigParGen 的输出元数据保留 provider/charge_method，不伪装为 EMC。完整 recipe 混合体系、自动多组分合并和反应网络编译尚未接入这一后端；本阶段通过单分子图 API 完成参数输出与原生 MD。

```python
from pathlib import Path
from rdkit import Chem
from island.forcefields.ligpargen_backend import assign_ligpargen
from island.forcefields.emc_md import run_emc_md

a = assign_ligpargen(
    Chem.MolFromSmiles("CCOC"), Path("work/ligpargen-ether"),
    boss_dir="/path/to/authorized/boss", ligpargen_root="/path/to/ligpargen",
    charge_method="CM1A-LBCC",
)
run_emc_md(a, "work/ether-md", lammps="/path/to/lmp")
```

PSMILES 入口可调用 `assign_polymer_parameters(psmiles, "opls", dp=..., backend="ligpargen", charge="CM1A-LBCC", directory=..., boss_dir=..., ligpargen_root=...)`。不同于 EMC 的 increment-charge 模型，CM1A 电荷不要求与 EMC 相同，也不能混合使用。

## 验证与外部依赖

上游公开苯样本的 BOSS 输出明确记录 `AM1S / CM1L / Charges Scaled By 1.14`。其原生 LAMMPS 文件、结构和 MIT 许可随测试固定，来源提交见 `tests/fixtures/ligpargen_j118/source.json`。

- J118、J116、J117、J107B 联合测试 **48 passed**，包括缺系数、坏数量、非有限值、错质量、未知电荷方法、缺依赖及混用拒绝。
- 原始苯与面外畸变苯，两种构象均比较原生 LAMMPS 文件和导入后的所有分项能量及力，最大差 **0**。
- 原始提供方样本完成 20 步 MD；这是导出/运行检查，不是液体或聚合物准确性。
- 本次没有执行 BOSS。公开产物对照不能替代本地 BOSS 版本、原子重排、电荷/几何和新分子的实时验收。

已在 `/tmp/island-ligpargen-deps` 隔离安装 Open Babel 和 tcsh，可通过 `/tmp/j118env` 配置本会话依赖。仅 BOSS 的授权安装仍缺失；官方下载需要邮箱及具有签名效力的许可接受，未代用户提交。新官方发行是 64 位 Linux 版本，不沿用旧 README 的 32 位判断。BOSS 的历史路径长度限制也需要在真实环境中核对，建议使用短安装路径。

```bash
PYTHONPATH=.:src python scripts/validate_j118.py work/j118-native
PYTHONPATH=.:src python -m pytest tests/test_phase_4j118.py -q
```

当前独立 importer 的拓扑检查依赖调用方提供与原始文件一致的原子顺序和显式 H 图；它不会从无标注 LAMMPS 文件推断芳香性、键级或原始电荷方法。
