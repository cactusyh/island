# J152：对实际配方图做参数预检

新增 `preflight_recipe()` 和公开配方 CLI 的 `--preflight`。复用生产入口的 `PolymerRecipe.from_dict`、链展开、真实端基/立体化学规范化和参数后端，在装盒前检查实际图。无需 PACKMOL 或 LAMMPS，但仍需要所选力场的分配后端及参数来源。

## 用户入口

```sh
python -m island.workflows.recipe examples/validation/piperidine_polymer_opls.json work/preflight --preflight
python -m island.workflows.recipe examples/validation/piperidine_polymer_opls.json work/md --lammps /path/to/lmp --packmol /path/to/packmol
```

`report.json` 记录每条实际链/小分子/离子组分的元素数、形式电荷、连通分量电荷、规范图及其哈希、聚合物上下文、字段哈希和 profile 来源。分配失败保留完整诊断与后端报告的缺项；其他组分继续尝试。成功 CLI 返回 0，任一检查失败返回 2。`--backend-timeout` 控制 EMC 分配时限，不能与 `--stop-after` 一起使用预检。

Python API 接受 `backend_timeout` 和 `witness_limit`，两者均验证有效范围。网络配方检查实际自定义前体及有限的分子间单次加成见证；只有精确匹配默认前体时才使用参考模型库。不能用默认参考单体替代用户输入。内置参考库与自定义库都遵守数量上限，超限明确失败，不把截断部分的成功当成全体成功。

报告将 packing、MD、physical_validation 标记为 unmeasured。网络报告还单列 actual_periodic_network=unmeasured：单次加成见证不能覆盖连续邻位反应、分子内闭环或最后实际周期网络。实际反应图仍须按既有流程重新完整分配。预检是显式新入口，不会悄悄改变旧任务的恢复/继续行为。

## 实际公共工作流

| 示例 | 实际输入 | 预检 | 模拟 |
|---|---|---|---|
| [含哌啶侧基聚合物](../examples/validation/piperidine_polymer_opls.json) | `*CC(N1CCCCC1)*`，DP3 × 2，130 原子，J149 profile | 2/2 条链 | NVT 100 + NPT 100 + 生产 NPT 100 步；0.5 fs/步 |
| [磷酸二甲酯钠盐](../examples/validation/dimethylphosphate_sodium_opls.json) | 8 个阴离子 + 8 Na⁺，112 原子，J151 profile | 16/16 组分 | 同上，共 150 fs |

两例的公开 CLI、装盒、参数分配和 MD 均完成；聚合物预检还传入不存在的 LAMMPS/PACKMOL 路径，以检查该入口不依赖模拟执行文件。初始密度 0.3 g/cm³、目标 300 K，两例仍未平衡，结果保持 equilibrated=unmeasured。150 fs 只能验证流程，不是液体或聚合物物性证据。

J152 最终有 9 项测试，覆盖均聚物/嵌段/支链与真实端基、GAFF 含硅失败不隐藏其他组分、实际离子电荷、自定义反应前体、PCFF 硅氧烷见证以及两个路径的上限失败。J143–J152 的 54 项回归全部通过；两条警告来自上游 RadonPy 的 distutils 版本比较。所有修改的 Python 文件通过 Ruff。

[证据目录](evidence/phase_4j152/) 含两份预检报告、两份 MD 结果及 `public-workflows.tar.gz` 的配方、分配文件、装盒输入、热力学时间序列、末帧及 restart。完整轨迹与外部整套参数库不打包；来源由 manifest 和字段 SHA 记录。`tests.log` 是最初 8 项检查，最终第 9 项及跨阶段结果见 `regression.log`；`regression-manifest.json` 记录测试代码身份。测试后合并仅增加报告/证据，代码内容哈希保持一致。
