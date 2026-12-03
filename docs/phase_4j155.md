J155 统一模型入口、来源记录与运行设置

本阶段从 `4206e3d` 新建 `codex/j155-unified-model-entry`。规划基线已保存在 [开发状态与路线图](development_status_and_plan_2026-12-03.md)。本阶段实现统一模型描述、公共选择入口、共享分配选项、依赖发现和来源绑定的运行设置，并在独立安装环境完成实际模拟及旧任务恢复验证。

用户可以在 Python 分配接口、能力查询、schema 1/2 recipe 中使用同一个 `model` 标识。具名模型转换为既有的明确 profile/backend 选择，完整图仍由对应参数后端核验。普通力场选择保留原生库语义，研究模型按明确范围选择。

```python
from island.forcefields.assignment import assign_polymer_parameters
from rdkit import Chem

assigned = assign_polymer_parameters(
    Chem.MolFromSmiles("FC(F)(F)OC(F)(F)F"),
    "opls", model="black2017-pfpe-model3-v1",
)
print(assigned.model)
```

模型目录包含 39 个当前描述，记录力场家族、实际字段、后端、profile、电荷方法、化学范围、证据级别、参考和默认长程精度。完成分配后，`model` 还包含实际源文件哈希与可移植的身份 SHA。已安装 profile 的文件清单在分配前逐项核对。PFPE、叔氨基甲酸酯、磷酸酯离子、硅模型等提供具体适用范围；Br···O 接触和环氧–硫醇研究扭转等已知物理误差保留在相关说明中。

```bash
python -m island.forcefields.models list
python -m island.forcefields.models describe opls --model black2017-pfpe-model3-v1
python -m island.forcefields.models doctor gaff2 --charge gasteiger \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

`doctor` 执行模块/程序发现，完整的化学和引擎检查由预检与实际运行完成。它分别报告分配和模拟依赖，PFPE 分配入口独立于 EMC。量化电荷和 LigParGen/BOSS 沿用各自已有的运行依赖。

预检和实际参数分配共用 `recipe_model.assignment_options()`。预检、直接赋参和 recipe 结果比较同一个绑定来源的 `model` 记录。反应配方的最终 assignment 同样记录所选模型，并与反应参数库的源文件哈希核对。

新任务的 `field/execution.json` 绑定模型、源文件、温压、步长、采样设置和 PPPM 精度等有效设置，并受 field checkpoint 校验。每个后续 MD 段记录该绑定的 SHA。恢复时重新生成并比较设置，模型描述或默认数值设置改变会被识别；新任务丢失绑定文件也会报错。

新 PFPE 任务默认 PPPM 为 `1e-6`，其他当前模型默认 `1e-5`。`md.kspace_accuracy` 支持显式覆盖，需为零到一之间的有限数。当前积分器为普通 Verlet，固化阶段采用已有反应库协议；运行绑定的数值范围标注为固化后 recipe 模拟段。更完整的积分、约束及温压阶段属于 J159。

旧配方的默认序列化结构保留，`model` 作为输入别名转换为已有 profile/backend 字段，未指定的新增精度选项从 payload 中省略。历史任务继续原先 `1e-5` 设置，并报告 `legacy_execution_binding=true`。PFPE 通过独立结果子类添加模型记录，原有 `pfpe.py` 和参数表保持字节一致，使此前按其源码指纹绑定的任务可以继续。既有模型、程序、参数或检查点变化的拒绝规则继续适用。

本阶段验证结果如下。

| 检查 | 结果和范围 |
|---|---|
| 相关回归 | 267 项通过，含 J155 专项 26 项；两个警告来自上游 RadonPy |
| 独立安装 | 新建 venv，从包依赖安装，unset PYTHONPATH/EMC_ROOT 后使用 site-packages 中的 ISLAND；pip check 通过 |
| 四力场与 PFPE 新任务 | 5/5 通过预检、直接分配、实际装盒、NVT/NPT/生产、暂停恢复和结果复用 |
| 数值参数传递 | 对同一装盒坐标重分配，对比质量、原子、全部键/角/proper/improper 行和原生 style/coeff/特殊非键命令，逐项一致 |
| 旧任务迁移 | 用 `4206e3d` 的 src 真正创建 GAFF、GAFF2、PCFF、OPLS、PFPE 的 NVT 检查点，新版 5/5 继续完成，原 NVT restart 哈希保留 |
| 参考交联入口 | 四类力场各自的参考环氧–胺配方均完成 2 次交联、25% 环氧转化、后续 MD 与恢复，模型记录与预检一致 |
| 数值设置 | 新 PFPE 各阶段实际脚本为 PPPM `1e-6`，旧 PFPE 继续 `1e-5`；设置变更及新绑定缺失有拒绝测试 |
| CLI 与静态检查 | 模型目录、doctor、PFPE probe 实际运行通过，Ruff、格式和差异检查通过 |

回归集覆盖完整图/立体化学、缓存、recipe、平衡、片段、硅网络语义、J154 与 PFPE。初次回归发现两个测试问题，旧派发测试的替身直接返回 graph/string，需更新为带来源记录的结果替身；新测试缺少 describe_model 导入。修正后的完整回归通过。随后为交联结果追加统一模型记录，并在最终安装代码上另运行四类真实交联配方。

独立环境为 Python 3.11、RDKit 2024.9.6、NumPy 2.4.6、SciPy 1.17.1、emc-pypi 2026.11.19、radonpy-pypi 0.2.11；完整 freeze 和安装日志在证据目录。LAMMPS、PACKMOL 使用显式外部可执行文件并记录哈希。新有限体系每阶段 20 步、0.1 fs，共 6 fs，只验证调用链和恢复。交联案例的最终 MD 采用同样短时设置，网络贯通维数按各自结果记录。密度、构象布居和材料性质仍需独立资格试验。

此次工作完善了接口、来源一致性和运行控制。历史 982+34 的参数覆盖数字沿用原有统计。跨模型自动推荐、任意模型拼接、PCFF/OPLS 自定义前体推广以及物性资格分别由后续阶段推进。39 个目录项保留各自证据范围，实际体系须完整分配通过。

复现可以在仓库根目录进行。

```bash
python -m venv /tmp/island-j155-env
PIP_CONFIG_FILE=/dev/null /tmp/island-j155-env/bin/python -m pip install \
  '.[epoxy,dev]' rdkit==2024.9.6 radonpy-pypi==0.2.11
mkdir -p /tmp/island-j155-legacy
git archive 4206e3d src | tar -x -C /tmp/island-j155-legacy
env -u PYTHONPATH -u EMC_ROOT /tmp/island-j155-env/bin/python \
  scripts/check_j155_entrypoints.py --output /tmp/island-j155-check \
  --lammps /path/to/lmp --packmol /path/to/packmol \
  --legacy-source /tmp/island-j155-legacy/src
env -u PYTHONPATH -u EMC_ROOT /tmp/island-j155-env/bin/python \
  scripts/check_j155_networks.py --output /tmp/island-j155-networks \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

输出目录使用新路径。当前用法和统一配置见 [用户入口](current_model_workflow.md)。证据中的安装源和执行文件按哈希固定，其他环境重跑需记录实际版本。

[证据目录](evidence/phase_4j155/) 保留新任务、旧任务恢复、四类交联、安装环境、CLI 输出、回归及静态检查。完整外部参数库从原生归档中省略，省略路径和哈希逐项记录，所选系统的原生数据/系数、反应库、日志、轨迹和 restart 保留。代码/用户文档与本报告/实验数据分别提交。
