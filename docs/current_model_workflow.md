当前材料建模与力场入口

用户提供材料组成、PSMILES、链长和端基，选择力场及必要的模型/电荷方法，随后通过同一 recipe 完成预检、装箱、分配和周期 MD。当前支持范围和后续任务见 [开发状态与规划](development_status_and_plan_2026-12-03.md)，本阶段验证见 [J155](phase_4j155.md)。

安装并检查环境可以使用以下命令。实际原生 MD 另需可执行的 LAMMPS 和 PACKMOL。

```bash
python -m pip install '.[epoxy]' radonpy-pypi==0.2.11 rdkit==2024.9.6
python -m island.forcefields.models list
python -m island.forcefields.models doctor gaff2 --charge gasteiger \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

`doctor` 发现 Python 模块和可执行文件，报告分配与模拟所需依赖是否找到。实际引擎功能、源文件版本与化学范围由后续预检和运行核验。量化电荷方法还依赖对应 Psi4 等计算环境，LigParGen/BOSS 需要其既有显式来源配置。

有限链可显式选择 `conformation.method: graph_templates`，并在 `polymer.stereoregularity` 中声明混合重复单元的多中心 CIP 模式。见 [J157 补完验收](phase_4j157_completion.md)和[字段与示例](j157_stereoregularity.md)。这类初始构象仍需后续装箱、最小化和平衡。

有限链的初始最小化可显式设置预算和力门槛，压密前后可加入恒密度保温及温度窗口检查。旧配方默认行为保持兼容，温度检查通过不代表统计平稳或物性合格。见[制备协议与暂停恢复](j159_preparation_protocol.md)。

四类力场使用同一套 `forcefield` 配置。

| 选择 | JSON 配置示例 |
|---|---|
| GAFF | `{"name":"gaff","charge":"gasteiger"}` |
| GAFF2 | `{"name":"gaff2","charge":"gasteiger"}` |
| PCFF 原生库 | `{"name":"pcff"}` |
| PCFF 聚合物分型配置 | `{"name":"pcff","model":"pcff-polymer-v2"}` |
| OPLS 原生库 | `{"name":"opls"}` |
| OPLS 来源域配置 | `{"name":"opls","model":"opls-source-domains-v1"}` |
| PFPE 最终 Model #3 | `{"name":"opls","model":"black2017-pfpe-model3-v1"}` |

`model` 是显式选择完整模型的入口。现有 `profile`、`backend` 和 `field_dir` 调用继续可用，已安装配置会校验清单中的源文件。具名模型与另行指定的源目录冲突时会报错。GAFF/GAFF2 的电荷方法继续由用户明确声明。普通 `opls`/`pcff` 保留原生库选择，专项与研究模型由用户显式指定。

例如 PFPE 和叔氨基甲酸酯分别有完整的源身份和局部适用范围。同一体系的模型必须覆盖所有实际组分及连接，混合不同专项模型需要进一步的兼容性验证。结构适用域的文字说明用于模型选择，实际图上的完整分配决定参数是否闭合。研究模型的已知物理误差与证据等级保留在描述和报告中。

```bash
python -m island.forcefields.models describe opls \
  --model opls-tertiary-carbamate-research-v1
python -m island.forcefields.models describe opls \
  --model black2017-pfpe-model3-v1
```

下面是显式端基、同一公共入口的短程 PFPE 示例，`md` 时间用于流程核验。

```json
{
  "architecture": "homopolymer",
  "polymer": {
    "repeat_units": {"A": "*OC(F)(F)C(F)(F)*"},
    "dp": 3,
    "end_groups": ["*C(F)(F)F", "*F"]
  },
  "chains": 2,
  "density_g_cm3": 0.3,
  "forcefield": {"name": "opls", "model": "black2017-pfpe-model3-v1"},
  "md": {
    "timestep_fs": 0.1,
    "nvt_steps": 20,
    "npt_steps": 20,
    "production_steps": 20,
    "sample_every": 10,
    "segment_steps": 20
  }
}
```

```bash
python -m island.workflows.recipe /path/to/recipe.json /tmp/island-preflight --preflight
python -m island.workflows.recipe /path/to/recipe.json /tmp/island-md \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

预检目录使用新路径，MD 目录可通过相同配方恢复。Schema 2 的多组分和反应输入也使用相同的 `forcefield` 配置，其架构与化学反应限制继续由 recipe 验证。

直接分配和能力查询使用同一模型选择。

```python
from rdkit import Chem
from island.forcefields.assignment import assign_polymer_parameters

assigned = assign_polymer_parameters(
    Chem.MolFromSmiles("FC(F)(F)OC(F)(F)F"),
    "opls", model="black2017-pfpe-model3-v1",
)
print(assigned.model["id"])
print(assigned.model["source_sha256"])
print(assigned.model["identity_sha256"])
```

```bash
python -m island.forcefields.capabilities probe opls \
  --repeat '*OC(F)(F)C(F)(F)*' --dp 3 \
  --head-end-group '*C(F)(F)F' --tail-end-group '*F' \
  --model black2017-pfpe-model3-v1
```

新运行在 `field/execution.json` 保存实际模型、源文件哈希、温压、步长和长程精度等设置。每段 MD 记录该设置文件的身份。恢复时重新核对模型和有效设置，删除新运行的绑定文件也会被识别。`md.kspace_accuracy` 可以显式设置为零和一之间的有限数值。

新 PFPE recipe 默认 PPPM 精度为 `1e-6`，其他当前模型默认 `1e-5`。旧运行保留原先 `1e-5` 设置，通过 `legacy_execution_binding` 标记。积分器仍是当前 recipe 的普通 Verlet，反应固化阶段沿用已有反应库协议。扩展积分、约束、退火与压缩协议属于 J159。密度、汽化焓和材料物性资格由独立试验记录。

`capabilities baseline docs/evidence` 保留历史 repeat-unit 数据；当前完整图统计优先读取已完成的 J156 基准，并返回对应模型身份、参数来源哈希和输入合同。固定集使用 H 封端 DP4，PCFF/OPLS 是该基准明确选择的扩展模型，不能视作原生库的覆盖率。仅有旧证据目录时返回显式标记来源的 J149 数据；存在但不完整或来源绑定冲突的 J156 记录会报错。历史统计和专项研究面板保留各自分母。
