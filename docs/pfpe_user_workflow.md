# PFPE 参数分配和模拟

使用显式 `backend="pfpe"` 选择 Black 等人 2017 年论文的最终 Model #3：
[正文 DOI](https://doi.org/10.1021/acs.jpcb.7b00891)、
[作者参数 DOI](https://doi.org/10.5281/zenodo.583310)。
该入口采用 SI S3–S6 参数，独立于原有 EMC OPLS 参数库。

## Python 入口

```python
from island.forcefields.assignment import assign_polymer_parameters

assigned = assign_polymer_parameters(
    "*OC(F)(F)C(F)(F)*", "opls",
    backend="pfpe", dp=4,
    head_end_group="*C(F)(F)F", tail_end_group="*F",
)
```

这里两个端基是用户明确指定的化学组成。默认 H 封端不会被自动换成 F 或 CF3；
若实际生成的端基不在文献范围内，分配将失败。
已构建的 `MolecularSystem`、`ChemicalGraph`、`FinalChemicalGraph` 或 RDKit `Mol`
可直接作为第一个参数传入，此时不应再传入 DP 或端基。
小分子 SMILES 应先转换成 RDKit `Mol`，字符串入口仍遵循仓库既有 PSMILES 语义。

```python
from rdkit import Chem

zdol = Chem.MolFromSmiles("OCC(F)(F)OC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)CO")
assigned = assign_polymer_parameters(zdol, "opls", backend="pfpe")
```

返回值含 LAMMPS `data`、`parameters`、原始位点映射、参数文件哈希和来源记录。
保留已有坐标及立体化学检查；仅在缺少坐标时使用现有 ETKDG 入口。

## Recipe 入口

设置 `"forcefield": {"name": "opls", "backend": "pfpe"}`。
不能同时指定 EMC profile、field_dir、其他电荷方法或 fragment radius。
Schema 1 和 Schema 2 material 输入均可进入同一分配后端。

以下示例是小规模流程检查，每段仅 500 步、步长 0.1 fs，不是物性生产模拟：

- [均聚物](../examples/pfpe/homopolymer.json)
- [嵌段链](../examples/pfpe/block.json)
- [显式 CF3 支链](../examples/pfpe/branched.json)

```bash
python -m island.workflows.recipe examples/pfpe/block.json /tmp/pfpe-block \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

请使用真实的可执行文件路径；目录应为空或属于同一 recipe 的断点。
LAMMPS 需要 `fourier` dihedral、`lj/cut/coul/long` 和 PPPM 支持。
已验证版本为 LAMMPS 29 Aug 2024。

若自行写 LAMMPS 输入，先设置 `units real`、`atom_style full`，再
`read_data system.data`、`include system.params`，最后设置 `kspace_style pppm 1e-6`。
此导出文件不含 Coeffs sections，样式和系数全部在 parameters 中。
J155 起新 PFPE recipe 默认 PPPM 精度为 `1e-6`，旧任务恢复保留 `1e-5`。
实际积分和采样协议仍须按物性试验明确设置。统一模型入口也接受
`model="black2017-pfpe-model3-v1"`，见 [当前工作流](current_model_workflow.md)。

## 支持边界

支持由文献环境组成的中性、非环状、饱和 PFPE，以及明确的
`HO–CH2–CF2–O–...` Zdol 端基。线性、嵌段、接枝结构都必须逐项通过
完整图上的键、角和 proper 参数检查。源模型没有独立 improper 表，本入口不补造。

14 个原子环境、7 个具体键类、14 个角类和 15 个 proper 类不是任意组合许可。
例如连续四个 CF 碳产生的 `CF-CF-CF-CF` proper 在来源中缺失，仍然拒绝。
不支持芳基含氟醚、一般部分氟化醚、普通 H 封端、带电体系、同位素扩展、
环状 PFPE、交联反应 recipe 或混入未覆盖分子的体系。
已有 OPLS 的其他化学域应继续使用其既有后端；不能在此模型内自动拼接。

任意相位和 V0 常数均保留：`fourier` 的 n=0 项表达 V0/2，偶次谐波相位加 180°。
LJ 使用几何混合、12 Å 截断能量平移、无尾修正；LJ/Coulomb 的 1–4 缩放均为 0.5。
角度平衡值写成度，谐和力常数使用弧度制；作者 XML 确认 SI 的度⁻²表头不可按字面转换。

完整核验结果与尚未完成的物性验证见 [移植审查报告](phase_4j154b_pfpe_transfer.md)。
MD 跑通只表明短时数值可运行，不能据此认定密度、汽化焓或长链构象准确。
