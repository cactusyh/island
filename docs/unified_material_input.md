# 统一材料输入（schema 2）

普通聚合物与反应网络共用 `components`。每个组分提供 `name`、`count`，以及 **`smiles` 或 `polymer` 二选一**。加入 `reaction` 就将这些已构建的有限图作为固化前驱体；省略它则装箱并直接进入分子动力学。原有 schema 1 入口保持兼容。

```json
{
  "schema": 2,
  "forcefield": {"name": "gaff2", "charge": "gasteiger"},
  "density_g_cm3": 0.25,
  "seed": 173,
  "components": [
    {
      "name": "glycidyl-chain", "count": 2, "role": "epoxy",
      "polymer": {
        "repeat_units": {"A": "*CC(OCC1CO1)*"},
        "dp": 2,
        "end_groups": ["*C", "*C"]
      }
    },
    {"name": "diamine", "smiles": "NCCN", "role": "hardener"}
  ],
  "reaction": {"template": "epoxy_amine", "target": 0.25}
}
```

该示例实际包含四个环氧基和四个胺氢，当量比为 1。当量按照最终封端、接枝后的化学图统计，不能由组分分子数推断。`target` 是环氧基的目标转化分数；接触不足时仍可能提前停止，不能保证达到目标。

## 结构与配比

- `architecture` 位于每个聚合物组分内，支持 `homopolymer`（默认）、`block`、`branched`、`copolymer`。
- `polymer` 复用既有 `repeat_units`、`dp` / `blocks` / `sequence`、`branches`、连接点与立体化学设置。
- schema 2 要求显式给出 `end_groups`。`[null, null]` 表示选择氢封端；其他端基使用单连接点 SMILES。是否符合实际合成端基由材料定义决定。
- 组分可给出 `lengths` 或 `length_distribution: {"values": [...], "probabilities": [...]}`，此时省略 `polymer.dp/blocks/sequence`。给出 `sequence_probabilities` 可以生成随机共聚序列，必须声明 `architecture: "copolymer"`。
- 分布概率按**分子数**抽样；`count` 是实际分子数。当前不接受质量分数或直接指定目标 Mn/Mw/Đ 后反求整数分子数。
- `smiles` 表示一张已封端、闭壳层、连通分子图，可用于单体、交联剂、溶剂、添加剂。多种分子分别列为组分。
- 一个体系共用一套力场和电荷方法；任一组分缺项会使参数分配失败。

反应组分需显式声明角色：`epoxy` 只含支持的环氧反应位点，`hardener` 只含本模板的供氢位点，`reactive` 同时含两者，`inert` 不含本模板的反应位点。“惰性”仅对选定模板而言。角色与官能团不符会报错。当前模板为 `epoxy_amine`、`epoxy_thiol`：环氧识别限 CH2/CH 型三元环；胺供氢位点限带氢的中性 sp3 氮，不包含酰胺或苯胺型共轭氮；硫醇要求中性二价硫上的 S–H。这不是通用反应预测或动力学机理模型。

## 力场边界

| 使用场景 | GAFF / GAFF2 | PCFF / OPLS |
|---|---|---|
| 普通有限链、小分子及混合体系 | 使用指定电荷方法，逐体系检查参数 | 使用所选来源库，逐体系检查参数 |
| 任意已构建有限前驱体参与上述反应 | 完整反应图重分配，当前仅 Gasteiger | 仍需新增并验证局部反应参数库 |
| DGEBA/PACM 参考网络 | 支持 | PCFF、OPLS 均支持 |
| DGEBA/PETMP 参考网络 | 支持 | PCFF 支持；OPLS 可显式选择 `opls-epoxy-thiol-v1` 研究配置 |

新分型 profile 显式选择 `pcff-polymer-v2` 或 `opls-polymer-v3`。它们改善部分端基、酰胺、氨基甲酸酯和含硫/醚环境，不承诺覆盖任意结构。不要通过修改元素名称、取消电荷检查或补零参数来绕过缺项。

J113 另外提供 `opls-polymer-v4`，扩展部分硝基、N-芳基三级酰胺、环醚、支化烯烃和芳香含硫环境。它新增了有原始来源的电荷增量及硝基 α-H 类型，**会改变部分数值参数**，需显式选择并重新分配参数；不能用于续跑旧 profile 的检查点。较长硝基烷基链、三级酰亚胺和部分连接处仍缺参数。来源、覆盖统计与短程验证见 [J113 报告](phase_4j113.md)，可运行示例为 `examples/recipes/j113_nitrostyrene_opls.json`。

J114 提供 `opls-polymer-v5`，在 v4 基础上修复饱和脂肪腈的电荷增量及 α-C 的 LJ 参数。支持范围内的 PAN、α-甲基取代 PAN、PAN/PE 嵌段和含腈支链已进行短程周期模拟。它需要显式选择，重新分配参数并建立新的运行目录；芳香腈、苄基腈、共轭腈和部分多腈连接处仍不支持。见 [J114 报告](phase_4j114.md)、[相关工作分析](opls_coverage_research_j114.md)和 `examples/recipes/j114_*_opls.json`。这些示例是流程验证，不是材料生产计算的平衡方案。

J115 提供 `opls-polymer-v6`：在 v5 基础上区分六元碳芳环的单氟、二氟和六氟电荷模型，并补充两条有原始来源的芳环扭转。其他环位限 H 或饱和碳；三至五氟、杂芳环、稠环、混卤和 PTFE/PVDF 等不由本扩展自动覆盖。含氟均聚物、嵌段和支链的短程流程验证及明确边界见 [J115 报告](phase_4j115.md)，示例为 `examples/recipes/j115_*_opls.json`。

## 运行与核查

先查看化学组成，无需启动 EMC、PACKMOL 或 LAMMPS：

```bash
PYTHONPATH=src python -m island.workflows.material_input \
  examples/recipes/j112_reactive_block_gaff2.json > composition.json
```

运行构建、固化、参数分配和 MD：

```bash
PYTHONPATH=src python -m island.workflows.recipe \
  examples/recipes/j112_reactive_block_gaff2.json work/block-network \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

使用相同输入和输出目录重跑可从已校验的阶段继续。输入、源库、程序或检查点变化会被拒绝。schema 2 保存为规范化执行配方；原始组分与反应定义保存在其中的 `material`。

`material/composition.json` 保存逐分子图、立体化学、序列、DP、质量、随机种子和 SHA256，以及实际 Mn、Mw、Đ、官能团当量和计量允许的转化上限。这里的逐分子种子用于结构实现；实际构象/装箱种子以对应运行记录为准，PCFF/OPLS 参考网络保留既有单体构象构建路径。分子量统计同时给出全部分子、仅聚合物链和逐组分结果，避免把溶剂计入聚合物分散度。反应配方中的这些值描述固化前的前驱体，不表示固化后的网络分子量。非反应输入的 `donor_hydrogens` 使用胺模板作结构检查；反应输入则使用显式指定的模板。

有限体系的 `packing/site-map.json` 与反应体系的 `assignment/site-map.json` 可追溯每个原子的组分和前驱体身份。反应产物的参数、电荷和周期拓扑按实际化学图更新。分子内成环事件与前驱体之间的连接分别计数，停止条件依据已消耗的环氧基。

`examples/recipes/j112_*.json` 是短时流程验证示例；其中的低聚物、装箱密度和采样时长不能直接当作已平衡的材料模型。生产计算仍需设定适当尺寸、退火/平衡策略和独立重复。
