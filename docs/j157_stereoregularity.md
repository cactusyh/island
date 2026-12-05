J157：混合重复单元与多中心规整度

`polymer.stereoregularity` 为已解析的重复单元序列生成绝对 CIP 目标，随后沿用完整封端图上的立体化学检查。它可用于 schema 1 和 schema 2 的有限聚合物组件，且与 `tacticity`、`stereo_assignments` 互斥。原有单中心均聚物 `tacticity` 接口保持兼容。

[完整输入示例](../examples/validation/j157_mixed_stereo.json) 含 A/B 两种重复单元，每种两个中心：

```json
"stereoregularity": {
  "mode": "syndiotactic",
  "references": [["A", 2, "R"], ["A", 4, "S"], ["B", 2, "S"], ["B", 4, "R"]],
  "axis": "repeat_type",
  "coupling": "repeat",
  "seed": 18
}
```

`references` 的每项为重复单元标识、原始 PSMILES 原子索引、参考 R/S 标签。索引从零开始，包含占位符 `*` 的位置，但不能把占位符选为中心。标签指最终封端图上的绝对 CIP；指定原子必须在该最终图中可实现相应构型。分支改变已声明 CIP 时仍会拒绝。

省略 `references` 时从重复单元已指定的主链相关中心读取参考标签；未指定的潜在主链中心会报错。非手性间隔单元允许存在。显式提供 references 时仅控制列出的中心。

| 设置 | 行为 |
|---|---|
| `mode: isotactic` | 每个受控中心沿用其参考 CIP |
| `mode: syndiotactic` | 偶数相位沿用参考，奇数相位同时反转 R/S |
| `axis: chain` | 相位为全链重复单元索引，非手性间隔单元也计数 |
| `axis: repeat_type` | 每种重复单元各自按出现次数计相位 |
| `mode: atactic` | 按独立的规整度种子打乱参考／反转模式 |
| `coupling: repeat` | 同一重复单元中的受控中心共享反转决定；chain 轴共用一个随机通道，repeat_type 轴按单元类型分通道 |
| `coupling: independent` | 每个 `(单元类型, 原子索引)` 使用独立随机通道；轴只影响交替模式的相位 |
| `inverted_fraction` | 无规模式每个通道的反转份额，默认 0.5；反转数取 `floor(N × fraction + 0.5)`，然后打乱，不是逐位独立 Bernoulli 抽样 |
| `seed` | 规整度种子，默认 2026；与构象／装箱种子独立 |

这些模式描述声明的绝对 CIP 参考序列，不能自动解释为不同重复化学之间的 meso/racemo 二联体。不同取代基或端基可能改变 CIP 优先级，材料的物理规整度需要使用者明确对应关系。

Python 可使用 `from island.chemistry import StereoRegularity`，将该对象传给 `PolymerSpec`、`build_polymer_from_sequence` 或 `build_linear_polymer` 的 `stereoregularity` 参数。生成的显式目标和策略保存在构建器的 polymer metadata 中；recipe 保留原始策略。

局部模板构象使用最终图的立体标记并从三维坐标复核。更换构象种子不会重新抽取规整度序列。专项测试覆盖混合多中心的参考／交替模式、随机通道、schema 2 往返，以及不同 `PYTHONHASHSEED` 的独立进程从 recipe 重建图和坐标的一致性。

该示例是化学与构象验收输入；力场闭合、致密装箱、充分平衡和物性需要各自验证。长链固定面板仍按 [J157](phase_4j157.md) 的六类输入与两个种子报告，不能把小分子的独立进程重建测试当成所有长链的跨版本保证。
