# J149：OPLS 原生化学类的受限分型扩展

可选 `opls-source-domains-v1` 继承 J147；仅改变 `.top` 分型规则，数值参数 `.prm` 与原生残基 `.define` 同父配置逐字节一致。扩展中性饱和五/六/七元环胺的 N、邻位 C/H，饱和碳环上的外接酮与烷基酯；显式保留烷基二硫化物的源类型。没有补零扭转、均摊电荷或把缺项改成通配符。

完整 982+34 OPLS 面板按原 180 s 总时限、30 s 后端时限运行，4 个 worker。固定集 **706/982（71.89%）**，挑战 **27/34**；相对 J144 的 701/982 新增 5 个成功图，无成功变失败。新增为 PI145、PI300、PI340、PI378、PI379，原先均首先失败于分型。原来的几何失败与超时仍保留。

分型失败由 180 降至 170，但不是 10 个全部成功：部分图继续暴露电荷或扭转缺项。固定集剩余 276 个失败：分型 170、扭转 58、电荷增量 47、角 13、图构建 5、超时 1、几何 1。同一图可同时报告多种缺项，类别计数存在重叠，不能相加作为失败分母。研究模型的覆盖提升不能外推为任意环胺的构象或液体物性正确。

19 个片段分别用父/新配置运行，共 38 项。5 个环胺和3个环烷基羰基模型由失败变为通过完整分配、有限力与25 fs NVT。二甲基、二乙基、二异丙基二硫化物在父配置已成功，是控制而不是新增覆盖。新模型仍拒绝所测吗啉连接、内酰胺、质子化环胺、二芳基二硫化物与含氟醚。四个代表片段通过原子重排和有限差分。七项测试通过，包含不改变数值表、源分子电荷一致性及范围外失败。

```sh
python -m island.forcefields.emc_profiles opls-source-domains-v1 work/field
python scripts/check_j149_domains.py work/check
python scripts/benchmark_final_graphs.py --pcff-field work/pcff --opls-field work/field --fields opls --graph-only --workers 4 --timeout 180 --backend-timeout 30 --out work/large
```

`evidence/phase_4j149/opls-results.jsonl.gz` 是本轮全部 1016 项。`combined-results.jsonl.gz` 明确合并 J144 未改变的 PCFF 历史结果，`four-field-coverage.json` 另引用 J143 GAFF/GAFF2；**没有重测 PCFF/GAFF，也没有将其冒称为本轮新测**。来源清单、哈希、字段指纹、完整诊断与逐项变化均归档。
