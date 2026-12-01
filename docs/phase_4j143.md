# J143：统一完整图覆盖统计

同一固定 982 输入和 34 个挑战输入，统计 GAFF、GAFF2、PCFF、OPLS 四个字段。GAFF 补测使用真实端基及离子混合图，分别独立调用 ISLAND 和原生 RadonPy，比对完整参数 JSON。没有把挑战集统一改成 H 端基。

| 字段 | 固定 982 | 挑战 34 | 独立原生一致性 |
|---|---:|---:|---|
| GAFF | 982 | 29 | 所有成功图参数逐项一致，失败状态一致 |
| GAFF2 | 982 | 29 | 同上 |
| PCFF J139 | 920 | 31 | 沿用 J142 原生 EMC 证据 |
| OPLS J140 | 694 | 27 | 沿用 J142 原生 EMC 证据 |

GAFF 电荷是 Gasteiger；RadonPy 允许经验角参数等内部回退，因此“原生一致”不代表全部来自精确参数表，也不代表 RESP/AM1-BCC 或物性精度。保留完整后台输出。PCFF/OPLS 结果复用已归档的同环境首轮数据，不将较新 RDKit 或延长超时的成功结果混入分母。含硅 22 图及混合元素 12 图仍是单独面板，见 J142。

`benchmark_gaff_native_graphs.py --challenges` 补齐真实挑战图和环境版本；`summarize_j143_coverage.py` 要求四字段各有完整 982+34、拒绝重复项及同 ID 不同端基/长度/化学输入的混算，未测原生对照以 null 表示，并按受影响图数排序缺失项。键的正反向只在 bond/angle/torsion 合并，电荷增量和 improper 保持方向。缺失项是后端已经报告的第一批问题；解决后可能暴露后续缺项。

证据：`evidence/phase_4j143/gaff-results.jsonl.gz`、`gaff-summary.json`、`gaff.log.gz`、`coverage.json`；EMC 原始输入为 `../phase_4j142/large-results.jsonl.gz`。这 4,064 个结果统计各实际分配入口的成功率。GAFF 比较无坐标图；EMC 入口在分配前还需生成构象，嵌入失败和超时也计入分母。因此不能将两者直接解释成纯参数表理论覆盖率，更不代表体相或 MD 成功率。

```sh
python scripts/benchmark_gaff_native_graphs.py work/gaff --challenges --workers 4
python scripts/summarize_j143_coverage.py docs/evidence/phase_4j142/large-results.jsonl.gz work/gaff/results.jsonl.gz work/coverage.json
pytest -q tests/test_phase_4j143.py
```
