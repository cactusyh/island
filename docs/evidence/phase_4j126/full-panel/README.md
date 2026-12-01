# J126 完整图覆盖补测

使用 `opls-imide-research-v1` 和 J126 发布提交 `b4557bd` 的代码。固定面板包含 982 条 H 封端的 DP4 输入。34 个独立挑战输入包含指定端基的 DP4 链以及三个小分子/离子组合。成功指在整个最终图上通过严格参数分配。全部输入均保留在分母内，包括构象生成失败和后端失败。

固定面板严格分配成功 **640/982**，挑战集 **25/34**。固定面板对比历史 J124 有 136 个新增成功、0 个退步。135 个新增成功位于本阶段定向验证的酰亚胺子集，另 1 个 PI250 在历史 J124 记录中因 ETKDG 失败。该输入在本次环境下使用与 J124 归档哈希相同的旧参数重新运行也成功。 [PI250 对照](pi250-j124-control.json)

## 数据来源

- [前序 261 条原始结果](../panel.jsonl.gz)为相同 J126 参数文件上已经执行的酰亚胺子集。
- [本次 755 条原始结果](supplement.jsonl.gz)包含其余 721 个固定输入及全部 34 个挑战输入。两份 JSON Lines 以 `(panel, id)` 唯一标识，两者无交集。
- [汇总](summary.json)保留原始结果文件和安装参数哈希、J124 历史结果与 J126 实测结果的逐项变化、元素分组、结构标签、挑战集明细、缺项诊断。元素与结构标签各自允许重叠，例如同一条链可以同时计入 N、O、F。各组比例反映带有该标签的整条输入能否分配。
- 分组使用 [J122 的固定结构标签](../../phase_4j122/final-gap-matrix.json.gz)。核对所有输入的 pSMILES/SMILES、端基、DP、随机种子、力场、分配入口，以及成功案例的参数哈希和严格分配标记。以上覆盖比例未对整批体系执行 MD 或测量材料性质。

## 复核与独立重跑

在仓库根目录，可用以下命令直接重算分子数。完整复跑可使用现有 benchmark；`--pcff-field` 供工具生成运行清单，需要指向一份可供 EMC 读取的 PCFF 字段目录。实际分配仅选择 OPLS，各原生后端调用的超时为 30 秒。

```python
import gzip
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

base = Path("docs/evidence/phase_4j126/full-panel")
report = json.loads((base / "summary.json").read_text())
counts = Counter()
seen = set()
for name, digest in report["result_files_sha256"].items():
    path = base / name
    assert sha256(path.read_bytes()).hexdigest() == digest
    with gzip.open(path, "rt") as stream:
        for row in map(json.loads, stream):
            key = row["panel"], row["id"]
            assert key not in seen
            seen.add(key)
            counts[row["panel"], "total"] += 1
            counts[row["panel"], "assigned"] += row["assigned"]
assert len(seen) == 1016
print(counts)
```

```bash
python -m island.forcefields.emc_profiles opls-imide-research-v1 "$work/opls"
python scripts/benchmark_final_graphs.py --fields opls --graph-only \
  --pcff-field "$pcff_field" --opls-field "$work/opls" --out "$work/coverage" \
  --backend-timeout 30 --timeout 150 --workers 6
```
