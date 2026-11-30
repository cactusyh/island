# J121：OPLS 化学缺项矩阵与最终图上下文审计

分支：`codex/j121-opls-chemical-gap-matrix`。基线为 J120 `003f1a8`。

本阶段将调研报告转化为可执行的缺项审计工具，并建立 43 个明确角色的探针集。工具重建完整最终图，记录端基、序列接点、支点、有限交联、立体化学和酰亚胺子族；它不会把重复单元回退图当成完整图，也不会从结构共现推断缺失参数。

新增：

- `island.forcefields.chemical_gaps`：解析后端明确报告的电荷增量、键、角、扭转和 improper 缺项；保存来源哈希、输入哈希、结构上下文及不完整清单状态。
- `scripts/audit_opls_chemical_gaps.py`：对已有归档进行只读重放，或对预先声明的探针执行有界原生分配。
- `polymer_context`：增加 N–H、N-烷基、N-芳基、环尺寸、稠合/不饱和酰亚胺，以及 OCF₃、吡啶、噻吩、酰胺等结构标签。
- `examples/validation/opls_chemical_environments_j121.json`：43 个探针，含 control/development/holdout/boundary 角色。

实际探针结果：`opls-polymer-v8` 完整分配 **15/43**。按重叠结构标签分组的结果包括：N-烷基酰亚胺 0/6、N-芳基酰亚胺 0/4、稠合酰亚胺 0/6、OCF₃ 芳醚 0/4、杂芳环 0/4；这些是重叠探针组，不是互斥类别，也不是预计收益。

固定归档重放保留了 J117 的原始结果：982 项固定图 **473/982**，挑战图 **25/34**。J121 没有改变这些数字。J121 的 43 项探针不是固定面板，不能用来声称覆盖率提升。

一个重要负面结果是 OCF₃：原始 OPLS 源中存在 983–986 号原子行，但在临时闭合类型后仍报告 `[o2tf:c4tf:f1tf]` 和 `[c3a:o2tf:c4tf:f1tf]` 键合项缺失。因此，原子行存在不等于完整 OCF₃ 模型。临时候选没有进入任何 profile，也没有使用猜测的键合系数。

J121 不拟合新参数，不修改既有 OPLS profile，不执行 QM 或凝聚态物性验证。下一阶段应优先：

1. 取得并核对 N-取代酰亚胺的完整来源模型，或在明确标注的研究 profile 中执行 QM/实验约束拟合；
2. 对吡啶/噻吩等杂芳环按位置、取代和连接扭转建立完整模型；
3. 对 OCF₃ 仅在获得完整来源或完成独立拟合后再发布；
4. 每次扩展均在同一固定面板、同一端基和独立留出集上重放，分别报告类型/参数分配、MD 可执行性和物性验证。

## 验证

```bash
ruff check src/island/forcefields/chemical_gaps.py src/island/forcefields/polymer_context.py scripts/audit_opls_chemical_gaps.py tests/test_phase_4j121.py scripts/benchmark_final_graphs.py
island_python=$(command -v python)
source /tmp/j98env
PYTHONPATH=.:$PYTHONPATH "$island_python" -m pytest -q tests/test_phase_4j121.py tests/test_phase_4j116.py tests/test_phase_4j117.py
```

结果：ruff 全部通过；三组测试 **44 passed**。J121 的覆盖结果仅限上述探针和固定归档，不能外推为广泛化学空间覆盖。
