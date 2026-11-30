# J117：酰亚胺受限试点与量化参考流程

分支 `codex/j117-opls-imide-validation`，实现 `fb60401`。本阶段没有补全 N-取代聚酰亚胺，不能将其作为 261 个失败输入的修复声明。

新增可选 `opls-polymer-v8`：将固定原始 251–259 号酰亚胺原子模型、原生 IMID 电荷增量及键合参数迁移至饱和五元环 N–H 酰亚胺。两个 alpha 碳必须饱和，外部取代为 H 或饱和 C；不接收 N-甲基、N-芳基、芳香稠合、马来酰亚胺、六元环或 alpha-F 环境。相对 v7，`.prm` 字节不变；只新增明确的环分型规则。

N 电荷 −0.49、N–H 中 H 为 +0.37、羰基 C/O 为 +0.42/−0.42；alpha C 为 `0.06−0.06×nH`。这属于有来源的有限迁移，凝聚态准确性尚未建立。

最终专项 12 项测试通过，覆盖源电荷、原子重排、明确负例、原数值参数不变及旧模型保持。琥珀酰亚胺和甲基琥珀酰亚胺通过有限差分/重排数值检查；含 N–H 酰亚胺的 `*CC1C(CC*)C(=O)NC1=O` DP2 低聚物完成短程周期 MD 和续跑对照。它不是通常所指的 N-芳基聚酰亚胺。

新增 `scripts/qm_torsion_scan.py`，执行隔离的 Psi4 约束几何优化，记录方法、固定扭转、最终角度、能量、优化结构、源输入哈希及失败/超时。计算不自动生成或安装力场参数。已启动 B3LYP-D3BJ/def2-SVP 下非环 N–H、非环 N-甲基与 N-苯基邻苯二甲酰亚胺共 21 个约束点；完整面板对照也在运行。最终结果将单独归档，当前不能视为完成科学验收。

```bash
PYTHONPATH=.:src python -m pytest tests/test_phase_4j117.py -q
PYTHONPATH=.:src python scripts/validate_j117.py work/j117-native
PYTHONPATH=.:src python scripts/qm_torsion_scan.py \
  --manifest /path/to/requests.json --out work/j117-qm --workers 3 --timeout 1200
```

每个量化请求包含 `name`、完整 `smiles`、四个零起始 RDKit `torsion` 原子编号、`angle_deg` 和 Psi4 `method`。本流程限中性闭壳层分子；失败点保留且不插值填补。该初步扫描不是全构象全局最低能搜索，也不是液体/聚合物物性验证。
