# J144：两个高频连接缺项的可选择研究模型

新增 `pcff-benzyl-ester-research-v1` 和 `opls-aryl-formamide-research-v1`。它们分别继承 J141 PCFF 和 J140 OPLS，必须由用户明确选择；默认字段没有改变。两项均标记为参数类比，不能称为原始 PCFF/OPLS 文献参数或定量物性验证完成。

PCFF 将 `c-c-o_2-c_1` 的末端 `c` 替为 `cp`，补苄基酯的 **O–烷基碳** 旋转，保留源 proper 及非零 middle-bond/torsion 交叉项（−5.4350）。没有混用另一条 C(=O)–O 旋转参数。OPLS 从原生 N-烷基甲酰胺明确迁移一个 `c3a-n3am0-c3o-h1` 四元组，参照原生 N-芳基乙酰胺同样的 Fourier 系数。电荷、LJ、1–4、其他数值项和分型保持不变。安装器核对父字段哈希及被引用源行；缺失的其他相互作用仍报错。

四个扩展片段在父模型中均缺项，新配置下均通过完整图分配、净电荷、原生力、25 fs NVT、原子重排和有限差分。三个控制片段在父/新模型均通过。有限差分最大误差小于 2.6×10⁻⁵ kcal mol⁻¹ Å⁻¹，重排能量误差小于 1.1×10⁻¹³ kcal/mol。

另外独立计算四条 B3LYP-D3BJ/def2-SVP 曲线，每条 6 个角度。几何来自受约束 MMFF 准备，比较同坐标 QM/MM 单点相对能量，**不是 QM 松弛势垒**。没有用这批结果拟合参数。

| 模型 | 同坐标相对能量 RMSE，kcal/mol |
|---|---:|
| OPLS 甲酰苯胺 | 1.171 |
| OPLS 对甲基甲酰苯胺 | 1.176 |
| PCFF 乙酸苄酯 | 0.842 |
| PCFF 丙酸苄酯 | 0.811 |

这些误差支持继续研究，不足以证明构象布居、液体物性或任意聚合物适用。含氟醚、氨基甲酸端基以及其他 N/S 连接仍有独立缺项，不使用普通醚增量或零扭转批量补齐。完整 982+34 回归单独记录，不由目标片段成功数推算覆盖率。

复现：`scripts/prepare_j144_junctions.py` 准备曲线；`scripts/qm_torsion_scan.py` 执行带哈希几何的量化任务；`scripts.compare_j117_qm.compare(..., family="pcff")` 现在也支持原生 Class-II 气相能量；`scripts/check_j144_junctions.py` 执行父/新模型配对检查。D3 程序需加入 PATH。归档的首轮环境配置遗漏 dftd3 后已修正 PATH 并完整重跑，比较只使用全部收敛的第二轮。

逐项原生结果、字段溯源、QM 对照及原始几何/原生输入见 `evidence/phase_4j144/`。测试：J143/J144 共 4 项通过。

## 完整覆盖回归

完整运行 2,032 项（两个字段 × 982 固定输入与 34 挑战输入），没有删除失败项。与 J142 同环境首轮比较，逐项检查化学输入、端基、DP、种子和后端时限一致。总任务时限 180 s，后端时限 30 s，两个 worker；没有延长失败项时限。

| 字段 | 固定集：之前 → 本轮 | 挑战集：之前 → 本轮 | 成功变失败 |
|---|---:|---:|---:|
| PCFF | 920 → 938 / 982（95.52%） | 31 → 31 / 34 | 0 |
| OPLS | 694 → 701 / 982（71.38%） | 27 → 27 / 34 | 0 |

PCFF 新增 18 个成功图，OPLS 新增 7 个。全部新增项的父字段诊断均包含本阶段对应的扭转缺项；没有将嵌入或超时恢复计为参数提升。PI876、PI925、PI935 的 PCFF 不同遍历曾报告多个候选四元组，本轮完整图通过；不能据此宣称那些未显式迁移的独立四元组也已普遍覆盖。历史 OPLS 696 的其他环境/控制结果不替换本次配对基线 694。

固定集剩余失败：PCFF 为电荷增量 21、分型 11、扭转 10、超时 1、几何 1；OPLS 为分型 180、扭转 55、电荷增量 45、角 13、图构建 5、超时 1、几何 1。类别表示首先暴露的问题，不能当作全部缺项清单。982 集不含 Si，硅覆盖仍需独立面板。

`large-results.jsonl.gz` 保存全部结果及失败诊断；`large-inputs.json.gz` 保存输入、字段/程序哈希和时限；`large-summary.json`、`large-transitions.json.gz` 保存计数与全部增减项。`four-field-coverage.json` 与 J143 的 GAFF/GAFF2 结果合并，并核对全部输入身份。GAFF 是无坐标分配，EMC 入口包含构象生成，故统计的是各入口成功率；完整面板没有进行 MD 或物性验证。J147 的新磷阴离子配置没有在这个面板上重测，不能直接将本表标为 J147 配置覆盖率。

```sh
python scripts/benchmark_final_graphs.py --pcff-field work/pcff --opls-field work/opls --graph-only --workers 2 --timeout 180 --backend-timeout 30 --out work/large
python scripts/compare_j144_coverage.py docs/evidence/phase_4j142/large-results.jsonl.gz work/large/results.jsonl.gz work/transitions.json
python scripts/summarize_j143_coverage.py work/large/results.jsonl.gz docs/evidence/phase_4j143/gaff-results.jsonl.gz work/four-field-coverage.json
```
