统一力场比较基准

J156 将不同历史输入转换为带明确合同的面板，并在冻结的源代码、参数库和上游程序下重测。每条记录保留原始结构、DP、端基、模型、随机种子、源指纹、失败位置和耗时。MD 与物性状态保持各自证据等级。

当前面板由 1,077 条 DP3 记录、982 条 H 封端 DP4 记录、34 个挑战图、611 个上游公开成功库组合、Si/P/PFPE/氨基甲酸酯专项以及 24 个预先指定的新图组成。原始 RadonPy CSV 和 PolyJarvis 两份公开 JSONL 逐例核对，匹配输入映射及成功组合。不同 DP、端基、UA 与全原子库保留独立分母。

四类比较使用以下合同。

| 合同 | 比较内容 |
|---|---|
| RadonPy 同图分配 | ISLAND `assign_radonpy` 与直接调用原生 RadonPy，使用同一显式氢图、Gasteiger 电荷和原生参数库；逐项比较参数 JSON |
| EMC 源库同图比较 | 当前选定配置与原生发行源库，通过同一 ISLAND 完整图适配器比较参数闭合；记录各自实际模型 |
| PolyJarvis 公开成功复验 | 原作者 `build_cell` 与 ISLAND repeat 兼容路径，使用同一原生源库、DP4、两条链、密度 0.9、种子 2026 |
| 专项与新图 | 按明确的完整模型分配，保留已参与开发与新图角色；逐项记录支持和失败 |

源库同图比较考察参数库/适配器组合，上游软件行为另由原作者程序直接复验。PolyJarvis 兼容路径保留其 E/Z 省略和 UA 端基约定，同时另列不涉及 E/Z 省略的成功数；这不是逐坐标构型核验。新图面板核对与纳入本次登记的历史图是否相同，化学基团与原力场训练数据的独立性仍需另行研究。

输入原始数据采用固定版本。

- RadonPy 数据来自 `c9d52bcafc05c1083acb593895e9573868538961/data/PI1070.csv`。
- PolyJarvis 数据和构建器来自 `c9fbfcccf617e59a89bda75bc4b166c6426ed4e8`。
- 原始数据放在显式 `--upstream` 根目录，分别保持 `radonpy/data/PI1070.csv` 和 `polyjarvis/docs/ff_coverage_sweep/arm0.jsonl`、`arm1.jsonl` 的相对路径。
- `--polyjarvis-checkout` 提供原作者字段补丁和构建器，安装器校验对应文件 SHA。

```bash
python -m pip install '.[benchmark]'
python -m island.benchmarks prepare /tmp/island-benchmark \
  --upstream /path/to/pinned-data \
  --polyjarvis-checkout /path/to/pinned-PolyJarvis
python -m island.benchmarks run /tmp/island-benchmark --workers 8
python -m island.benchmarks report /tmp/island-benchmark
```

`prepare` 使用新目录，冻结 ISLAND、RadonPy 代码和 EMC 程序/字段，生成不可变输入清单。`--panels` 可以明确选择命名面板，`--limit` 用于小规模软件检查，其实际分母进入记录。默认整项时限 180 秒、单次 EMC 后端时限 30 秒。

`run` 每项使用独立进程，保存原生数据、参数和日志。超时会清理派生进程，并保留已经完成的比较臂。再次执行校验冻结来源、Python 可执行文件、RDKit/NumPy/SciPy/psutil 版本和结果校验和后继续，既有失败与超时保留。未完成的旧尝试移到 `interrupted/` 后重新执行，旧尝试的部分成功不进入新结果。并发控制器锁定同一输出目录。恢复使用原目录；这些冻结运行目录不支持直接搬移后续跑。

汇总器要求所有声明任务都有记录，拒绝重复、缺失、改变输入或改变模型源的结果。输出包括分面板/模型的成功集合、原生参考的新增和退步、参数一致性、失败位置及按唯一图数排序的缺项。诊断只覆盖后端已报告的问题，后续补项可能暴露其他缺失。

完整面板可以归档为便于审查的结果、逐面板原生记录和文件校验清单，同时生成与 J143/J149 相同输入的历史变化表：

```bash
python scripts/archive_j156.py /tmp/island-benchmark /path/to/new-evidence-directory
```

该归档要求完整的历史比较分母，并逐项检查成功记录引用的原生参数/数据文件哈希。实际执行的 ISLAND 源码快照随证据保存，汇总程序另记哈希。外部完整参数库和依赖安装树保留在本地冻结运行目录，不随证据重新分发；来源文件哈希保存在 manifest 中。GAFF/GAFF2 同图比较只执行无坐标参数分配，OPLS/PCFF 完整图入口还包含其必要的构象与导出步骤，不能将两类耗时直接视作算法速度排名。固定时间预算内的超时保留为运行失败。

本基准的分配与构建结果需结合各自合同解释。整个模拟盒的稳定 MD、充分采样与物性准确性由后续独立验证阶段记录。
