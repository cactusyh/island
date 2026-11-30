# J123 可复现证据

对应 [阶段报告](../../phase_4j123.md)。代码提交 `db70324`（分型与模型、数值/覆盖工具）及 `65902c0`（避免重叠构象的 QM 筛查输入、约束零能量舍入处理）。OPLS 数值库没有在两次实现提交之间改变。

本阶段明确区分 `opls-polymer-v10` 的原生来源分型迁移和 `opls-junction-research-v1` 的两项扭转类比。后者不是标准 OPLS 对应环境的直接来源参数，没有做参数拟合，物性验证状态始终为 `not_established`。

## 文件内容

- `v10-profile.json`、`research-profile.json`：源哈希、供体原文、适用范围、类比身份。研究 profile 清单由当前实现重新生成，数值文件哈希与完整面板一致；早期试装清单继承的旧 `bonded_terms_changed` 标志已在实现中纠正。
- `panel-v10.tar.gz`、`panel-research.tar.gz` 及各自 `*-summary.json`：两份完整 982+34 面板，含输入、逐案结果、日志及来源记录。后端超时均为 30 秒、外层上限 150 秒。未改变 DP4、H 封端、种子或输入定义。
- `imide-remaining.json`：绑定历史结构标签与本轮输入/结果，261 个含 N-取代酰亚胺的固定输入在两个新模型下仍全部失败。
- `panel-v10-resume.json`：v10 调度从两个 worker 调整为六个；只停止调度器，待已有 worker 写完结果后，按同一任务身份续跑。研究面板使用六个 worker。
- `paired-controls.json`、`controls.tar.gz`：前者是保留输入、状态、参数哈希及原始记录哈希的精简审阅副本；完整未删减报告位于归档的 `controls/comparison.json`。与 J122 历史结果逐项比较，所有成功状态或成功案例类型计数变化的输入，都用当前相同代码、30 秒后端超时重跑 v9。历史 J122 原运行使用 15 秒，不能忽略这一差别。
- `architecture-matrix.json`、`architecture-probes.tar.gz`：15 个显式探针，11 个完整分配、4 个负例失败。架构包含具体 AABB 嵌段、支链和有限交联图。开发与架构探针共享局部骨架，不能冒称骨架独立的物性留出验证。
- `native-checks.json`、`native.tar.gz`：两项扭转函数的独立能量核对、羰基 C 有限差分、全原子重排、缩醛数值检查和两份 150 fs 周期 MD/续算。没有把短程执行当作平衡或材料性质验证。
- `tests.log`：49 项相关回归测试通过。`qm-tests.log`：新增几何哈希/原子顺序、协议分组和约束舍入检查，4 项专项测试通过（其中两项与前者重叠）。
- `qm-rigid.tar.gz`、`qm-rigid-comparison.json`：16 点刚性扫描及同几何 MM 对照。刚性旋转产生严重接触，不能将其巨大整体误差直接归因于新增扭转。
- `scan-contact-audit.json`：包含 1–4 对在内、排除 1–2/1–3 的最短非键距离。刚性集最短约 0.788 Å；受限 MM 松弛后最短约 2.457 Å。这个几何检查不是物性验证。
- `prepared-geometries.tar.gz`、`qm-prepared.tar.gz`、`qm-prepared-comparison.json`：固定扫描角、放松其余自由度的 MM 最小值及对应 QM 单点能。几何以哈希及原子身份/顺序绑定，检查角度偏差、残余力和收敛条件；**不是 QM 松弛势垒**。比较保持全精度 QM 坐标，没有把约束能计入物理能量。
- `interrupted-qm-pilot.json`、`interrupted-qm-pilot.tar.gz`：未完成的 QM 约束优化尝试；两个点中止，十四个点未启动，没有计为验证通过。
- `initial-tests.log`、`corrected-tests.log`、`exploratory-attempts.tar.gz`：保留开发时的负面结果。缩酮正例预期被实际缺项否定，改为必须失败的负例；独立能量检查脚本的注释解析、五系数格式及奇数项二面角方向经纠正后重跑。探索期芳香酰胺类比未发布，探索结果不能代替最终面板。初轮 MM 准备中一个点因零约束能的约 −4.4×10⁻¹² 舍入值触发严格非负检查，修正容差后完整重跑了 16 点，并加入拒绝实质负值/非有限值的回归测试。

## 复现

需可用的原生 EMC、LAMMPS、PACKMOL、RDKit；QM 还需 Psi4。保留已配置的运行环境，工作目录均须是新目录。下列命令从仓库根目录执行：

```bash
python -m island.forcefields.emc_profiles opls-polymer-v10 work/opls-v10
python -m island.forcefields.emc_profiles opls-junction-research-v1 work/opls-research
PYTHONPATH=.:$PYTHONPATH python -m pytest -q \
  tests/test_phase_4j123.py tests/test_phase_4j122.py tests/test_phase_4j121.py
PYTHONPATH=.:$PYTHONPATH python scripts/validate_j123.py work/j123-native
PYTHONPATH=.:$PYTHONPATH python scripts/audit_opls_chemical_gaps.py probe \
  examples/validation/opls_junction_environments_j123.json \
  work/opls-research work/j123-probes --timeout 30
```

完整图面板分别执行；历史脚本即便只运行 OPLS，仍要求传入 PCFF 来源目录用于记录：

```bash
PYTHONPATH=.:$PYTHONPATH python scripts/benchmark_final_graphs.py \
  --fields opls --graph-only --opls-field work/opls-v10 \
  --pcff-field /path/to/emc/field --out work/j123-v10-panel \
  --workers 6 --timeout 150 --backend-timeout 30
PYTHONPATH=.:$PYTHONPATH python scripts/benchmark_final_graphs.py \
  --fields opls --graph-only --opls-field work/opls-research \
  --pcff-field /path/to/emc/field --out work/j123-research-panel \
  --workers 6 --timeout 150 --backend-timeout 30
PYTHONPATH=.:$PYTHONPATH python scripts/validate_j123_controls.py \
  work/j123-v10-panel/results.jsonl.gz \
  work/j123-research-panel/results.jsonl.gz work/j123-controls
```

QM 筛查与改进后的几何协议；必须先查看准备结果是否完整，不能跳过失败点再报告完整扫描。准备脚本在当前工作目录下生成新的绝对路径及哈希绑定，不要直接复用归档中指向原机器 `/tmp` 的路径：

```bash
PYTHONPATH=.:$PYTHONPATH python scripts/qm_torsion_scan.py \
  --manifest examples/validation/aryl_junctions_qm_screen_j123.json \
  --out work/j123-rigid --workers 2 --timeout 180
PYTHONPATH=.:$PYTHONPATH python scripts/compare_j117_qm.py \
  work/j123-rigid work/j123-rigid-comparison --profile opls-junction-research-v1
PYTHONPATH=.:$PYTHONPATH python scripts/prepare_j123_qm.py \
  work/j123-rigid work/j123-rigid-comparison work/j123-prepared --workers 2
PYTHONPATH=.:$PYTHONPATH python scripts/qm_torsion_scan.py \
  --manifest work/j123-prepared/manifest.json \
  --out work/j123-prepared-qm --workers 2 --timeout 180
PYTHONPATH=.:$PYTHONPATH python scripts/compare_j117_qm.py \
  work/j123-prepared-qm work/j123-prepared-comparison --profile opls-junction-research-v1
python docs/evidence/phase_4j123/verify.py
```

`manifest.json` 绑定归档哈希、实现提交、模型身份及最终统计；校验哈希不等同于重新运行科学验证。


## 最终统计

来源型 v10 为 **474/982**，研究型为 **494/982**；挑战集均为 **25/34**。21 个改变案例的 v9 对照均仍失败，两个新模型均无历史成功输入退步。来源型只新增 PI540；研究型再增加 20 项。两套模型的差别及研究资格限制不能合并成一个“标准 OPLS 覆盖率”。

两轮 QM 各 16 点均完成 SCF 及同几何能量对照。固定角度 MM 松弛后的 QM/MM 相对能量 RMSE 为二苯甲酮 **1.7822**、苯基苯甲酸酯 **2.9974 kcal/mol**；不是 QM 松弛扫描或经过拟合/物性验证的模型。`qm-prepared-comparison.json` 中 `relaxed_points=0` 表示比较器没有再次松弛 QM 单点几何；先前的 16 个受限 MM 松弛在 `prepared-geometries.tar.gz` 中单独完整记录。
