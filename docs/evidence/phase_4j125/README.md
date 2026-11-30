# J125 复现证据

实现 `8471bf9`；父阶段为 J124 `393f75a`。报告见 [phase_4j125.md](../../phase_4j125.md)。本目录是追加证据，不重写 J124 数据。原始 14 点 QM 位于 J124 的 `qm.tar.gz`，本阶段复用了该数据；另执行 14 点新的前瞻性取代物单点。

## 内容与资格

- `fit.json`：按完整 QM 坐标重算角度后的最终一参数残差拟合；训练 4 点，非拟合 8 个非零点。原始比较哈希、每点 QM 结果哈希、角色与预测全部保留。
- `fit-comparison.tar.gz`、`fit-comparison.json`、`prediction-check.json`：真正安装新参数后的同几何 MM 运行，14 点预测与原生执行一致。不是用拟合公式代替重新运行。
- `prospective-inputs.tar.gz`、`prospective-protocol.json`：冻结的模型文件哈希、系数、两个新取代物的完整输入、预设筛查阈值。
- `prospective-qm.tar.gz`、`prospective-comparison.tar.gz`、`prospective-assessment.json`：对甲基和邻氯取代物共 14 点 QM 原始输出及相同几何 MM 对照；阈值判定排除零参照。参数没有随此结果再拟合。这仍是同骨架小分子检验。
- `native.tar.gz`、`native-checks.json`：独立角能、N 位点力梯度、全原子重排、150 fs 周期 MD 及续算。该时长不能证明平衡或物性。
- `graphs.tar.gz`、`graph-checks.json`：J124 全部 10 个新增输入和 11 个新探针，18 个完整分配、3 个按预期拒绝；没有重复跑完整 982 面板。
- `profile.json`：新模型完整来源及拟合身份。`v2-current-profile.json`：当前代码重新安装的 J124 profile，仅限制说明文字较 J124 早期 native 清单有修正，数值和来源不变。
- `tests.log`：74 项相关测试通过；`tests-supplement.log`：增加冻结验证工具测试后 J125 的 22 项通过。两次合计 76 个不同测试，不能直接把日志行数相加。
- `initial-tests.log`：初次测试发现注释使用电荷类型 `c2na` 而非成键别名 `c2n`，以及早期历史清单限制文字不同。改为核对明确别名、所有系数/拓扑、来源与数值哈希；不是删除实际参数差异。
- `initial-native.tar.gz`：错误选择 PACKMOL 20.14.3 导致 `pbc` 关键词报错。改用此前验证使用的支持周期打包的安装后，在新目录完整重跑，见 `native.tar.gz` 的 runtime.json。
- `initial-qm.tar.gz`：初次新取代物运行缺少 PATH 中的 dftd3，全部失败。补全同一 radonpy 环境的可执行路径后，保持冻结输入和协议，在新目录重跑全部 14 点。失败没有计入有效参考。
- `exploratory-requested-angle-fit.*`：按请求角度拟合的旧探索版本/结果，未安装。最终角度来自实际 QM 坐标。
- `research-retrieval.json`：本轮外部读取成功/失败记录、内容哈希；`file` 字段是检索时本地缓存名，不是本目录分发的上游源码。
- `imide-remaining.json`：既有结构标签与 J124 完整面板对接，261 个 N-取代酰亚胺输入仍为 0 成功；不是 J125 全面板重跑。

## 复现

先检查归档哈希：

```bash
python docs/evidence/phase_4j124/verify.py
python docs/evidence/phase_4j125/verify.py
```

运行需 RDKit、EMC、LAMMPS，MD 需支持 `pbc` 的 PACKMOL，QM 需 Psi4 和 PATH 中的 dftd3；输出目录须不存在。保留源码根目录和 `src` 的 PYTHONPATH。以下 `work/j124-qm` 为 J124 归档解出的原始结果目录或重新计算结果；原始 `reference_comparison` 哈希对应归档 JSON：

```bash
PYTHONPATH=.:$PYTHONPATH python scripts/fit_j125_nitrile.py \
  docs/evidence/phase_4j124/qm-comparison.json work/j124-qm work/j125-fit.json
PYTHONPATH=.:$PYTHONPATH python scripts/compare_j117_qm.py \
  work/j124-qm work/j125-comparison --profile opls-nitrile-fit-v1
PYTHONPATH=.:$PYTHONPATH python scripts/check_j125_prediction.py \
  work/j125-fit.json work/j125-comparison/comparison.json work/j125-prediction.json
PYTHONPATH=.:$PYTHONPATH python scripts/prepare_j125_holdouts.py work/j125-prospective
PYTHONPATH=.:$PYTHONPATH python scripts/qm_torsion_scan.py \
  --manifest work/j125-prospective/input/manifest.json \
  --out work/j125-prospective-qm --workers 2 --timeout 180
PYTHONPATH=.:$PYTHONPATH python scripts/compare_j117_qm.py \
  work/j125-prospective-qm work/j125-prospective-comparison --profile opls-nitrile-fit-v1
PYTHONPATH=.:$PYTHONPATH python scripts/assess_j125_holdouts.py \
  work/j125-prospective-comparison/comparison.json work/j125-prospective/protocol.json \
  work/j125-prospective/input/manifest.json work/j125-prospective-assessment.json
PYTHONPATH=.:$PYTHONPATH python scripts/validate_j125.py work/j125-native
PYTHONPATH=.:$PYTHONPATH python scripts/validate_j125_graphs.py work/j125-graphs
PYTHONPATH=.:$PYTHONPATH python -m pytest -q tests/test_phase_4j125.py tests/test_phase_4j124.py tests/test_phase_4j123.py tests/test_phase_4j122.py
```

复用 J124 归档 QM 进行比较时，比较器读取归档中的结果和完整坐标，不会重新优化；重新运行 QM 时要生成新的路径绑定输入。新计算可能有数值/哈希差异，应建立新的比较和拟合记录，而不是伪造历史哈希。校验工具只能验证文件未改变；科学含义和限制由报告与原始输出共同决定。
