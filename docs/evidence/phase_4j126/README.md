# J126 复现记录

本目录对应实现提交 `60b09c6`。运行时使用该版本的 island、受哈希校验的 EMC 2024 OPLS-AA 数据、Packmol 和具备 Ewald、PPPM、CVFF improper 的 LAMMPS。独立 Psi4 环境需有 RDKit、Psi4、DFT-D3 可执行文件。`PYTHONPATH` 应包含仓库根目录及 island 的可导入环境。将下例中的 `$work` 指向新建工作目录，`$qm_python` 指向 Psi4 环境中的 Python，设置 `ISLAND_ASSIGNMENT_LAMMPS` 和 `ISLAND_PACKMOL` 为对应可执行文件。

## 电荷

`esp.tar.gz` 包含七个中性分子的坐标、格点、ESP、固定电荷和增量设计矩阵，以及实际 Psi4 日志。每个子目录的 `fit.json` 记录该单分子独立拟合的诊断结果。安装使用的八个共享系数在 `charge-fit.json`。下面从原始观测重建联合拟合。也可以先逐一执行 `"$qm_python" scripts/fit_j126_charges.py sm "$work/new-esp/sm"`，对其余六个标识执行相同命令，再联合拟合。

```bash
ev=docs/evidence/phase_4j126
mkdir -p "$work/esp" "$work/j117"
tar -xf "$ev/esp.tar.gz" -C "$work/esp"
python scripts/fit_j126_charges.py joint "$work/esp"
python -m island.forcefields.emc_profiles opls-imide-research-v1 "$work/field"
```

## 构象、最终图和 MD

`j117-comparison.json` 逐点保留旧 QM 构象上的同几何能量、MM 约束松弛结果及来源哈希。`holdout-manifest.json` 指定两个新取代物各四个角度。`holdout-qm.tar.gz` 保留对此实际执行的单点输入、输出和几何。`holdout-comparison.json` 为同几何 MM 比较。`checks.json` 给出独立 improper 能量复算、扰动氮原子的力梯度、原子重排以及两套 MD 的完成和续算证据。`native-validation.tar.gz` 保留可直接交给 LAMMPS 的验证体系、能量、MD 参数和热力学输出。

```bash
tar -xf docs/evidence/phase_4j117/qm.tar.gz -C "$work/j117"
python scripts/compare_j117_qm.py "$work/j117" "$work/j117-mm" --profile opls-imide-research-v1
"$qm_python" scripts/qm_torsion_scan.py --manifest "$ev/holdout-manifest.json" --out "$work/holdout" --workers 1 --timeout 180
python scripts/compare_j117_qm.py "$work/holdout" "$work/holdout-mm" --profile opls-imide-research-v1
python scripts/validate_j126.py "$work/native"
```

`architecture-probes.json` 保存三个额外的已连接图。可将每一行交给 `scripts/benchmark_final_graphs.py` 使用的 `island.forcefields.chemical_gaps.input_graph(row)`，再调用 `assign_polymer_parameters(graph, "opls", field_dir=...)`。有限交联图使用已指定的成键位点。

`j117-geometry.json` 比较 N 面外位移、羰基和氮的两类接点键长。可直接使用上一节生成的 J117 MM 输出，也可解开 `j117-mm.tar.gz`，将 `j117-comparison.json` 放入该工作目录并命名为 `comparison.json`，再运行以下命令。

```bash
python "$ev/compare_geometry.py" "$work/j117" "$work/j117-mm"
```

## 配对覆盖与回归

`panel.jsonl.gz` 包含成功和失败的每个 DP4 图、实际端基、分型计数或后端诊断。`panel-summary.json` 按历史分类汇总，只计入固定面板的 261 个酰亚胺输入。汇总时复核输入、成功案例的参数哈希、立体化学，以及 N-烷基与 N-芳基类型数是否与独立图分析一致。逐案例运行时间、临时路径与压缩时间戳随环境变化。

```bash
python scripts/replay_j126_imides.py "$work/field" "$work/panel.jsonl.gz" --workers 6
python scripts/replay_j126_imides.py "$work/field" "$work/panel.jsonl.gz" --summarize-only
python -m pytest -q tests/test_phase_4j{116,117,122,123,124,125,126}.py
```

上述七个回归模块最终共 125 项通过，见 [回归记录](regression.txt)。可在本目录执行 `sha256sum -c SHA256SUMS` 核对数据。
