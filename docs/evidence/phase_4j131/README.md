# 复核 J131

从仓库根目录运行。需要 RDKit、RadonPy、EMC、LAMMPS、Packmol，进行 J128 晶体重建还需要 gemmi。为脚本指定实际的 LAMMPS 和 Packmol 路径。J131 的三个 OPLS 源文件指纹记录在 `profile.json` 的 `installed` 字段。

```sh
export PYTHONPATH="$PWD/src:$PWD:$PYTHONPATH"
export ISLAND_ASSIGNMENT_LAMMPS="$(command -v lmp)"
export ISLAND_PACKMOL="$(command -v packmol)"
python -m island.forcefields.emc_profiles opls-polymer-research-j131 work/final-field
python scripts/replay_j129_bridge.py work/final-field work/final-panel --workers 6
python scripts/summarize_j131_release.py work/archived-coverage.json
python scripts/validate_j131_matrix.py work/matrix
python scripts/check_j131_periodicity.py work/matrix work/periodic
python scripts/compare_j131_polyjarvis.py work/upstream --checkout "$ISLAND_POLYJARVIS_CHECKOUT" --emc-root "$EMC_ROOT"
python scripts/replay_j131_reference_recipes.py work/upstream/reference.json work/paired-recipes
```

`network/finite` 来自 J97 四份 DGEBA 与两份 PACM、种子 2026 的 stage-0003。`network/winding` 来自 J103 `epoxy-pcff` 种子 41 的 stage-0004。JSON 含反应事件、源状态指纹、统计和 NPZ 指纹。NPZ 保留相同原子顺序的坐标及正交盒。矩阵脚本校验哈希并从前体重放成键；每种力场独立构建反应库。普通聚合物同一行的四个力场读取同一份已装箱结构。

`native.tar.gz` 保留初始数据、力场系数、逐原子力、能量分项、动力学终点、NPT 热力学轨迹、三嵌段配方的原生断点终值以及上游日志。完整面板 `panel/results.jsonl.gz` 逐行记录固定输入及独立挑战集。`coverage.json` 只计入完整批次；PI1047 的两个独立重跑保存在 `panel/pi1047-controls.jsonl.gz`。`tests.txt` 为最终合并后的 67 项回归测试结果。
