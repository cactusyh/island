# J124 证据

- `panel.tar.gz`、`panel-summary.json`：完整 1016 项、DP4/H 封端输入与结果，30 秒后端、150 秒外层超时。
- `controls.tar.gz`、`paired-controls.json`：10 项改变案例的 v1 重跑，全部仍失败；无退步。
- `native.tar.gz`、`native-checks.json`：角能、末端力梯度、重排及 150 fs 周期 MD/续算。
- `qm.tar.gz`：14 个实际 Psi4 单点、几何、请求与输出。`qm-comparison.tar.gz` 和 JSON 保留同几何原生 MM 对照；`bending-analysis.json` 以每分子零弯曲构象为参照。
- `profile.json`：源与安装文件哈希、具体末端约定及研究身份。
- `tests.log`：J122、J123、J124 共 54 项回归通过。当前 shell 最初未加载已有 EMC 环境，测试曾在安装步骤报缺依赖；配置既有运行环境后通过，不是参数测试失败。

复现需 EMC、LAMMPS、PACKMOL、RDKit；QM 需 Psi4。设置 `ISLAND_ASSIGNMENT_LAMMPS`、`ISLAND_PACKMOL` 和 EMC 安装路径，以下从仓库根目录运行，输出目录必须不存在：

```bash
PYTHONPATH=.:$PYTHONPATH python -m pytest -q tests/test_phase_4j124.py tests/test_phase_4j123.py tests/test_phase_4j122.py
PYTHONPATH=.:$PYTHONPATH python scripts/validate_j124.py work/j124-native
PYTHONPATH=.:$PYTHONPATH python scripts/qm_torsion_scan.py --manifest work/j124-native/qm-input/manifest.json --out work/j124-qm --workers 2 --timeout 180
PYTHONPATH=.:$PYTHONPATH python scripts/compare_j117_qm.py work/j124-qm work/j124-comparison --profile opls-junction-research-v2
python scripts/analyze_j124_bending.py work/j124-comparison/comparison.json work/j124-analysis.json
python docs/evidence/phase_4j124/verify.py
```

完整面板复用 `scripts/benchmark_final_graphs.py` 的 J123 命令，改用 v2 安装目录；配对复用 `scripts/validate_j124_controls.py results.jsonl.gz work/controls`。归档含运行时绝对路径，重新生成输入可以绑定新路径；哈希检查不等于重新运行模拟。拟合脚本与新系数属于后续 J125，不混入本阶段。
