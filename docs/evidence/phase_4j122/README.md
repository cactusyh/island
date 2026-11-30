# J122 可复现证据

对应 [J122 阶段说明](../../phase_4j122.md)。本阶段新增 `opls-polymer-v9` 的未取代中性吡啶；不扩大到取代吡啶聚合物或声称物性已验证。

- `native-checks.json`、`native.tar.gz`：原始源扭转函数的独立能量核对、力梯度/重排检查、PE DP3 与吡啶的 150 fs 混合体系流程和续跑证据。
- `chemical-probe-matrix.json`、`probe.tar.gz`、`probe-comparison.json`：同一 43 项探针由 15 项完整分配变为 16 项，唯一变化是吡啶。
- `tests.log`：19 项源值、边界、回归和入口测试通过。
- `pyridine-candidate-results.json`、`executed-pyridine-candidate.py`：探索期曾尝试甲基/乙基/丙基吡啶，均在完整成键参数检查时失败；这些取代候选未发布。脚本保留实际执行时的临时路径，需要按本地环境调整路径才能重放。它不是公共 profile 安装器。
- `panel-resume-record.json`：完整面板从 4 个工作进程调整为 8 个。先停止调度父进程，等待原有子进程写完，再复用相同输入的已完成结果；未改变参数、种子或超时。
- `panel-summary.json`、`panel.tar.gz`：新的完整 982+34 面板及原始输入、输出。
- `final-gap-matrix.json.gz`：由新的完整面板重建的化学缺项矩阵，绑定 v9 参数哈希和本轮结果来源。
- `paired-controls.json`、`controls.tar.gz`：相对 J117 的输入/逐项结果比较；若出现状态或类型计数变化，对 v8/v9 使用同代码、同 30 秒后端超时重新运行。主面板后端超时为 15 秒，J117 为 30 秒，保留这一差异，不将原始两次运行冒称为完全相同运行条件。

`manifest.json` 绑定归档文件及实现提交；`verify.py` 检查本目录的哈希。没有把失败候选或独立源函数对照当作 QM/实验验证。未进行真实 BOSS 参数化。

最终固定面板 473/982，挑战集 25/34，与历史逐项成功状态/成功案例类型计数一致。改变案例数为零，因此没有触发额外的配对重跑；`paired-controls.json` 如实保留空记录。

重放完整面板（需要安装 EMC；这里只执行 OPLS，历史脚本仍要求传入 PCFF 字段目录用于来源记录）：

```bash
PYTHONPATH=.:src python scripts/benchmark_final_graphs.py \
  --fields opls --graph-only --opls-field /path/to/opls-v9 \
  --pcff-field /path/to/emc/field --out work/j122-panel \
  --workers 8 --timeout 120 --backend-timeout 15
PYTHONPATH=.:src python scripts/validate_j122_controls.py \
  work/j122-panel/results.jsonl.gz work/j122-controls
python docs/evidence/phase_4j122/verify.py
```
