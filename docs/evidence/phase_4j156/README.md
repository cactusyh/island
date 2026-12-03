J156 完整基准复现证据

本目录对应 2,815 条输入记录、7,330 个模型任务。结果及限制见 [阶段报告](../../phase_4j156.md)。

- `manifest.json.gz`：输入、任务分母、模型、原始数据核对、依赖版本与冻结源码/外部字段 SHA。
- `results.jsonl.gz`、`summary.json.gz`、`history.json.gz`：全部逐例结果、比较集合/缺项排名和同输入历史变化。
- `*-native.tar.gz`：按面板保存原生数据、系数、日志和参数 JSON；`archive-members.json.gz` 是每个归档成员的大小与 SHA。
- `island-frozen-source.tar.gz`：实际执行的 ISLAND 源码；`postprocessing.json`、`source-binding.json` 区分冻结 worker 与历史元数据读取修正。
- `receipt.json`：归档时的结果/来源验证，15,636 个结果关联原生文件校验，以及实验文件 SHA。`files-sha256.json` 包含后补入的测试/分析文件。
- `native-size-controls.json`：原作者 PI821/PI822 PCFF 输出比声明链多出 32 个氢的原子数与质量分组证据。
- `resume.json`、`lock-check.json`：全部结果复用且不重写、并发运行拒绝的实际检查。
- `regression.log`、`tests-final.log`、`clean-native-regression.log`：89 项通过/6 项跳过、最终 J156 的 15 项通过、完整环境 J155 的 26 项通过。`native-*-regression.log` 保留精简环境缺 pandas 的失败。

外部完整 EMC 参数库和 RadonPy 安装目录不重新分发。复跑分配须重建 manifest 指定的版本和字段，并使用新的输出目录；冻结任务目录不能直接搬移续跑。公共流程见 [使用说明](../../benchmark_workflow.md)。仅重算统计可使用以下命令，无需运行 EMC 或 MD：

```python
import gzip
import json
from pathlib import Path
from island.benchmarks.report import summarize

root = Path("docs/evidence/phase_4j156")
with gzip.open(root / "manifest.json.gz", "rt") as stream:
    manifest = json.load(stream)
with gzip.open(root / "results.jsonl.gz", "rt") as stream:
    rows = [json.loads(line) for line in stream]
report = summarize(manifest, rows)
assert report["recorded_jobs"] == 7330 and report["complete"]
```

MD 和物性在主基准中均为未测；独立的短 MD 回归不构成覆盖面板的生产模拟或物性验收。
