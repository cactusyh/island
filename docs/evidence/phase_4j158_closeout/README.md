J158 收尾试验

执行源码为 `9ae7460`。`summary.json` 汇总三种操作。真实 PE DP100 的有限链 recipe 使用 `packmol_timeout_seconds: null` 完成装箱和独立审计，并在同一目录复用装箱检查点。`fit-replay.json` 记录对原面板 258 次尝试的尺寸证据重放。`cancellation.json` 记录使用本地进程代替 PACKMOL 的 SIGINT 测试，进程组停止并保留失败目录和日志。

两项规模复测仅将每次 PACKMOL 的预算由 300 秒改为 600 秒。新旧 PACKMOL 输入、所有逐链 XYZ 和引擎摘要一致。`scale-10944-raw.tar.gz` 保留通过的盒子和审核，`scale-100320-raw.tar.gz` 保留超时记录。Python RSS 未包含引擎子进程。该证据未测量压密、平衡或物性。

从 `9ae7460` 的工作树复测时，先解包 J158 对应的旧规模试跑归档，再从当前证据目录读取 `closeout-scale.py`。三项参数分别为旧试跑目录、新输出目录和 PACKMOL 路径。核验归档可在仓库根目录运行：

```bash
PYTHONPATH=src:. python scripts/archive_j157.py docs/evidence/phase_4j158_closeout
```
