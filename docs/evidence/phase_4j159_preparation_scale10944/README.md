J159 制备协议 · 10,944 原子，种子 2026

固定协议、适用范围和三例比较见[汇总](../phase_4j159_preparation/README.md)。本例执行、端点审计、暂停恢复和重放通过；统计平稳、平衡及物性资格未通过本次短试验授予。

完整原始数据保存于仓库外共享目录，访问需要相应挂载权限。归档共 112,866,670 字节、207 个成员。已实际按索引拉取、重建并复核 10 个检查点，恢复后的 NPT 停止请求重放通过，未进入生产段；见 `restoration-proof.json`。

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_preparation_scale10944/external-evidence.json \
  /path/outside/repository/retrieved-scale10944
PYTHONPATH=src:. python scripts/restore_j159_scale.py \
  /path/outside/repository/retrieved-scale10944 \
  /path/outside/repository/restored-scale10944
```

运行源码和驱动冻结于 `cca782e`；默认 force 门槛未被设为强制，而温度窗口门槛为强制。恢复重放保持原协议，不改变这些条件。
