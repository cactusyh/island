# J121 证据

本目录保存 J121 的 OPLS 化学缺项矩阵和可复现探针结果。J121 建立了“完整最终图—结构环境—后端报告缺项”的审计层，**没有将任何未完整验证的候选参数安装到生产 profile**。

- `chemical-probe-matrix.json`：43 个预先声明探针（控制、开发、留出、边界），使用 `opls-polymer-v8` 原生参数分配。
- `fixed982-gap-matrix.json.gz`：从 J117 归档的 982 个固定完整图和 34 个挑战图重建的结构矩阵。
- `ocf3-candidate-result.json`：三氟甲氧基候选的负面证据。原子行 983–986 可以读取，但只添加这些行以及临时类型后仍缺少成套键合项；候选从未安装或作为覆盖率发布。
- `manifest.json`：来源提交、文件哈希和运行限制。

矩阵中的结构标签是重叠共现，不能相加，也不能证明该结构导致失败。EMC 后端没有报告站点时，报告保留 `localization: not_reported`；后端错误是顺序依赖的，修复第一项后可能暴露下一项，因此 `missing_inventory_complete` 对失败保持 `false`。

复现：

```bash
source /tmp/j98env
PYTHONPATH=.:$PYTHONPATH python scripts/audit_opls_chemical_gaps.py probe \
  examples/validation/opls_chemical_environments_j121.json /path/to/opls-polymer-v8 \
  work/j121-probe --workers 4 --timeout 15
PYTHONPATH=.:$PYTHONPATH python scripts/audit_opls_chemical_gaps.py replay \
  docs/evidence/phase_4j117/panel.tar.gz work/j121-fixed.json --member results.jsonl.gz
```

环境来源是实验节点上的 EMC 2026.11.19 安装和固定参数源；本目录不复制授权软件。43 个探针的运行结果是 **15/43 完整分配成功**。这不是总体覆盖率或物性准确率。
