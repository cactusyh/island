# J120 后 OPLS 扩充策略：研究证据

日期：2026-11-30。对应 [研究报告](../../opls_expansion_strategy_after_j120.md)。这是文献调研及既有证据分析，没有新参数或新的 MD/QM 计算。

- `retrieval-receipts.json`：本轮检索和下载回执，含时间、URL、可用时的响应哈希以及失败信息。部分检索回执还含摘要。
- `selected-source-evidence.json`：支持关键论点的全文选段、摘要或书目信息。全文下载成功不表示其所有补充数据已获得。
- `manifest.json`：上述两个归档文件的 SHA-256 和代码基线。

回执中的 `file` 是研究临时目录内的原始响应名，不代表该文件随此目录归档。原始响应本轮保存在 `/tmp/island-opls-research-current/`；此目录只保存回执和选段，远端内容后续可能变化。

`pi_si_pmc` 虽然 HTTP 请求成功，响应类型是 `text/html`，并非所需的 ZIP。MDPI 补充材料请求返回 403；不能据此声称已取得、检查或导入聚酰亚胺拓扑参数。TAFFI 本轮只有原论文书目信息和综述中的介绍；TPU 比较只有摘要；OPLS/2020 完整补充参数未获得。报告明确区分这些证据范围。

项目覆盖数和 QM/MM 对照来自仓库阶段归档，见 `docs/phase_4j117.md`、`docs/phase_4j118.md`、`docs/phase_4j119.md`、`docs/phase_4j120.md` 及 `docs/opls_coverage_roadmap_after_j115.md`。本轮不重新运行固定面板，也不将后台任务状态推断为物性验收通过。

校验：在本目录执行下列命令。

```bash
python - <<'PY'
import hashlib, json
from pathlib import Path
for name, expected in json.loads(Path('manifest.json').read_text())['files'].items():
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == expected, name
print('Research evidence hashes verified.')
PY
```
