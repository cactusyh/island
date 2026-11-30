# J116：芳香溴与完整图上下文诊断

分支 `codex/j116-opls-context-and-bromides`；实现 `aa1c6a2`。前一轮调研和复现证据独立提交于 `228ce29`。

新增显式 profile `opls-polymer-v7`。单个独立苯环上恰有一个 Br，其余环位限 H 或饱和 C；两个不同芳环可分别携带 Br。原始原子行 729/730 给出 C/Br 电荷 +0.20/−0.20，Br σ=3.47 Å、ε=0.47 kcal/mol。新 `br1a` 类型保留独立来源和电荷增量；键角/原有扭转使用原生 Br 类，仅新增原始 165 `??-CA-CA-??` 的具体 `Br-CA-CA-CT` 实例，V₂=7.25。没有增加全局通配回退。

多溴、混卤、杂芳环、稠环及 OH 等范围外取代保持失败。旧 profile 均保留；不把烷基溴模型或碘的 tentative 条目替代本模型。

`polymer_context(graph)` 输出稳定 site ID、端基连接位置、重复单元来源、同类重复单元连接、异类序列接点、支点、交联点和官能团匹配。ChemicalGraph 利用现有 PolymerSpec 和构建器恢复来源；没有构建来源的通用图仍输出化学结构环境，架构位置标记为未知。失败报告新增此上下文，后端未明确给出位置时不伪造 source_sites。

端基回归表明 `*OC(=O)NCCCCC*` 的 H 封端产生氨基甲酸端基并缺原生电荷增量，起始甲基封端可成功。这是两种化学结构，不计入固定基准的收益。

## 验证结果

- 完整图 1,016/1,016 项运行完毕；固定面板 **473/982**，挑战集 **25/34**。
- 同代码 v6 对照确认 **1 项新增、0 项回退**：PI136 对溴苯乙烯。其余芳香溴输入仍受多取代或其他环境限制，没有预测其都会被修复。
- J116 最终专项 **21 passed**；联合回归中的既有 J107B/J111–J115 **179 项全部通过**。初次联合运行中一条新测试错误地要求在无可替换 H 的醚 O 上交联；修正测试连接为有可替换 H 的 C 后，重跑全部 21 项通过。保留最初失败日志，不将其删除或声称最初联合运行全绿。
- 溴苯、邻乙基溴苯通过原子排列与有限差分力检查；溴苯另与原始 165 公式独立比较扭转总能。
- 对溴苯乙烯均聚物、与 PE 的嵌段、溴代芳基支链，均完成周期建模、参数分配及短程 MD，并验证续跑结果一致。
- 每个 MD 案例仅 150 fs，仍为 `equilibrated="unmeasured"`，不是物性验证。
- Ruff 与 diff 检查通过。

```bash
PYTHONPATH=.:src python -m island.forcefields.emc_profiles opls-polymer-v7 work/j116-v7
PYTHONPATH=.:src python -m pytest tests/test_phase_4j116.py -q
PYTHONPATH=.:src python scripts/validate_j116.py work/j116-native
python docs/evidence/phase_4j116/verify.py
```

实际字段选择：`{"name":"opls","profile":"opls-polymer-v7"}`。原始结果、模型清单、数值/MD 产物、全部覆盖案例与校验清单见 [证据目录](evidence/phase_4j116/manifest.json)。覆盖和原生验证使用 RDKit 2024.09.6，pytest 使用 2026.03.6。
