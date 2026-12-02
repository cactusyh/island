# J154B：含氟醚来源与实际相互作用审计

分支 `codex/j154b-fluoro-ether-audit` 从已推送的 J154A `0ff2b49` 建立。本阶段没有安装新的数值模型；完整参数来源尚缺附件，不能把普通醚与全氟烷烃的拼接当作已验证的 PFPE 模型。

## 实际图与实现

原始 J153 `c4/o2e` 候选 19 个，加 8 个小分子/诊断对照，共 27 次原生追踪、独立源行查询及完整分配尝试。只有二甲醚对照通过分配、有限力及 25 fs NVT；19 个原始 DP4/H 端图仍全部失败。没有替换端基、改变分母或声称覆盖增加。

原生分型追踪器有一个真实缺陷：EMC 会为未匹配规则的原子写出 `type = >empty<`，旧实现仅检查记录数量，因此可能误报 `typed_complete=true`。现已检查此占位类型并列出 `untyped_sites`。本次 27 图中有 12 个存在空类型，包括全氟环醚、环状氨基甲酸酯以及 PI1112、PI1133、PI869、PI876、PI886、PI890、PI897、PI925、PI935、PI977。历史追踪的“完整分型”不能不经检查就沿用；完整分配失败结果本身没有改变。

新增 `opls_environment_audit.audit_interactions()`：

- 绑定追踪与 `.prm` SHA，验证原子索引、键端点及实际类型是否在 MASS 表中。
- 根据实际键图区分普通醚、直接连接含氟碳的醚、芳基侧，排除酯/碳酸酯氧。
- 枚举涉及 F/N/O 的全部不重复四原子 proper 路径，保留原始索引和稳定站点 ID，列出直接类型及完整等价类型在 `TORSION` / `TORSION_AUTO` 中的候选源行。
- **不实现 EMC 的选择优先级或全部自动匹配；无候选不等于原生引擎必定缺失，候选存在也不等于模型完整。**
- 保存三邻接中心和源 IMPROPER 行，但不把这些中心宣称为原生必需 improper。失败图没有完整原生导出时，proper/improper 的最终清单仍未建立。成功图的实际计数由完整分配检查提供。

因此，PI310 等不仅需要检查电荷增量，还必须核对 F–C–O–C 等内部 proper；对于部分环图，必须先修复原子分型。PI1133 的 N/O 连接和糖环、内酯等另属其他问题，不使用一个通用 `c4/o2e` 增量处理。

## 已阅读的 PFPE 文献

[Perfluoropolyethers: Development of an All-Atom Force Field for Molecular Simulations and Validation with New Experimental Vapor Pressures and Liquid Densities](https://doi.org/10.1021/acs.jpcb.7b00891)，2017。已从 [OSTI](https://www.osti.gov/servlets/purl/1480285) 获取并阅读全文；PDF SHA-256 为 `43378e6d45688d96e2a20d52153cbe1ad22df838663f064c2711d873c751d4ec`。

正文区分三个模型：初始 OPLS-AA 拼接模型；重新优化成键项的模型；进一步优化非键项的最终模型。正文指出部分初始模型的最低能扭转构象误差可达约 35°，并改变了含氟 C–O 键长和 C–O–C 角。最终模型的密度/汽化焓验证不能归给初始拼接模型，也不能直接归给 island。

完整参数分散于 SI Tables S1–S6：S1/S2 为初始模型，S3/S4 为更新后的成键参数，S5/S6 为最终非键参数。当前正文不足以恢复最终参数。通过 Crossref 核实了附件 DOI [10.1021/acs.jpcb.7b00891.s001](https://doi.org/10.1021/acs.jpcb.7b00891.s001)，对应 `jp7b00891_si_001.pdf`；出版商与 Figshare 访问均返回 403，另一个机构仓储超时。

**后续有据移植所需的精确材料是这个 SI 文件，而不是整批无关论文。** 即使取得附件，也需要区分全氟链、部分氟化链、芳基–OCF3、环醚以及端基；验证原子电荷、混合规则、1–4 缩放、proper 函数转换及适用域后，才能安装可选 profile。本阶段没有从图片或正文个别数值拼装参数。

## 验证与复现

新增 5 项测试与 J153/J154A 相关测试共 34 项通过，Ruff 通过。

```sh
python scripts/audit_opls_interactions.py docs/evidence/phase_4j154b/panel.json work/j154b
```

需要配置 RDKit、原生 EMC、LAMMPS。结果、源候选、原生日志、文献获取状态及校验值见 [证据目录](evidence/phase_4j154b/)。外部论文全文及完整力场库不重分发。当前阶段分支仅本地提交；随后从它创建 J154C 分支继续处理 N/O 与叔氨基甲酸酯。
