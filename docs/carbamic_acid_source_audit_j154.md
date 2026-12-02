# J154：H 封端氨基甲酸的 OPLS 来源审查

本项从 J154C `620250c` 单独建立 `codex/j154-acid-source-review` 分支，保存来源核查与后续验收要求，不新增酸端数值参数。

目标是完整中性 `R–NH–C(=O)–OH` 或明确声明的其他 N 取代酸端。它不同于酯化氨基甲酸酯 `R–NH–C(=O)–OR'`、氨基甲酸根、碳酸单酯酸 `R–O–C(=O)–OH`。仅发现文献中的“carbamate”或“acid”字样，不能据此建立类型、电荷和全部成键参数。

**本轮已核查的来源仍不足以直接安装完整的 H 酸端 OPLS 模型。** 这是本次检索和参数审查的结果，不是宣称此类文献不存在。

## 来源与适用性

| 来源 | 实际核验范围 | 对目标酸端的结论 |
| --- | --- | --- |
| 本地 pinned BOSS/EMC OPLS 原始定义和参数表 | 查到 OH–C–N、N–C–OH–HO 的相关 proper；ETCA/MECA/PMCA 是酯化模型。native 分配仍缺 `c3oe/o2h` | 有相关成键项，不等于拥有完整酸端电荷/类型模型 |
| [GROMACS v2024.4 OPLS-AA](https://github.com/gromacs/gromacs/tree/v2024.4/share/top/oplsaa.ff) | 下载并校验 ffbonded、ffnonbonded、forcefield；有 carbamate/OH proper；混合规则 geometric，LJ/Coulomb 1–4 均 0.5 | 可独立核验部分源函数，未取得专门酸端 residue 和可迁移增量 |
| [Unveiling the Configurational Landscape of Carbamate](https://doi.org/10.1021/acs.jpca.3c02442) | 获取开放全文，阅读理论方法：Boc-carbamate 先用 OPLS-2005 做构象搜索，再做 DFT 和光谱对照 | 不是目标中性氨基甲酸的完整公开参数集；没有将 OPLS-2005 名称当作当前 EMC 参数来源 |
| [Solving Chemical Absorption Equilibria using Free Energy and Quantum Chemistry Calculations](https://doi.org/10.1021/acs.jctc.3c00144) | 获取开放全文，核查 MC 方法、分子种类与电荷：MDEA/MDEAH+ 使用 OPLS-AA 加 1.14×CM1A；另比较 GAFF/RESP | 针对其他分子种类的电荷模型；不能直接变成酸端原子类或 bond increment |
| [Computational Investigation of BMAA and Its Carbamate Adducts](https://doi.org/10.1021/acs.jcim.3c01195) | 获取开放全文，核查 Methods：蛋白 OPLS-AA/M，配体 LigParGen OPLS-AA/CM1A；未核验所有附件拓扑 | 属于完整配体建模路线，尚没有可直接映射到目标聚合物酸端的已核验类型/电荷表和增量 |
| [Dynamic Acid/Base Equilibrium in Single Component Switchable Ionic Liquids](https://doi.org/10.1021/acs.jpclett.6b00395) | 从 OSTI 获取作者稿，阅读反应类型和 classical MD 方法；作者使用量子计算得到几何/电荷及部分扭转，搭配 OPLS-AA | 本文主要反应涉及醇氧与 CO2 形成 alkyl-carbonate；其“acid”不是目标 N-连接酸端。附件也未成功获取，不能直接移植 |

检索中同时命中了代谢组学的 OPLS 统计分析等无关结果，未将其计为力场来源。现有 `island_ffref/opls/` 的 PEO 电荷、PolyParGen、离子液体和乙酸甲酯/磷酸酯材料也做了题名/关键词筛查，不作为专门酸端参数证据。源获取状态和内容 SHA 保存在 [来源记录](evidence/j154_acid_sources/source-decisions.json)，失败访问同样保留。

2016 年论文还引用两个真正涉及氨基甲酸化学的线索，题录已核对，未读取其完整参数附件：

- [Reversible Ionic Liquid Stabilized Carbamic Acids: A Pathway Toward Enhanced CO2 Capture](https://doi.org/10.1021/ie4018836)，2013。
- [A Computational Study of the Heats of Reaction of Substituted Monoethanolamine with CO2](https://doi.org/10.1021/jp1081627)，2011。

这些是结构稳定性或量子参考的后续线索，**尚不是已确认的完整 OPLS 参数来源**，不建议仅凭标题批量下载后直接填表。

## 电荷与增量的区别

LigParGen/CM1A、RESP 等给出的是指定分子的原子电荷。一个小分子的电荷表，即使电中性，也不自动给出可迁移到不同 DP、N 取代和端基的 bond increment 规则。采用这条路线必须保留具体图、质子化状态、电荷方法和外部参数版本，并验证与其 LJ/成键模型的组合，而不能替换掉 native 类型电荷后仍宣称是同一个 OPLS 模型。

J154C 的叔氨基甲酸酯重建有更具体的约束：原生定义明确声明 N 类型，源 N 电荷与两个已有 C–N 增量已确定，因此一个缺失增量可被唯一确定为零；该配置仍明确标注 research。对当前酸端，尚未核验对应 OH/O/H 的完整化学域、电荷及全部一致的相互作用，不能仅靠全分子电中性选择其中一种拼接方案。

本轮因此继续保留 J154A 的原始 12 个 H 端失败，以及 J154C 的 H 酸端负例。没有使用酸根参数替代中性酸，也没有自动酯化用户输入。

## 可执行的后续工作

酸端模型可按两个来源层级推进：

1. 若取得针对同一化学状态的完整文献参数：记录 DOI、附件版本、源行及哈希；明确原子类型、所有原子电荷、bond increment 推导或其不存在、LJ、bond/angle/proper/improper、混合规则和 1–4 项；先重现文献小分子，再迁移到聚合物端基。
2. 若没有该类来源：建立独立研究参数化任务。至少区分 NH2、N-烷基、N-芳基与 N,N-二烷基酸端；多构象量子电荷、偶极和 C–N/C–O 扭转需联合检查，包含未参与拟合的取代物与氢键构型。随后检查末端与内部酯模型衔接、不同 DP、原子重排、力梯度及短程动力学；最后才评估凝聚相性质。不能只优化一个缺失增量使程序退出零。

上述工作没有在本轮冒充为已完成拟合。当前未找到一篇已经核验、只待下载即可完整补齐酸端的文章。

## 当前真正需要的下载材料

含氟醚工作已找到更明确的来源缺口：2017 年 PFPE 论文的 **`jp7b00891_si_001.pdf`**，包含 Tables S1–S6，附件 DOI 为 [10.1021/acs.jpcb.7b00891.s001](https://doi.org/10.1021/acs.jpcb.7b00891.s001)。正文已经取得并阅读，附件访问为 403。这是继续 J154B 最有用的一份补充材料；其完整最终参数仍需逐项转换与复现，不能直接推广到所有部分氟化或芳基含氟醚。

酸端方面不要求用户猜测并下载大量论文。若有明确包含目标中性结构完整电荷和成键表的来源，再按上述验收要求核验；其余可继续用已有量子和参数化工作流研究。J154B、J154C 与本次来源审查均已在独立分支本地提交，本轮未推送。
