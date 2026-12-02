# J154C：叔氨基甲酸酯研究配置与 N/O 内部缺项

从 J154B `542f56f` 建立分支 `codex/j154c-tertiary-carbamates`。新增可选配置 **`opls-tertiary-carbamate-research-v1`**，继承 `opls-source-domains-v1`。它是有明确来源约束的模型重建，未做新的量子拟合和凝聚相物性验收；普通 OPLS 入口不会自动选用它。

## 重建依据与限定

原生 `opls-aa.define` 明确声明了 `N(C(=O)(O))(~C)(C)` 使用 `n3am0`；对应 `.top` 规则 309 被较早的 v4 扩展与其他宽泛叔酰胺规则一起删除，以避免误分型酰亚胺。现有父配置因此把所测叔氨基甲酸酯 N 选成 `n3`。

另外，原生生成表存在 `c3oe/n3am1`、`c3oe/n3am2` 的零增量，却没有 `c3oe/n3am0`。源 residue 只有 ETCA、MECA、PMCA，没有明确的 N,N-二烷基氨基甲酸酯完整 residue。因此本次**没有把新增增量称为原表里找回的一行**。

重建使用 pinned BOSS 的 N 类 239（−0.14 e）、N 邻位碳类 243/245/246（CH3/CH2R/CHR2 分别 −0.11/−0.05/+0.01 e），以及 native `c4/n3am0 = +0.07/−0.07`。两个烷基–N 键已给 N 提供 −0.14 e，故要保持这套明确的源类电荷，剩余羰基 C–N 增量只能为 0/0。酯化氨基甲酸羰基/氧仍为源模型的 +0.51/−0.43/−0.33 e。

实现使用独立类型 `n3tc`，仅为它增加上述源类增量和推导出的零增量；其 LJ 从 native N 类原样复制，bond/angle/proper/improper 使用 `n3am0` 的原生等价映射。原有数值行保持不变，没有向全局 `c3oe/n3am0` 对加入宽泛兜底，也没有增加新的 proper/improper 系数。

适用范围：中性、非环状 O-烷基 N,N-二烷基氨基甲酸酯，N 邻位碳为 CH3/CH2R/CHR2，局部取代为饱和 C/H。H 酸端、带电 N、N-芳基、O-芳基、环状氨基甲酸酯、直接 N–C–O 半缩醛胺等不在范围内。远处的其他缺项仍会严格失败。来源强度低于已公开完整 residue 加物性验证的模型，manifest 明确保留 research 状态。

## 真实对照结果

同一 32 图面板分别运行父配置和新配置，共 64 次原生追踪与完整分配检查；成功者均做有限力与 50 × 0.5 fs NVT。

| 分组 | 图数 | 父配置通过 | 新配置通过 |
| --- | ---: | ---: | ---: |
| N,N-二烷基叔氨基甲酸酯小分子 | 6 | 0 | 6 |
| ETCA/MECA/PMCA/DMAM 源对照 | 4 | 4 | 4 |
| N/O、酸端、芳基、离子及环状负例 | 12 | 0 | 0 |
| DP1/2/4/6，保留原始 H 酸端 | 4 | 0 | 0 |
| 同一重复单元的显式单侧甲基端 | 4 | 0 | 4 |
| 所测嵌段和支链图 | 2 | 0 | 2 |
| 合计 | 32 | 4 | 16 |

新增 12 个通过输入来自明确的研究面板，不是原始固定集的新增通过数。重复单元为 `*OC(=O)N(C)CCCC*`，实际端基和序列见归档。H 酸端与甲基端是独立体系；没有覆盖原始失败。混入更短 N/O 距离的聚合物可能出现不同内部扭转问题，不能按此面板直接推断通过。

重建历史 982+34 图，共 1016 个输入，全部重建成功；用宽于本次精确分型范围的中性叔氨基甲酸酯 SMARTS 查询，未发现匹配图。它说明固定集没有覆盖这个新增测试域，**不是对新 profile 重跑了 1016 次原生分配**。本轮不更新历史 706/982 数值。

## proper / improper 与数值验证

三个新小分子完成原子重排及针对 N 原子的有限差分力检查。力梯度最大误差 `9.58e-6 kcal mol⁻¹ Å⁻¹`；最大重排力误差 `2.14e-14 kcal mol⁻¹ Å⁻¹`，能量分量误差 `1.03e-14 kcal mol⁻¹`。

从 GROMACS `v2024.4` 公共源码核对两个 carbamate proper：`CT–N–C–OS` 与 `CT–OS–C–N`。在 721 个角度上，对照 BOSS 302/304、实际 EMC 导出的 multi/harmonic 函数及 GROMACS RB 函数。显式处理 RB 的 `psi=phi−pi` 与 kJ/mol→kcal/mol 转换，最大差异小于 `9.57e-7 kcal/mol`，来自源表舍入。这是参数函数一致性检查，不能代替量子能量曲线验证。

新 profile 没有修改 native `IMPROPER` 表；所测成功模型的完整 native 导出没有单独的 improper 项（计数为零），其角度/二面角约束完全继承该 native OPLS 实现。不能据此主张任意 N/O 体系都不需要 improper，也没有为缺项补零或额外叠加平面约束。

初次私有 N 类型试验暴露 native 非键表仍需显式的该类型 self-pair，单靠 EQUIVALENCE 不足以完成导出；修正为原样复制 `n3am0` 的 sigma=3.25 Å、epsilon=0.17 kcal/mol 后才完成后续全检查。探索日志保留，正式面板使用最终数值配置。

## 尚未解决的 N/O 环境

吗啉、N-甲基吗啉和所测非环状氨基醚已经能够分型，真正缺失的是 N–C–C–O(ether) proper，例如 `[n3:c4n:c4oe:o2e]`。不是给碳再换个类型即可完成。BOSS 中存在用于氨基乙醇的 `NT–CT–CT–OH`（015），但 OH 与 ether O 的模型不同，不能直接当作此处的已验证来源；本轮核查的 GROMACS 表也未找到明确的 `NT–CT–CT–OS` 配对行。

含 N–C–O 的噁唑烷、苯并噁嗪和非环状半缩醛胺还缺混合环境电荷/分型；部分环状氨基甲酸酯包含未分型原子。它们继续失败并保留具体诊断。后续需独立的来源核验或 N/O 多构象电荷、扭转与环构象拟合，不能将本次叔氨基甲酸酯配置扩写为通用 N/O 模型。

## 使用与复现

```sh
python -m island.forcefields.emc_profiles opls-tertiary-carbamate-research-v1 work/field
python -m island.workflows.recipe examples/validation/tertiary_carbamate_opls.json work/preflight --preflight
python scripts/audit_opls_interactions.py docs/evidence/phase_4j154c/panel.json work/parent
python scripts/audit_opls_interactions.py docs/evidence/phase_4j154c/panel.json work/new --profile opls-tertiary-carbamate-research-v1
python scripts/check_j154c_numerics.py work/new/field work/numerical
python scripts/check_j154c_source_functions.py work/new/field /path/to/gromacs-v2024.4/ffbonded.itp work/source-functions.json
```

最后一个脚本校验 GROMACS 文件 SHA；下载路径和版本身份在证据目录的来源记录中。实际分配可通过 `assign_polymer_parameters(graph, "opls", field_dir=...)` 使用同一配置。示例明确指定了甲基端，不能拿来冒充原始 H 端。

新增 17 项测试，相关历史与 J154A/B/C 回归共 **139 项通过**；Ruff 与格式检查通过。另有源函数、N 原子力梯度和 recipe 实际入口检查。代码与 [报告/证据](evidence/phase_4j154c/) 分别提交，阶段分支目前未推送。
