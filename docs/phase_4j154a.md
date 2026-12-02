# J154A：OPLS 聚氨酯端基与氨基甲酸环境审查

J153 已推送至 `origin/codex/j153-source-typing-audit`，远端核对提交为 `6664f5289748ce2762c0fb966895f72f5129350f`。本阶段从它新建分支 `codex/j154a-carbamate-termini`，新增真实端基化学判别、显式端基对照入口和完整验证。本阶段没有新增参数或注册新 profile，代码与报告/证据分别提交；J154A 尚未推送。

## 结论

OPLS 2024 源库包含 `ETCA`、`MECA`、`PMCA` 三个氨基甲酸酯 residue。逐原子类型、电荷、源 residue 对照、原子重排、力梯度和有限力检查均通过；三者各完成了 25 fs NVT。它们证明所测源模型被正确重现，不能外推为全部氨基甲酸酯或凝聚相物性均已验证。

H 封端的 `*OC(=O)N…` 或 `…NC(=O)O*` 会生成中性氨基甲酸（`R–NH–C(=O)–OH`）。其 `c3oe/o2h` 电荷增量在当前源参数中不存在。4 个小分子酸模型的 native trace 都能完整分型，但原生参数应用退出码为 255；这不是可用模型。没有引入手工电荷、通用羧酸替换或零增量。

J153 中提取的 12 个 H 封端候选全部仍失败。对相同图另建的双甲基封端对照 12 个中 11 个完成了完整分配、有限力和 25 fs NVT；一个含氟内部结构仍缺 `n3am1:c4:c4:f1` 扭转。双甲基结果不计入 H 封端基准，也不代表任意链端可替换。

不同链长、单侧甲基封端、嵌段和支链对照保留了原始结构：PI659/PI947 的 DP1、DP2、DP6 酸端改成甲基酯后均通过；所测嵌段和支链甲基端也通过。原始 H 端仍按真实失败记录。

新增 `polymer_context()` 对氨基甲酸环境区分 `neutral_carbamic_acid`、`carbamate_ester`、`carbamate_anion`、`carbamic_anhydride` 和其他状态，并记录单键氧站点、N/O 形式电荷、N 上氢数及构建端点角色。`terminations` 保留声明的 head/tail 端基及当前氧环境；构建端点角色并不意味着经过交联等图修改后仍是自由链端。没有 PolymerSpec 来源的分子只报告化学结构，不猜测端基来源。侧链酸不会仅因图中存在 H 端就被归因于封端。

新增 `recipe_caps.compare_end_groups()` 与示例只做用户显式指定的对照，不自动修改或选用端基。它支持单一有限均聚物、嵌段、共聚和支链 recipe，分别保存每个输入、图身份、参数源及真实分配结果。为了防止改变端基后站点编号悄然指向其他原子，它不接受锚定在端基片段上的支链，也不把混合物和交联网络转换成简单链对照。CLI 以原始输入的结果决定退出码；原始失败、替代成功时仍退出 2。CLI 的相对 field_dir 与 recipe 入口一样相对于输入文件解析。

`benchmark_silicon.probe()` 支持直接传入完整化学图，并把原有预构象生成失败纳入失败记录。探索轮旧路径在 PI657 甲基端嵌入失败后停止，仅保存了 14 条完成记录；最终轮按统一完整图分配入口重新执行全部 35 个输入，不改变 DP、端基或化学结构。探索日志单独保留，不混入最终分母。

## 结果与来源边界

所有检查使用同一 `opls-source-domains-v1` profile；该 profile 继承的研究模型限制仍然有效。

| 分组 | 尝试 | 完整分配、有限力、25 fs NVT 均通过 |
| --- | ---: | ---: |
| 源 residue、小分子迁移与负例 | 11 | 5 |
| 原始 H 封端 DP4 候选 | 12 | 0 |
| 独立双甲基封端 DP4 对照 | 12 | 11 |
| PI659/PI947 的 DP1/2/6，原始 H 与单侧甲基端 | 12 | 6 |
| 嵌段顺序与支链端基对照 | 5 | 3 |
| 合计 | 52 | 25 |

11 个小分子中，ETCA、MECA、PMCA、所测 N-烷基和 N-环己基氨基甲酸酯通过。4 个氨基甲酸负例均失败；N,N-二甲基氨基甲酸酯和 O-芳基氨基甲酸酯也失败，后者缺 `c3a:o2e:c3oe:n3am1` 扭转。双甲基候选中的 PI658 缺含氟内部扭转；不能再归因于酸端。

嵌段对照 `AABB` 中羰基氧与后续烷基段相连，H 端不产生氨基甲酸，能够通过；`BBAA` 则保留酸端并失败，显式甲基端对照通过。支链对照同样保留原始失败与甲基端成功。它们只覆盖归档中的具体图，不代表任意嵌段或支化方式。

3 个源 residue 分别核对 13、16、20 个原子，所有类型、电荷与源记录一致。力梯度最大误差约 `1.46e-5 kcal mol⁻¹ Å⁻¹`；原子重排后的最大力误差约 `1.78e-14 kcal mol⁻¹ Å⁻¹`、能量分量误差约 `1.07e-13 kcal mol⁻¹`。8 次酸端原生追踪（4 图 × 正反遍历）类型完整且逐原子一致，但全部原生应用失败。

Pinned BOSS 来源中存在编号 302、303、305 的 `OH–C–N` / `N–C–OH–HO` carbamate 扭转记录，部分已出现在 native `.prm` 中。因此不能说源库完全没有相关项。但这并没有提供一个已经核验的完整中性氨基甲酸 residue、电荷及适用域。把羧酸羟基与氨基甲酸酯羰基的增量组合得电中性，只能构成待验证的迁移假设，不能据此发布为标准 OPLS 酸端模型。本轮没有安装此类组合参数。

短程检查为 50 步、0.5 fs 的 NVT 可执行性检查，没有完成热平衡，也没有密度、氢键、构象分布或材料物性验收。

## 复现证据

```sh
python scripts/check_j154a_carbamates.py work/j154a-targets
python scripts/check_j154a_carbamates.py work/j154a-boundaries --panel docs/evidence/phase_4j154a/boundary-panel.json
python scripts/audit_j154a_sources.py work/j154a-targets/field work/j154a-sources
python -m island.workflows.recipe_caps examples/validation/polyurethane_caps_opls.json examples/validation/polyurethane_cap_variants.json work/j154a-caps
```

需要配置 RDKit、原生 EMC、LAMMPS 及项目依赖；上述目录必须不存在。在本机使用 `/tmp/island-j133-env.sh` 所配置的原生 Python 环境执行。最后一条命令预期退出 2，因为原始 H 端失败；完整比较仍写入 `comparison.json`，两个显式甲基端变体通过分配，MD 状态仍为未测。若实际材料确实需要某个变体，可使用该变体子目录中的 `recipe.json` 走现有 recipe 流程；这必须是明确的化学输入选择。

`audit_j154a_sources.py` 检查 pinned BOSS SHA、profile 文件 SHA、ETCA/MECA/PMCA 原子电荷与类型、有限差分力梯度及输入/反向遍历酸端 trace。[证据目录](evidence/phase_4j154a/) 归档了 52 个结果、确切输入、源核查、原生追踪、相关 LAMMPS 数据/输入/日志、端基对照及测试记录；不包含完整外部力场库、restart 或轨迹序列。每个文件及归档成员都有 SHA-256。

验证：J154A 新增 17 项测试；J116、J121、J132、J143–J153 与 J154A 所选回归共 117 项通过，只有上游 RadonPy 的 2 个弃用警告。Ruff check/format 和 `git diff --check` 通过。

## 限制与下一阶段

这不是新的酸端 OPLS 参数化。原始固定集历史结果仍为 **706/982**；本轮没有重跑该基准，也没有覆盖增益主张。GAFF/GAFF2、PCFF 参数未修改。

下一步按两条工作线推进：一是 J154B 含氟醚与含氟邻位内部项，随后 J154C N/O 连接处的分型、proper/improper 项；二是对仍需要保留 H 酸端的输入，核验专门的氨基甲酸来源，或建立明确标注的研究模型，进行多构象量子电荷、偶极、C–N/C–O 扭转及氢键对照。现有来源的类迁移可作为候选，不能直接当作已验收模型。真实端基由材料化学决定，不应为了通过率强制改成甲基。

继续 J154B/C 不需要用户先下载文献。若有包含中性氨基甲酸 OPLS 完整电荷表、成键项和补充材料的专门来源，可用于酸端工作；否则需要独立参数化和验证。最终只有参数配置冻结后，才按原始 DP、H 端基和时限重新运行固定 982+34 图。
