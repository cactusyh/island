# J157：长链局部模板增长与有限架构入口

本阶段在 `codex/j157-long-chain-architectures` 实现。目标承接 [J156](phase_4j156.md) 和 [总体路线](development_status_and_plan_2026-12-03.md)：让有限聚合物图进入可追踪的局部模板、自避增长和短 MD 流程。本阶段没有新增力场参数，也不据此提高 J156 的化学覆盖统计。

2026-12-05 更新：[补完验收报告](phase_4j157_completion.md)记录冻结源码上的 36/36 几何、276 项集成回归、混合多中心规整度及独立安装检查，两个 PEEK DP1000 超时已在固定预算内恢复。本文下面的性能实现描述与 34/36 统计保留为首版交付基线；当前结果与优化细节以补完报告为准。

## 已实现的行为

Recipe 新增可选 `conformation`，贯穿独立链、混合物、长度分布及装箱重试。省略时保持原有 ETKDG 流程；`graph_templates` 在完整、封端、显式 H 的最终图上生长；`auto` 在调用方显式选择后，按最终原子数阈值选择 ETKDG 或局部模板，默认阈值为 300。不会在增长失败后偷偷切换算法、降低碰撞阈值或改动化学图。

局部算法沿非环单键桥划分片段，保留芳环、多重键和酰胺等共轭连接；在带临时上下文帽的片段上运行 ETKDG，以片段键合图及立体标记缓存模板。按广度优先方式同步推进各臂，同层先处理较短子树；使用空间网格检查非键接触，有限次尝试和逐步加深的回退处理死路。增长使用共价半径和式连接键长、均匀桥键扭转角；完成后独立检查键长、接触、四面体及双键立体化学。分型和电荷分配仍由用户选择的完整力场模型完成。

`local_relaxation: "uff"` 可选地优化局部封端片段，记录 UFF 是否收敛；缺少 UFF 参数会失败。它只准备初始几何，不能替代 GAFF/GAFF2、OPLS 或 PCFF 参数分配。没有对整条大链运行全局 UFF 优化。

`star` 和 `comb` 成为有限 recipe 架构：星形需共用一个接枝锚点，梳形至少需两个锚点，连接仍受真实原子价态限制。`branches[].count` 表示同一锚点连接多少份相同支链；每个支链仍使用一个连接占位符的 SMILES。增加 `anchor_repeat`、`anchor_atom`，可按重复单元原始原子索引定位，避免手算完整图位点。保留既有一基 `anchor_site` 接口。

新增 `stereo_assignments: [[repeat_index, source_atom_index, "R"或"S"], ...]`，支持同一重复单元多个中心以及不同重复单元混合序列。两个索引均从零开始；原始原子索引包括 PSMILES 中的 `*`，但不能把 `*` 本身设为手性中心。声明的是封端后最终图的绝对 CIP 标签，与简写 `tacticity` 互斥。分支编辑改变已声明 CIP 时仍拒绝，不能凭输入标签冒称空间立体化学已保留。

补完实现增加了 `polymer.stereoregularity`，支持混合重复单元和多个中心的声明式参考／交替／随机 CIP 模式；字段语义、独立随机种子和完整示例见 [规整度使用说明](j157_stereoregularity.md)。下述 34/36 结果保留为原始交付基线，补完后的冻结源码验收见 [独立归档](evidence/phase_4j157_completion/README.md)。

## 使用示例

以下配置进入现有 recipe CLI/API：

```json
"conformation": {
  "method": "graph_templates",
  "settings": {
    "attempts_per_fragment": 80,
    "max_rollbacks": 2000,
    "rollback_fragments": 1,
    "max_rollback_fragments": 16,
    "max_fragment_atoms": 160,
    "vdw_scale": 0.6,
    "local_relaxation": "none",
    "relaxation_steps": 100
  }
}
```

完整示例：[PE/GAFF2](../examples/validation/j157_pe.json)、[PE–PEG 嵌段/OPLS 扩展](../examples/validation/j157_block.json)、[星形/PCFF](../examples/validation/j157_star.json)、[梳形/OPLS 扩展](../examples/validation/j157_comb.json)。这些是短流程验收输入，不是物性生产协议。

```bash
python -m island.workflows.recipe examples/validation/j157_comb.json run-comb \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

同一输入、同一目录可从已校验阶段续跑。每条链保留 `conformation.json`，包括算法、种子、片段模板哈希、最大实际嵌入大小、尝试/拒绝/回退数、几何检查和可选局部 UFF 状态。失败也保留设置和诊断。完整再生成在相同依赖版本下可复现；没有实现增长中间状态的断点续长，也不承诺跨 RDKit 版本逐位相同。

Python 可直接使用 `island.conformations.grow_graph` 和 `GraphTemplateSettings`，输入为完整、连通、显式 H 的 RDKit 分子；函数返回带新坐标的独立分子和记录，保留输入对象。

## 固定验收与复现

脚本 [validate_j157.py](../scripts/validate_j157.py) 将图标准化与构象增长分别计时。几何面板为 PE、PEG、PEEK、PE–PEG 嵌段、梳形、星形，各 DP100/500/1000、种子 2026/2027，共 36 例。端基统一为甲基；星形的 DP 表示主链重复数，另有两条各含 DP 个 C 的臂，不把它当作与线性链相同总原子数。每例独立子进程，300 秒预算包含在同一标准化分子上第二次完整构象增长和严格坐标比较。峰值 RSS 包括导入及重建。

```bash
python scripts/validate_j157.py --output NEW_GEOMETRY_DIRECTORY
python scripts/validate_j157.py --md --output NEW_NATIVE_MD_DIRECTORY \
  --lammps /path/to/lmp --packmol /path/to/packmol
python scripts/validate_j157.py --md --opls-model opls-polymer-v3 \
  --kinds block comb --output NEW_EXTENDED_MD_DIRECTORY \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

原生 MD 面板为 PE、嵌段、星形、梳形 × GAFF/GAFF2/OPLS/PCFF。GAFF 两类显式使用 Gasteiger 电荷。每例两条链、初始密度 0.15 g/cm³、最小化后 NVT/NPT/production 各 20 步、0.1 fs，共 6 fs。检查 NVT 后续跑和完成结果再次读取。原生 OPLS 的两个含醚案例保留失败，所以原生面板脚本会返回非零；显式扩展模型作为独立面板报告。

最终固定结果摘要保存在 [phase_4j157 evidence](evidence/phase_4j157/results.json)，运行命令和环境入口保存在 [commands.txt](evidence/phase_4j157/commands.txt)。在修复支化遍历后，PE、PEG、PEEK（DP100/500）、嵌段、梳形和星形的其余 34/36 个几何案例在两个种子下通过；PEEK DP1000 的两个案例在 300 秒预算内超时，保留为性能限制。通过案例均保持图哈希，使用同一种子完整重建得到相同坐标；最大局部嵌入片段为 18 个原子。代表性数据为：PE DP1000 构图约 0.20 秒、增长 3.12–3.88 秒、峰值 RSS 107 MiB；PEG DP1000 约 0.27 秒、3.80–4.33 秒、114 MiB；PEEK DP500 构图约 17.8 秒、增长 22.4–23.0 秒、166 MiB；星形 DP1000 构图约 0.28 秒、增长 15.3–19.3 秒、138 MiB。键长/共价半径比在通过面板中约为 0.843–1.054，非键碰撞检查均为零。

原生四力场短 MD 实际结果为 14/16：GAFF、GAFF2 和 PCFF 的四种架构通过；原生 OPLS 的 PE 与星形通过，含醚嵌段和梳形由于源库缺少 `c4–o2e` 增量而明确失败。显式 `opls-polymer-v3` 扩展面板的这两个案例为 2/2，通过 NVT、NPT、production 和续跑检查。所有 MD 仅为软件链路短程验收，物性、平衡和长时间采样均未验证。

最终集成回归 **212 项通过**，J157 专项 **37 项通过**。实际环境、原始几何/MD 归档、逐文件 SHA-256、开发期失败及面板去重规则见[证据说明](evidence/phase_4j157/README.md)。几何与原生 MD 使用不同 RDKit 版本，分别记录。性能面板从共享工作区运行，源码清单是最终状态记录，不冒称执行时隔离的源码快照；数据和科学边界按该证据等级解释。

## 性能修复与科学边界

移除只需化学图时的二维描画；派生角/二面角复用邻接表，避免每条键扫描整个图；立体转移只检查局部映射涉及的键；保护酰胺键时取消 RDKit 默认 1000 个匹配的截断。局部增长复用已标准化分子的环缓存，避免重复计算对称最小环集，也不借此重新指定芳香性。开发期曾尝试 `FastFindRings`，但它使后续 RDKit 操作重建对称环缓存，反而增加耗时，最终未采用。稠环、螺环、桥环与原环判据分别对照。

当前仅支持有限、单连通图；跨周期绕盒网络仍走既有交联工作流。巨大不可切分刚性片段默认超过 160 个嵌入原子即失败。星形/梳形是已有图编辑的明确入口，尚无任意多原子核、多层树枝状模板或支链 PSMILES 自动重复接口。

几何自避只排除 1–2、1–3 邻居并按 `0.6 × (vdW 半径和)` 验证其他接触；没有证明无穿环、无拓扑缠结，也没有保证键角/扭转达到目标力场平衡。完整物理最小化和充分平衡仍然必要。一次或两个种子成功不能当作普遍成功概率；DP1000 几何成功也不等于该规模已完成参数分配、装箱或生产 MD。

## 后续任务

J158 应聚焦长链实际装箱、周期边界下的自接触检查、密度/链长联合失败分类与结构可视化，而不是继续用短 MD 代替长链装箱验收。先选本面板的代表输入建立 DP100/500 的四力场建盒对照，再逐级增加规模。PEEK 的完整图环处理与序列化仍需单独性能治理，不能通过关掉化学合法性检查提速。

J159 再引入显式退火/压缩/多阶段平衡协议和采样诊断。J160 依据 J156 的实际缺项继续扩充力场：本阶段原生 OPLS 与扩展模型的差别说明，构象算法本身无法补齐缺失电荷增量。通用交联前体、真实转化率/贯通统计、物性资格试验沿总体路线继续推进。
