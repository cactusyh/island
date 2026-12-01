# J136　第二种固化化学和八个 PSMILES 输入的原生对照

从 J102 归档按原子编号重放 DGEBA/PETMP 的 20 个阶段。最终周期盒有 310 个原子、8 条硫醚交联、环氧和巯基转化率均为 100%，绕盒秩为 3。GAFF、GAFF2、PCFF 在同一图和坐标上完成参数分配、原生初始能量和力计算、50 fs NVT 及 50 fs NPT。GAFF 两种参数库在 Gasteiger 方案下均与直接调用 RadonPy 的 310 个原子类型和电荷相符。短轨迹不足以衡量体相物性。

OPLS 的 PETMP 反应库在公开入口有显式适用范围限制。独立重放三个参考分子表明，DGEBA 和 PETMP 可以分配；硫醚加成产物缺少 S–C–C–O 扭转 s2:c4s:c4:o2h。整网保留该诊断，无跨库回退。

八个预先列出的 PSMILES 包括 PE、PS、PEO、PET、PA6、PMMA、PTFE 和 PI200。在两条 H 封端 DP4 链、种子 2026、初始密度 0.5 g/cm³ 下分别调用实际 PolyJarvis build_cell 及 ISLAND 配方，每次固定纯力场。各自生成起始坐标。这里比较建盒与完整分配，未对八种材料做物性采样。

| 工具和字段 | 成功数 | 首轮失败输入 |
|---|---:|---|
| 上游 PCFF | 7/8 | PA6 |
| 上游补丁 OPLS | 4/8 | PEO、PET、PA6、PI200 |
| ISLAND PCFF polymer-v2 | 8/8 | 无 |
| ISLAND J133 研究 OPLS | 8/8 | 无 |

该集合有意包含常见化学与新增溴代系列的代表，不能给出任意 PSMILES 的总体成功概率。J131 已保存均聚、嵌段、支链和胺固化的四库同图矩阵。复现命令（设置 PYTHONPATH=.:src 及 J131 所需原生工具）：

    python scripts/validate_j136_thiol.py work/thiol
    python scripts/compare_j131_polyjarvis.py work/upstream --checkout "$ISLAND_POLYJARVIS_CHECKOUT" --emc-root "$EMC_ROOT" --cases docs/evidence/phase_4j136/panel.json
    python scripts/replay_j131_reference_recipes.py work/upstream/reference.json work/island --opls-profile opls-para-bromo-aryl-ether-v1

[网络四库结果](evidence/phase_4j136/matrix.json) · [原生终点与时间序列](evidence/phase_4j136/native.tar.gz) · [上游结果](evidence/phase_4j136/reference.json) · [配方与结果](evidence/phase_4j136/comparison.json)
