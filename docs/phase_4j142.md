# J142　含硅力场覆盖、混合元素与体相检验

## 完整图分配

含硅基准包含 12 个开发输入及 10 个额外输入。下表要求每个图同时通过显式端基与氢的完整参数分配、净电荷检查、原生 LAMMPS 力计算及 25 fs NVT。第五种 J138 基线是将 PolyJarvis 的 OPLS 参数补丁装入同一 EMC 图适配器。五个基线配置另各通过一个无硅醚对照，共计 115 次尝试。J139–J141 的开发使用了这份面板，成功比例只适用于列出的结构。J138–J140 归档的 counts 字段漏读了带多个空格的 EMC 表头，本轮从原生 system.data 补录了各拓扑项数量，并核对了轨迹粒子数。[面板及基线](phase_4j138.md) · [各成功图拓扑计数](evidence/phase_4j142/topology-counts.json.gz)

| 力场及配置 | 22 个含硅图通过数 |
|---|---:|
| RadonPy 后端 GAFF、GAFF2 | 各 0 |
| PCFF polymer-v2 → J139 端基 → J141 乙烯基研究配置 | 14 → 20 → 22 |
| J137 OPLS → J140 硅氧烷研究配置 | 2 → 11 |
| PolyJarvis OPLS 补丁 | 6 |

另列 12 个中性小分子，逐一考察三甲基硅基直接连接 N、F、S、Cl、Br、P，以及相同官能团隔三个饱和碳连接。J141 PCFF 通过全部 12 个。J140 OPLS 在直接连接的六种情况下均缺少原子分型；有丙基间隔时通过 N、F、S、Cl、Br 五种，三价 P 仍遇到分型缺口。对照运行原 PCFF polymer-v2 与 J137 OPLS，12 项各自的通过/失败状态与扩展后逐项一致。通过的每一项均完成原生力计算和 25 fs NVT。这里只测试了给定取代态；离子、其他价态和重复单元上的邻位组合需要各自验证。[混合元素输入](evidence/phase_4j142/mixed-panel.json) · [原生逐项结果](evidence/phase_4j142/mixed-results.json.gz)

## 原有 982 + 34 面板

原固定集合是 H 封端 DP4 的 982 个完整图，另有 34 个挑战输入。每个字段均记录所有尝试，首轮每项总时限 180 秒，EMC 时限 30 秒。此处仅统计严格图匹配及拓扑分配。两种面板有不同的化学组成，成功率应分开解读。

| 字段与阶段 | 固定 982 个输入 | 34 个挑战输入 |
|---|---:|---:|
| PCFF J111 → J139 | 920 → 920 | 29 → 31 |
| OPLS J133 → J140 | 696 → 694 | 25 → 27 |

PCFF 新通过 PDMS-H、PDMS-methyl；OPLS 新通过 PDMS-H、PDMS-TMS。J141 PCFF 另行重跑完整挑战集，结果为 31/34。固定集合上 OPLS 的两次首轮退回分别为 PI250 的 ETKDG 嵌入失败和 PI1039 的外层超时。使用 RDKit 2024.09.6 给 PI250 分别加载 J137、J140 字段均在相同几何步骤失败。将 PI1039 总时限延长至 360 秒，两个字段均成功；另在 RDKit 2026.03.6 环境按原 180 秒时限运行，两个输入在两个字段均严格通过。对照结果单列，保留原始首轮分母与计数。[环境与时限对照](evidence/phase_4j142/controls.json.gz) [全部 2,032 项](evidence/phase_4j142/large-results.jsonl.gz) · [分母与失败类别](evidence/phase_4j142/large-summary.json) · [输入和字段指纹](evidence/phase_4j142/large-inputs.json.gz) · [逐项变化](evidence/phase_4j142/transitions.json) · [J141 挑战集](evidence/phase_4j142/j141-challenge.jsonl.gz)

在固定 982 个体系中按实际图所含元素分组，统计整图分配成功数。一个体系可以进入多个元素组，单条分子的失败原因也可能来自其他官能团。含磷聚合物尤其薄弱。

| 元素 | PCFF J139 | OPLS J140 |
|---|---:|---:|
| N | 351/383 | 217/383 |
| F | 118/134 | 64/134 |
| S | 69/77 | 34/77 |
| Cl | 29/41 | 27/41 |
| Br | 15/16 | 8/16 |
| P | 1/16 | 0/16 |

## 液体与独立初态

两个字段各做九个周期液体模拟。六甲基二硅氧烷 (HMDS) 在 298 K 使用 24 个分子，另对同一字段和温度的孤立分子采样。线性 PDMS 的两个温度均用六条 DP8、带三甲基硅氧烷端部的短链。每种条件用种子 173、719、1279 独立建盒，初始密度为 0.70 g/cm³。时间步 0.5 fs，先做 1 ps NVT、3 ps NPT，再做 10 ps NPT 生产及 30 ps 连续 NPT。两类液体只检验共有的硅氧烷环境，新增 Si–O–C 与乙烯基电荷增量的体相迁移性仍待含相应官能团的液体检验。压力 1 atm。验算 restart 的 SHA-256 后续跑，最后 30 ps 每 25 fs 取样一次，各副本舍弃该窗口最初的四分之一，保留 900 帧。汽化焓取孤立分子平均势能减去每分子液体平均势能，再加 RT、扣除液体每分子 PV。

| 体系及观测量 | J139 PCFF | J140 OPLS | 实验，298 K |
|---|---:|---:|---:|
| HMDS 密度，g/cm³ | 0.6918 ± 0.0041 | 0.7838 ± 0.0067 | 0.7584 ± 0.0008 |
| HMDS 汽化焓，kJ/mol | 44.57 ± 0.75 | 50.62 ± 1.04 | 37.4 ± 1.0 |
| DP8 密度，298 K，g/cm³ | 0.8713 ± 0.0066 | 0.9685 ± 0.0085 | 缺相同链长、端基参照 |
| DP8 密度，328 K，g/cm³ | 0.8464 ± 0.0078 | 0.9399 ± 0.0045 | 同上 |

模拟误差列为三个独立副本均值的标准误。18 个液体密度时间序列均未通过仓库的采样充分性检验，各组最大的副本内密度相对漂移为 3.0%–8.6%。HMDS 的 PCFF 密度与汽化焓分别偏离实验 −8.8%、+19.2%，OPLS 为 +3.4%、+35.4%。OPLS 的平均密度进入 J138 预设的 5% 窗口，两个模型的汽化焓均超出 10% 窗口。这批结果支持运行和诊断，两套含硅研究配置的定量物性均待验证。实验引自 Jorge 等补充材料表 S22 和 S38。[原始实验汇编](https://doi.org/10.1021/acsphyschemau.1c00014) · [副本统计](evidence/phase_4j142/bulk.json) · [原生时间序列、配方与脚本](evidence/phase_4j142/bulk.tar.gz)

## 下一轮参数工作的优先级

1. 先用较大盒子和更长的独立重复检验 HMDS 的密度、汽化焓偏差。若偏差持续，将 Si/O 的非键尺寸、电荷和色散分别做灵敏度分析，以气相静电势、二聚体距离曲线和第二种硅氧烷液体作为约束；保留一整种液体作独立验证。Jorge 等的液体数据可以用作参照，其 PolCA 模型使用联合原子及不同 1–4 处理。[Jorge 等](https://doi.org/10.1021/acsphyschemau.1c00014)
2. OPLS 优先补 Si–O–C 和乙烯基硅氧烷，再验证反应前体与 Si–CH₂–CH₂–Si 产物。每个局部模型都需要完整的电荷、角、扭转及 1–4 约定。J140 的 Si–O–Si 弯曲与相邻扭转联合曲面相对能量 RMSE 达 2.90–3.12 kcal/mol，应同步验证角度与构象分布。三甲基硅封端链可与 Xiang 等的独立 PDMS 模型对照。[J140 曲面](phase_4j140.md) · [Xiang 等](https://doi.org/10.1021/acs.jpcb.4c08471)
3. 增加不同长度、不同官能度的乙烯基聚硅氧烷和含氢硅氧烷，分别记录实际转化率、每个连通组的周期贯通和溶胶分数。Si–X 直接键按官能团建立独立参考，三价 P 与高价磷氧体系分开验收。GAFF/GAFF2 的含硅支持需要独立的参数来源及与对应电荷方案一致的验证。

## 复现

从仓库根目录配置 `PYTHONPATH=.:src`、EMC、`ISLAND_ASSIGNMENT_LAMMPS` 与 `ISLAND_PACKMOL`。两个字段可分别运行。

```sh
python scripts/measure_j142_silicon.py work/pcff-liquid --field pcff
python scripts/extend_j142_silicon.py work/pcff-liquid work/pcff-continuation
python scripts/measure_j142_silicon.py work/opls-liquid --field opls
python scripts/extend_j142_silicon.py work/opls-liquid work/opls-continuation
python -m island.forcefields.emc_profiles pcff-vinyl-siloxane-v1 work/vinyl
python scripts/benchmark_silicon.py work/pcff-mixed pcff --field-dir work/vinyl --panel docs/evidence/phase_4j142/mixed-panel.json
python -m island.forcefields.emc_profiles opls-siloxane-research-v1 work/opls
python scripts/benchmark_silicon.py work/opls-mixed opls --field-dir work/opls --panel docs/evidence/phase_4j142/mixed-panel.json
python -m island.forcefields.emc_profiles pcff-silyl-ether-v1 work/pcff
python scripts/benchmark_final_graphs.py --pcff-field work/pcff --opls-field work/opls --graph-only --workers 4 --timeout 180 --backend-timeout 30 --out work/large
```
