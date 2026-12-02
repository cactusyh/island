# J150：三甲基硅基烷基醚的受限研究模型

新增显式配置 `opls-silyl-ether-research-v1`，继承 J149 的 `opls-source-domains-v1`。新环境仅为甲基、一级或二级饱和碳–O–Si(CH₃)₃。Si 的另外三个取代基必须是甲基；不包含三级 α 碳、乙烯基、芳氧基、硅氧烷骨架上的 Si–O–C 或交联加成接头。它是 OPLS 函数形式下的新研究拟合，不能称作标准 OPLS 已有参数。

## 参数与独立检查

使用原生醚氧 LJ、键与角类，保留硅烷 Si/C/H 和醚 C/H 的来源。氧拥有独立的电荷增量和 proper 类 `o2tms`；等价列顺序明确为 pair、increment、bond、angle、torsion、improper。仅拟合一个 O–Si 电荷增量与五个 Fourier 系数，没有给缺项补通用零值。

HF/6-31G* ESP 使用甲氧基和乙氧基模型各两个种子作为训练；丙氧基和异丙氧基为独立确认。其他电荷固定，O–Si 增量为 −0.395740 e（Si 端相反），每个分子仍严格中性。独立 ESP RMSE 分别由 0.010864、0.011019 降至 0.002138、0.002082 Eh/e。两种子经预优化后接近同一构象，不能当成四种独立化学环境。

54 个 B3LYP-D3BJ/def2-SVP 参考点来自 UFF 约束准备的几何，量子计算是**单点**，没有声称获得 QM 弛豫势垒。三条训练曲线各 12 点，三条独立曲线各 6 点；验证器拒绝删掉独立点、重复点或更换量子方法。通过原生 LAMMPS 的零系数、五个单位系数及最终系数重建能量，矩阵秩为 5，原生重建最大误差 1.13×10⁻⁵ kcal/mol。

| 曲线 | 用途 | 零系数 RMSE | 拟合后 RMSE（kcal/mol） |
|---|---|---:|---:|
| methyl Si–O | 训练 | 0.94748 | 0.02610 |
| methyl C–O | 训练 | 0.41700 | 0.02327 |
| ethyl C–O | 训练 | 1.69882 | 0.05545 |
| ethyl Si–O | 独立确认 | 0.04213 | 0.01648 |
| propyl C–O | 独立确认 | 1.75650 | 0.25001 |
| isopropyl C–O | 独立确认 | 1.11897 | 0.35617 |

最终系数按代码 TARGETS 顺序为 0.5145812、0.2964454、−2.9754525、−0.7450448、0.8193407 kcal/mol。这里的零系数模型是拟合诊断基准，不能作为可发布力场。

## 原生覆盖结果与限制

22 个固定硅输入通过完整分配、有限力和 25 fs NVT 的数目为 **14/22**，另有一个不含硅的醚对照通过。相对历史 11/22，新增 `methoxytrimethylsilane`、`ethoxysilane` 和 `silyl-PEG`。该面板已经参与开发，不能视作全部独立验证。独立目标检查中甲基、乙基、丙基、异丙基四个模型及 HMDS 控制通过；三级碳、乙烯基、骨架接头三个负例仍失败。三个代表模型的原子重排力误差 ≤1.1×10⁻¹⁴，有限差分误差 ≤6.75×10⁻⁵ kcal mol⁻¹ Å⁻¹。11 项测试通过。

没有重新测量此配置的 982 个有机聚合物，也没有将 14/22 外推到任意 Si 化学态。J145 的 HMDS 物性与采样未通过问题不受本次 Si–O–C 修正影响；尚无新模型的液体或二聚体资格验证。完整乙烯基/硅氧烷反应模型仍未交付。

## 复现与证据

```sh
python scripts/calibrate_j150_silyl_ether.py esp work/esp
python scripts/calibrate_j150_silyl_ether.py prepare work/geometries
# 按 manifest.json 逐点运行量子单点任务，或使用下述归档中的 qm 结果。
python scripts/calibrate_j150_silyl_ether.py fit work/fit --qm /tmp/island-j150/qm --charge /tmp/island-j150/esp/fit.json
python scripts/check_j150_silyl_ether.py work/native
python -m island.forcefields.emc_profiles opls-silyl-ether-research-v1 work/field
python scripts/benchmark_silicon.py work/silicon opls --field-dir work/field
```

[证据目录](evidence/phase_4j150/) 的 `calibration.tar.gz` 包含 ESP 原始 NPZ、量子请求/几何/输出、全部 54 点及 378 次原生基函数/拟合能量计算；`native.tar.gz` 包含目标、负例与硅面板的 LAMMPS 输入、数值检查和短程 MD。外部完整字段不随归档重分发，使用安装器、`profile.json` 和源 SHA 重建。`sha256.json` 记录归档及成员哈希。原始请求保留绝对几何路径，解压到 `/tmp/island-j150` 可直接复用；改位置时需明确重定位请求并保留几何内容哈希。
