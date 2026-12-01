# J137　DGEBA/PETMP 硫醇固化网络的 OPLS 分配与短程动力学

J136 在一个三维贯通的 DGEBA/PETMP 环氧网络上完成了 GAFF、GAFF2 和 PCFF 分配。OPLS 可以描述两种前体，在开环产物上缺少 `s2:c4s:c4:o2h` 扭转。J137 为这一局部环境加入显式选择的研究参数集 `opls-epoxy-thiol-v1`。现在可以从同一组前体用 OPLS 逐批成键、更新拓扑并运行周期动力学，也可以用四种力场比较同一份已固化网络。独立片段检验显示，新增扭转的构象能量精度仍有限。[J136 对照](phase_4j136.md) · [J137 配方](../examples/validation/dgeba_petmp_opls_j137.json)

## 运行配方

示例含 4 个 DGEBA 与 2 个 PETMP，设定随机种子 173、初始密度 0.85 g/cm³、目标转化率 75%。环境需要 ISLAND、匹配的 EMC 参数源、支持周期盒的 Packmol 以及 LAMMPS。在仓库根目录运行以下命令，同一输入和目录支持续跑。

```sh
python -m island.workflows.recipe examples/validation/dgeba_petmp_opls_j137.json work/petmp-opls \
    --lammps lmp --packmol packmol
```

| 检验 | 交联与几何 | 动力学 |
|---|---|---|
| 从配方装盒、成键 | 8 个环氧位点与 8 个巯基位点形成 6 条交联，达到 75% 目标；单一连通组分，沿一个独立周期方向贯通 | 固化后完成 50 fs NVT、50 fs NPT 和 50 fs 生产段。再次运行后的结果文件 SHA-256 相同 |
| 重放 J136 固化终点 | 310 个原子、8 条交联、100% 转化，沿三个独立周期方向贯通。8 组 S–C–C–O 原子各分配到一条新增扭转 | 同图同坐标完成 50 fs NVT 和 50 fs NPT |

两个检验采用不同建模路径。重放时沿用 J136 的网络和坐标，可直接与先前的三种力场对照。从头固化时按示例的 75% 目标停止。重放网络的完整拓扑有 320 个键、572 个键角和 800 个二面角。对两个前体和一个加成产物分别检验松弛、扰动和重新编号后的扰动坐标，网络分配与直接 EMC 导出的 9 组分项能量和逐原子力最大差分别为 2.50×10⁻¹¹ kcal/mol 和 1.74×10⁻¹⁰ kcal/(mol·Å)。周期网络平移并按原子折回盒内后，对应差值为 6.94×10⁻¹² 和 1.80×10⁻¹¹。片段的有限差分力误差为 3.00×10⁻⁵ kcal/(mol·Å)。原生实现的一致性可以检验参数传递，力场的物理精度需要独立参考。[网络结果](evidence/phase_4j137/network.json) · [配方结果](evidence/phase_4j137/recipe.json) · [原生输入、热力学输出及固化检查点](evidence/phase_4j137/native.tar.gz)

## 新增项与构象检验

以 J133 的 `opls-para-bromo-aryl-ether-v1` 为父库，在烷基–S–CH₂–CH(OH)–CH₂–O–烷基或苯环碳环境中引入局部醇氧类型 `o2hbt`。该类型继承父醇的非键参数、电荷规则、键、键角及已有扭转。对缺失的 S–C–C–O 增加三个 OPLS Fourier 系数 V₁、V₂、V₃，分别为 4.2245126、−0.9270907 和 1.4692732 kcal/mol。PETMP 的 OPLS 反应库按实际参数文件指纹启用。参考计算使用 Psi4 1.9.1、气相 B3LYP-D3BJ/def2-SVP。[分型和参数实现](../src/island/forcefields/opls_epoxy_thiol.py) · [参数来源和文件指纹](evidence/phase_4j137/profile.json)

先用一个甲氧基构象的 12 点单独拟合，训练相对能量 RMSE 从 4.555 降到 1.469 kcal/mol，但另外三条曲线的误差均增大。最终系数使用四条开发曲线共 30 个预制几何，按曲线等权、分别拟合能量零点。系数冻结后，在另两种片段上以新种子 541 各计算 8 个角度，作为独立参考。下表在每条曲线内将 QM 和 MM 的采样最低能分别移到零，误差单位均为 kcal/mol。“零振幅”指在同一套已补全拓扑中将新增项置零的诊断对照，父库本身会报告缺项。

| 预制几何的 QM/MM 同坐标比较 | 点数 | 零振幅 RMSE | 冻结参数 RMSE |
|---|---:|---:|---:|
| 开发，甲氧基片段，种子 173 | 12 | 4.555 | 3.266 |
| 开发，甲氧基片段，种子 719 | 6 | 2.438 | 2.732 |
| 开发，苯氧基片段 | 6 | 1.865 | 2.000 |
| 开发，酯片段 | 6 | 1.871 | 1.648 |
| 独立，含酯和苯氧基的完整反应连接片段 | 8 | 1.276 | 1.841 |
| 独立，乙氧基片段 | 8 | 2.123 | 2.520 |

在开发集和独立预制几何上，LAMMPS 计算的能量增量与实际二面角的 Fourier 表达式相差至多约 10⁻⁵ kcal/mol。两条独立曲线的误差均增大。含酯和苯氧基的连接片段尤其能说明局限：QM 在所测角度中以 +90° 为最低点，180° 高出 2.41 kcal/mol；冻结参数给出的最低点在 180°，+90° 反而高出 2.19 kcal/mol。

还对部分角度做了固定二面角的 QM 几何优化。先在每个 QM 优化构型上计算原生 MM 能量，再从同一构型出发，用同角度约束分别对零振幅和冻结参数进行 MM 最小化，扣除约束能。下表为相对能量 RMSE，单位 kcal/mol，每行的点数只足以检查所采样的角度。

| QM 松弛片段 | 角度 | 同坐标 MM，零振幅 → 冻结 | MM 再松弛，零振幅 → 冻结 |
|---|---|---:|---:|
| 甲氧基，种子 719 | −90°、30°、150° | 1.904 → 2.251 | 1.962 → 2.308 |
| 苯氧基，种子 719 | −90°、30°、150° | 2.061 → 2.262 | 2.129 → 2.034 |
| 独立，含酯和苯氧基的反应连接片段，种子 541 | −90°、45°、180° | 2.102 → 2.503 | 1.597 → 2.177 |

共收录 46 个预制单点和 9 个收敛的约束优化点。完整连接片段的 +45° 常规 RFO 优化出现振荡。取首次 RFO 第 16 步求值时的已保存坐标，保留分子、约束、电子结构方法及收敛阈值，使用 OptKing 最速下降（SD）复核该点。OptKing 报告收敛，内坐标最大力为 7.89×10⁻⁵ 原子单位，二面角为 45.000°。计算归档包含两次未收敛的 RFO 尝试和最终 SD 记录。对这三个角度，两套 MM 参数的约束再松弛均通过残余力和角度偏差检查。

该参数集适合测试反应位点分型、拓扑传递和短程 MD。定量预测构象布居、密度、玻璃化转变温度或模量还需要进一步验证。J136 终点的短 NPT 轨迹仅有约 2.9 个有效密度样本。本阶段测量的是这一固化体系的增益，尚无新的广谱 PSMILES 成功率。[量化与拟合汇总](evidence/phase_4j137/calibration.json) · [量化输入、坐标和逐点能量](evidence/phase_4j137/references.tar.gz)

## 复现关键计算

以下命令在仓库根目录执行。设置 `PYTHONPATH=.:src`，配置 EMC，并将 `ISLAND_ASSIGNMENT_LAMMPS` 设为 LAMMPS 可执行文件。量化扫描需使用装有 Psi4 及其色散后端的 Python。在有充足 CPU 和内存时可提高 `--workers`。各验证脚本接收新的输出目录。

```sh
export PYTHONPATH=.:src
export ISLAND_ASSIGNMENT_LAMMPS="$(command -v lmp)"
python scripts/validate_j137_network.py work/j137-network
python scripts/prepare_j137_thioether.py work/starts
python scripts/prepare_j137_thioether.py work/confirm-starts --confirmation
python scripts/qm_torsion_scan.py --manifest work/starts/prepared.json --out work/qm --workers 3 --timeout 7200
python scripts/qm_torsion_scan.py --manifest work/starts/relaxed.json --out work/relaxed --workers 3 --timeout 7200
python scripts/qm_torsion_scan.py --manifest work/confirm-starts/prepared.json --out work/confirm --workers 3 --timeout 7200
python scripts/qm_torsion_scan.py --manifest work/confirm-starts/relaxed.json --out work/confirm-relaxed --workers 3 --timeout 7200
python scripts/fit_j137_thioether.py work/qm work/first-fit
python scripts/fit_j137_thioether.py work/qm work/joint --joint
python scripts/fit_j137_thioether.py work/confirm work/confirmation-fit --frozen work/joint/result.json
python scripts/fit_j137_thioether.py work/relaxed work/relaxed-fit --frozen work/joint/result.json
```

分配、配方、网络和相邻力场的两个互不重叠的回归测试集合分别通过 123 项，共 246 项。两组均记录了上游 RadonPy 使用 `distutils.version` 的弃用提示。[本阶段回归](evidence/phase_4j137/tests.log) · [相邻阶段回归](evidence/phase_4j137/adjacent-tests.log)

完整连接片段的实测比较可从归档中直接重放。下例使用归档的三个已收敛构型以及原有的冻结系数，省去重新优化时的收敛路径差异。如需独立重算 +45° 点，归档附带 SD 命令及已校验指纹的第 16 步坐标。

```sh
mkdir -p work/j137-ref
tar -xzf docs/evidence/phase_4j137/references.tar.gz -C work/j137-ref
python scripts/fit_j137_thioether.py work/j137-ref/confirm-relaxed-recovered work/replay-adduct --frozen work/j137-ref/joint/result.json
python work/j137-ref/recovery-sd/replay.py work/j137-ref/recovery-sd/request.json work/replay-45 --checkpoint work/j137-ref/restart-start/adduct-541-45-step16.mol
```
