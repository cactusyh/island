# J154B PFPE 参数移植与验证审查

已将用户提供的正文和 SI 中最终 Model #3 移植成独立、显式启用的 PFPE 后端，
支持完整分子图及统一 PSMILES / recipe 入口。当前结论是：来源核验、数值移植及
短时动力学流程通过；尚未完成凝聚态物性复现。此结果不更新历史 982 个聚合物覆盖率。

## 来源与模型选择

- Black et al., *J. Phys. Chem. B* 2017, 121, 6588–6600，
  [DOI 10.1021/acs.jpcb.7b00891](https://doi.org/10.1021/acs.jpcb.7b00891)。
- 原文提供的作者数据 [DOI 10.5281/zenodo.583310](https://doi.org/10.5281/zenodo.583310)
  对应 [forcefield_perfluoroethers 1.0.1](https://github.com/mosdef-hub/forcefield_perfluoroethers/tree/1.0.1)，
  commit `d073275a209c9d03bf6e48b0960cdaf27cfe6f62`。
- Zenodo 直接请求返回 403；DataCite DOI 元数据确认了 GitHub 仓库及版本，随后取得作者 XML 和参考分子。
- 数值采用 SI S3/S4 键合参数和 S5/S6 非键参数。S1/S2 是初始模型，不能混入最终 Model #3。
- PDF、XML 和每个参考分子的 SHA-256 见
  [来源清单](evidence/j154b_pfpe_transfer/source-manifest.json)。用户 PDF 未加入 Git。

## 关键移植决策

| 项目 | 处理及依据 |
|---|---|
| 原子环境 | 14 个 SI 环境；作者两个不同 F 标签的 LJ/电荷相同，在此合并 |
| 键/角/proper | 7 / 14 / 15 个具体类；每条实际图路径都必须匹配，无 wildcard 回退 |
| Zdol 连接处 | SI `C-C` 展开为 `CF-CH`，`O-CF-C` 展开为 `O-CF-CH`；仅在明确的 Zdol 端基内使用 |
| 作者 XML 遗漏 | 上述两条连接处没有写入 XML；未声称 XML 本身已完整参数化 Zdol |
| 角度单位 | XML 的 OpenMM `k` 除以 `2×4.184` 即 SI 数值，故 K 使用 kcal/mol/rad²；SI 度⁻²表头不能按字面换算 |
| 扭转相位 | 采用 LAMMPS `fourier`，偶次谐波相位加 180°，完整保留负振幅、任意相位及常数 |
| V0 | n=0、K=V0/4、phase=0，贡献恰为 V0/2；没有删除能量零点 |
| LJ | 几何 sigma/epsilon 混合，12 Å 截断并平移能量，不加尾修正 |
| 电荷 | 直接使用 S5/S6，每个连通分子检查电荷和为零；没有补偿、均摊或重新拟合 |
| 特殊非键对 | 1–2、1–3 排除，1–4 的 LJ/Coulomb 均乘 0.5 |
| 原子质量 | 使用作者 XML 的元素质量；同位素扩展拒绝 |
| improper | 来源未给出独立项；模型不补造 improper |

XML 中 34 条已有键合行全部完成单位/函数交叉核对，包括所有 15 条 proper 的
721 点有符号角扫描。XML 使用舍入后的 kJ/mol 和弧度，交叉核对保留明确的舍入容差。
另外两条 Zdol 行的来源解释单独记录，见 [逐项核验](evidence/j154b_pfpe_transfer/source-checks.json)。

## 已完成验证

9 个作者参考分子：MolA–MolE、perfluorodiglyme、perfluorotriglyme、Krytox、Zdol。
参考 MOL2 的电荷栏不是最终源电荷；本次只读取其元素、连接、坐标和预期类型，
电荷/LJ 均从最终参数表分配，并与 XML 逐原子核对。

| 层次 | 结果 | 能支持的结论 |
|---|---|---|
| 9 个参考分子 | 9/9 完整分配，原子源参数逐项一致 | 已检查分子的参数闭合 |
| 独立 SI 公式 vs LAMMPS | 最大分项能量误差 `3.019806626980426e-14` kcal/mol | 函数形式、单位、相位、常数和缩放一致 |
| 全部原子力 vs 中心差分 | 最大误差 `3.2873526123466945e-8` kcal/mol/Å，差分步长 `1e-5 Å` | 有符号扭转及其他项的力实现一致 |
| 9 个分子周期短 MD | 每个最小化后 NVT 500×0.1 fs，通过 | 有限、可运行的短时轨迹 |
| 三类 recipe | 均聚、嵌段、显式支链；每类 8 分子；均通过 preflight、装箱、分配、NVT/NPT/production | 实际公共流程连通 |
| recipe 断点重用 | 3/3 重运行结果相同 | 参数哈希和检查点流程可用 |
| 边界与回归 | 广泛回归集 238 项通过；最终 PFPE 专项 49 项通过 | 原有入口回归及当前 PFPE 边界测试通过 |

两组测试存在重叠，不相加计数。238 项回归是在最后增加 Schema-2 与大体系匹配数
边界测试之前完成；之后最终 PFPE 49 项全部通过，并重跑了原生数值与三类 MD 验证。
大体系测试显式检查 501 个 Zdol 分子的 1002 个端基，避免 RDKit 默认 1000 匹配上限截断。
测试还覆盖原子重排、平移、保持输入不变、分子电中性、端基不自动替换及配置冲突。

能量/力核对使用非周期直接 Coulomb 求和（100 Å 覆盖所有分子内距离），
LJ 保持 12 Å 平移截断，以避免把 PPPM 误差混入代数核对。
周期 MD 使用 PPPM `1e-5`、普通 Verlet 0.1 fs；每个 recipe 每段 50 fs，共 150 fs。
这与论文 PPPM `1e-6`、rRESPA 0.1/1 fs、纳秒采样的物性验证协议不同。

- [分子结果](evidence/j154b_pfpe_transfer/molecular-results.json)
- [工作流结果](evidence/j154b_pfpe_transfer/workflow-results.json)
- [原生分子输入/输出归档](evidence/j154b_pfpe_transfer/molecular-native.tar.gz)
- [recipe 输入/输出归档](evidence/j154b_pfpe_transfer/workflow-native.tar.gz)
- [运行环境](evidence/j154b_pfpe_transfer/runtime.json)

## 覆盖结论与尚未验证内容

支持文献环境内的非环状中性 PFPE、Krytox 类支链及 Zdol 端基，
前提是所有实际键、角和 proper 均闭合。14 个原子环境不等于任意 C/F/O/H 体系。
没有开放部分氟化醚、芳基含氟醚、普通 H 封端、环、离子、反应交联体系。
`CF-CF-CF-CF` 没有源参数，即使每个原子都能分型也会失败。
未重新运行完整历史基准，不能把本轮显式 F/CF3 封端示例计入原始 H 封端成功率。

原文 Table 5/6 和 SI 构象图对应的对照主要是 **Model #2**；
本轮实现的是 **Model #3**，不能直接宣称复现其全部优化构象数值。
`CF-CF-O-CF` 拟合的部分 QM 扫描区间（−80° 至 45°）因结构变化未采样，
完整数学角扫描通过不代表这些构象也获得了 QM 验证。

下一步应优先做物性资格验证，再讨论向其他含氟化学域扩展：

1. 为 perfluorodiglyme / triglyme 建立 256 分子、1 atm 的多温度 NPT 与收敛分析，
   使用论文的非键设置和充分平衡后的 2–3 ns 采样，并增加独立种子/误差条。
2. 对照 SI S8：298.146 K 时密度分别为 **1.608785** 与 **1.646306 g/cm³**。
   初始装箱密度或 150 fs 末帧密度不能充当验证结果。
3. 复现汽化焓需要液相和气相独立采样；论文气相采用 20 组 20 ns 轨迹，
   本轮没有替代完成这一工作。
4. 与 Model #2 构象对照时，建立明确隔离的参考配置，禁止把 S1/S2 非键参数混进当前后端。
5. 芳基/部分氟化醚和其他端基需要独立、可核验的完整模型；不将 PFPE 电荷或扭转类迁移过去凑齐。

## 复现

从作者仓库取得固定版本（若 git 网络不通，可用 GitHub API 获取同一 commit 的文件）：

```bash
git clone --branch 1.0.1 https://github.com/mosdef-hub/forcefield_perfluoroethers.git /tmp/pfpe-author
python -m scripts.check_pfpe_transfer --author-source /tmp/pfpe-author \
  --output /tmp/pfpe-check --lammps /path/to/lmp
python -m scripts.check_pfpe_workflows --output /tmp/pfpe-workflows \
  --lammps /path/to/lmp --packmol /path/to/packmol
pytest -q tests/test_pfpe.py
```

以上输出目录必须尚不存在。所有参数是内置数值，正常使用无需联网或读取用户 PDF。
[用户工作流](pfpe_user_workflow.md)提供 PSMILES、Zdol 分子和 recipe 示例。
