# J140　显式 OPLS 硅氧烷研究参数

`opls-siloxane-research-v1` 在 J137 上应用 PolyJarvis 的硅氧烷电荷、角和扭转补充，识别末端三甲基硅氧基。Si–O–Si 原有角和相关零幅扭转按来源保留。22 个含硅图中 11 个完成分配、LAMMPS 力与短程 MD，J137 为 2 个。GAFF 与 GAFF2 在相同 22 项均未分到 Si 类型。原生参数未足以支持所测 Si 环境，保留诊断。独立 Xiang DFT/NPA 入口及其电荷和非键约定见 [既有验证](pdms_user_workflow.md)。

对六甲基二硅氧烷、单氢取代物各做 125/145/165° 三个 Si–O–Si 角与 −60/60/180° 三个相邻扭转构成的九点联合扫描，B3LYP-D3BJ/def2-SVP 单点与相同坐标上的分子力学曲面相对能量 RMSE 分别为 2.90 和 3.12 kcal/mol。当前支持参数分配和短程模拟，构象精度有限。

    python scripts/prepare_j140_siloxanes.py work/geometries
    python scripts/qm_torsion_scan.py --manifest work/geometries/manifest.json --out work/qm --workers 3
    python -m island.forcefields.emc_profiles opls-siloxane-research-v1 work/field
    python scripts/check_j140_siloxanes.py work/qm work/field work/native

[原始参考](evidence/phase_4j140/references.tar.gz) · [两条曲面](evidence/phase_4j140/groups.json) · [1–4、重排与力](evidence/phase_4j140/controls.json)
