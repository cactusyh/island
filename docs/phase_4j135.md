# J135　酰亚胺汽化焓的独立尺寸与采样检查

使用 J128 的 N-甲基丁二酰亚胺、原 OPLS 研究配置、温度、压力、三个独立种子和默认平衡判据。对每个 48 分子液盒从 J128 的生产终点延长 24 ps NPT，匹配气相同长度的尾段。中央温度约 446.95 K 另从头装箱三个 96 分子液盒，在相同 2 ps NVT、5 ps NPT 和 34 ps 生产协议下比较末 24 ps。统计丢弃每个尾段的前 25%。96 分子比较复用同温度/种子的气相数据。

| 检查项 | 结果 |
|---|---:|
| 48 分子三温度积分的有效汽化焓 | 86.31 ± 0.47 kJ/mol（副本标准误） |
| J128 的相同量 | 83.67 ± 0.97 kJ/mol |
| 两个沸压点推得的有效汽化焓 | 56.71 kJ/mol |
| 中央温度 48 / 96 分子平均汽化焓 | 85.82 / 86.91 kJ/mol |
| 默认密度平衡诊断通过数 | 0 / 12 |

尺寸和采样长度改变后，约 30 kJ/mol 的差异仍在。两压力点提供间接估计，以上误差条仅描述三个种子间变异。密度仍未平衡，不能把剩余偏差唯一归因为电荷或 LJ。继续保留研究级状态。先在独立气相相互作用能和构象上区分模型误差，再决定是否重拟合。此次检验的参数版本为 J128 的 opls-imide-fit-v1。

从仓库根目录复核，先解出下方证据包。原生运行需设置 ISLAND_ASSIGNMENT_LAMMPS、ISLAND_PACKMOL 和 PYTHONPATH=.:src。

    python scripts/summarize_j135_liquid.py work/extended work/size work/result.json
    python scripts/extend_j135_liquid.py work/parent work/new-extended
    python scripts/check_j135_size.py work/new-size

[逐副本诊断](evidence/phase_4j135/results.json) · [输入、起始重启与原始时间序列](evidence/phase_4j135/series.tar.gz) · [J128 参考数据来源](phase_4j128.md)
