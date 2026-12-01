# J138　含硅最终图基准

固定 12 个开发输入、1 个无硅对照与 10 个额外留出输入。按种子 2026 建立带显式氢及端基的实际分子，每个字段分别记录完整图分配、总电荷、原生力及 25 fs NVT。留出结构用于检验迁移性。原 982+34 与含硅基准分别计数。分配成功仅指该配置能导出完整拓扑。

在仓库根目录配置 PYTHONPATH=.:src、EMC、RadonPy 和 ISLAND_ASSIGNMENT_LAMMPS。使用命令 `python scripts/benchmark_silicon.py work/pcff pcff --field-dir /path/to/pcff-polymer-v2`。GAFF 族省略字段目录。公开配方、拟合和体相统计在后续阶段单独验证。

体相验收预设：在相同端基、温度和压力下做至少三份独立初态，报告密度与分块漂移；合格参考值的密度相对误差目标 5%，汽化焓目标 10%。采样不足时保留结果和诊断。
