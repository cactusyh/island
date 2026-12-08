# J159 线搜索与重启诊断证据

2026-12-08 完成。执行代码和归档/重放工具对应本阶段提交。完整解释见 [J159 线搜索诊断](../../j159_linesearch_diagnostics.md)。

本轮固定 `table 0`、PPPM 1e-5 和原定系统力门槛，完成 9 例三种原生线搜索、4 例 SD→CG、2 例四阶段 CG 重启，以及 1 例 quadratic 失败线搜索追踪。全部诊断完成；没有案例达到 0.1 kcal/(mol Å) 系统力二范数。`backtrack` 在三个输入上优于其他单步线搜索，但仍未收敛；SD→CG backtrack 的最低结果为 0.8797794。重复 CG 重启复现同一终点。

追踪记录 small2026 的最后一次 quadratic line search：返回码 5，对应 LAMMPS `ZEROALPHA`；有效能量变化进入约 1e-8 kcal/mol 后重置。追踪前后终点文件逐字节一致。

完整原始数据存放在仓库外：约 21.7 MB、1,064 个归档成员，成员哈希全部通过。Git 仅保留轻量摘要、索引、日志和恢复/重放收据。归档中的冻结源码、输入、轨迹和追踪库均按 SHA256 绑定。

恢复后专用重放通过：9 个线搜索案例、4 个 SD→CG 案例和 2 个重启案例，核验 70 个检查点，原生引擎调用数为 0，诊断文件哈希不变，追踪记录复用成功。

恢复命令：

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_linesearch/external-evidence.json /tmp/linesearch-fetched
PYTHONPATH=src:. python scripts/restore_j159_scale.py /tmp/linesearch-fetched /tmp/linesearch-restored
PYTHONPATH=/tmp/linesearch-restored/frozen-source/src:/tmp/linesearch-restored/frozen-source \
  python /tmp/linesearch-restored/frozen-source/scripts/replay_j159_linesearch.py \
  /tmp/linesearch-restored --lammps /path/to/the-same-lmp
```

通用恢复工具显示顶层检查点数为 0，因为本档案的检查点位于三个诊断子目录；专用重放递归核验 70 个检查点。引擎仅用于身份校验，重放禁止调用引擎。
