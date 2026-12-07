# J159：固定初始盒的最小化收敛诊断

本轮针对既有 PE 制备样本的最小化未收敛问题，复用原始 assignment 的坐标、盒、拓扑、电荷和系数，不重新装箱、不重新赋参、不创建热速度、不执行 MD。历史三个样本分别因线搜索步长为零、线搜索步长为零、迭代预算耗尽而停止；原始结果保持不变。

新增独立入口 `island.workflows.recipe_minimization.run_minimization`，以及同名 `python -m` 命令。输入是已校验的 assignment 检查点和 `RecipeMinimization`；显式的 PPPM 精度、线程数、算法与预算保存在独立绑定中，不覆盖源 recipe 的 MD 设置。完成后返回 `force_converged` 或 `force_not_converged`，原生失败保留 `failed-minimization-*`。CLI 对完整但未达力门槛的结果返回 2，达到力门槛返回 0；原生错误和严格门槛拒绝会抛出异常。该输出不是生产 MD 的新准入许可。

记录包含最大单个力分量、最大原子力范数、系统力二范数，以及新增的每原子 RMS（系统二范数/√N）、每分量 RMS（系统二范数/√3N）。门槛仍作用于原来的系统二范数；RMS 只用于比较尺度，没有据此放宽历史门槛。力容差为 0 表示禁用该停止条件，即使报告力为 0，也不能把它记成一个启用的力门槛通过。

原生 `initial.dump`、`minimized.dump`、高精度 thermo 日志、`initial.txt`、`final.txt` 和 `minimized.data` 完整保留。独立核对 dump 力范数与 LAMMPS `fnorm`，检查原子数和盒保持不变，并单列能量是否下降。完成诊断不代表热平衡或物性合格。

首轮面板在执行前固定为 16 例：两个 1,216 原子样本（种子 2026/2027），各做下列六种设置；10,944 原子样本做其中四种。

| 设置 | 相对基线的变化 | 小样本 | 规模样本 |
|---|---|---|---|
| `cg_baseline` | CG、dmax 0.08 Å、PPPM 1e-5、5000 次迭代/20000 次力计算 | 两个种子 | 是 |
| `sd` | 算法改为 SD | 两个种子 | 是 |
| `cg_dmax002` | dmax 改为 0.02 Å | 两个种子 | 是 |
| `cg_pppm6` | PPPM 精度改为 1e-6 | 两个种子 | 否 |
| `cg_pppm7` | PPPM 精度改为 1e-7 | 两个种子 | 是 |
| `cg_budget` | 上限改为 20000 次迭代/80000 次力计算 | 两个种子 | 否 |

全部设置能量容差为 0，系统力容差为 0.1 kcal/(mol Å)，使用两个 OpenMP 线程。`require_force_convergence=false` 允许完整记录未收敛终点，但不会继续 MD。既有严格门槛行为由独立原生负例验证。原子/图映射和周期几何在每例初始和终点另行审计。

这是一组固定输入的单因素诊断，未覆盖所有参数交互，不预先承诺哪种算法更优。所有最终状态均保留；判断依据包括停止原因、最终各类力范数、能量、预算消耗及几何。先用该面板判断数值精度、步长或预算能否解释问题，再决定是否需要新算法或额外能量/力一致性检查。

复现示例：

```bash
PYTHONPATH=src:. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python scripts/validate_j159_minimization.py /outside/repository/minimization-panel \
  --small2026 /path/to/old-small-2026/run \
  --small2027 /path/to/old-small-2027/run \
  --scale10944 /path/to/old-scale10944/run \
  --lammps /path/to/lmp
```

输入会被校验并快照到新目录；重复调用同一面板时仅需要输出目录和引擎路径。已有成功执行的诊断检查点原样复用，无法通过更换数值配置或引擎静默覆盖。归档继续采用仓库外原始数据和 Git 内轻量摘要。
