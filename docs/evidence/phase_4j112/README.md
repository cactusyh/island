# J112 复现证据

`native-checks.json`、`native.log` 与 `native-runs.tar.gz` 是 `4633e7d` 上 13/13 配方的正式运行及续跑证据。归档包含原始输入、规范化配方、组件图、原子映射、PACKMOL/LAMMPS 输入、参数、轨迹、重启和阶段记录。未重新分发 `field/installed/` 的完整第三方源库；对应来源哈希仍保留。

`development-runs.tar.gz` 保留开发时的未反应样本、OPLS 环状胺漏配及复核记录；不用于替代正式面板。单分子双官能团尝试没有事件，不能作为正例。

联合回归的 3 项夹具失败，在原 J110 上同样复现。见 `joint-initial.log`、`j110-packing-baseline.log`。修正独立构象夹具后见 `packing-and-material-final.log`（23 passed）；前置拒绝条件和新入口最终见 `material-gates-final.log`（17 passed）。另有 J108–J112 集成回归 `j108-j112-regression.log`（45 passed）。这些测试集重叠，不累加。

`environment.json` 记录正式运行使用的 RDKit 2026.03.6 等版本。每个运行内还有执行程序哈希、力场哈希及阶段检查点。`manifest.json` 分别绑定正式 MD 源码和最终验证源码，并校验所有归档成员。可从仓库中指定提交恢复实际代码，不能用报告提交的当前文件哈希代替运行源码哈希。

全部体系很小，固化后/普通配方 MD 仅 30 fs；所有本次反应样本 winding rank 为 0。这里只验证接口、参数分配、实际反应事件、MD 与续跑，不证明贯通凝胶或物性收敛。
