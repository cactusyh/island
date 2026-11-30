# J120：重复试验、尺寸与参考数据的独立验收

分支 `codex/j120-opls-physical-validation`；实现 `9177b9c`。完成可复现试验入口、统计分析器和真实短程集成检查，正式液体试验正在运行。**本报告不是 J120 全部科学目标已完成的声明**：汽化焓、长链熔体、Tg/模量和跨化学族物性验证尚未建立。

## 可执行流程

`island.workflows.property_campaign` 接收显式案例清单，检查各案例仅在分子数和随机种子上不同。新试验先复制 island 源码快照、固定 recipe 和参考原文，再记录 Python/依赖版本及 LAMMPS、PACKMOL 可执行文件哈希。各重复使用独立进程；重启核对快照、输入和运行环境，不用当前工作树修改覆盖已开始的试验。

分析器核对完整生产阶段 checkpoint、数据/轨迹时间点、recipe 身份、参数源和可执行程序。分别检查温度、势能、密度、链构象及结构诊断；每个尺寸至少三个独立种子，拒绝把相关帧当独立重复。组内误差取重复间误差和各重复时间序列误差传播值的较大者；使用保守的 t(2)=4.303 区间。尺寸比较要求误差区间落入指定的相对等价界限，不以“差异不显著”代替等价；共享尺寸间种子时使用标准误之和处理未知相关性。

参考数据必须包含化学身份、温度、压力条件、单位、原始来源定位和哈希。不确定度缺失或压力不匹配会降为近似筛查。`reference: null` 可运行取样检查，但结果明确为 `reference_unavailable`。运行结束、统计门槛通过和参考物性符合是不同结果，接口始终不据此自动设置全力场 `physical_validation=true`。

```bash
# 正式液体试验；运行时间远长于单元测试。
PYTHONPATH=.:src python -m island.workflows.property_campaign run \
  examples/validation/hexane_density_j120.json work/hexane \
  --reference-file tests/fixtures/j120/hexane-chris.pdf \
  --lammps /path/to/lmp --packmol /path/to/packmol

# 对已有运行重新分析，不重跑 MD。
PYTHONPATH=.:src python -m island.workflows.property_campaign analyze \
  examples/validation/hexane_density_j120.json work/hexane \
  --reference-file tests/fixtures/j120/hexane-chris.pdf

# PE 低聚物熔体取样计划：已验证输入，尚未执行，无匹配参考值。
PYTHONPATH=.:src python -m island.workflows.property_campaign run \
  examples/validation/pe_oligomer_sampling_j120.json work/pe \
  --lammps /path/to/lmp --packmol /path/to/packmol
```

PE 示例为 `*CC*`、DP20、16/32 条链、450 K，不能称为长链缠结熔体验证。若研究其他温度、链长或分子量分布，必须使用相应状态的参考数据，不能借用本次正己烷数值。

## 本次计算和证据边界

已运行专项 **16 passed**；另有 **42 项**既有平衡诊断测试通过（归档组合日志为当时 15 项专项 + 42 项回归）。合并 J117/J119 后最终集成重跑 **26/26** 通过。真实 LAMMPS 小规模试验及重启通过流程检查：采样只有 4 帧，明确返回 `budget_exhausted`，没有生成生产阶段。它只验证流程。J119 的片段输出 `Masses` 补充及平衡接口验证另保留在 J119 分支和独立证据目录。

正式正己烷计划为 64/128 分子、每尺寸 173/997/2026 三个种子、293.15 K、1 atm；步长 0.5 fs，NVT 10,000 步、NPT 40,000 步，最多六段各 80,000 步的平衡检查，连续两次通过才启动 80,000 步生产。默认保留帧数、ESS、块独立性和漂移阈值均未降低，不允许耗尽预算后强行生产。

本次六任务在新 campaign 入口写成前由归档的脚本启动，因此**不能称它们已经使用源码快照入口**。保留实际 recipe、字段哈希、执行文件哈希和 MD 输入；后启动子进程可能包含新增的默认 backend 字段，不能冒称所有进程来自完全相同源码快照。数值力场和科学控制参数未因此改动。2% 尺寸界限属于新分析协议，本次运行中加入；不能将它伪称为旧六任务启动前的预注册验收标准。

归档时 64 分子的三个重复均已完成 265 ps、耗尽六段平衡预算，返回 `budget_exhausted`，没有启动生产；128 分子三个重复已进入 NPT。运行状态以 `campaign-snapshot.json` 的采集时点为准。未通过的主要项为密度、势能和链构象采样/漂移。平衡段的探索性均值即使接近参考，也不能进入已验证物性结论。当前没有可接受的最终液体密度结果。

参考原文为 [NOAA/USCG CHRIS 正己烷数据表](https://cameochemicals.noaa.gov/chris/HXA.pdf)，June 1999，9.20 节：65°F 为 41.240 lb/ft³、70°F 为 41.070 lb/ft³，线性插值至 68°F 得约 **0.65897 g/cm³**；9.7 节另列 20°C 比重 0.659。该表是饱和液体密度，未给不确定度，与 1 atm 仅近似对应。没有使用 PubChem 转引中温度不一致的数值，也没有把未注明温度的汽化焓当 293.15 K 参考。

`docs/evidence/phase_4j120/` 保存测试、原生流程输出、运行中分析快照、已完成的不可变阶段和逐文件校验。为控制 Git 体积，大轨迹和 restart 未放入阶段快照，省略清单绑定原 checkpoint 哈希。运行目录为 `/tmp/island-j120/campaign`；已启动 `finish_campaign.py` 等待六任务结束，使用固定分析源码生成最终分析，并将完整原始数据归档到仓库同级的 `island-j120-results/`。归档进程尚未完成时该目录可能不存在；它不自动修改 Git 报告或标记科学门槛通过。

```bash
python docs/evidence/phase_4j120/verify.py
```

J117 的 21 点 QM 已全部收敛，并补充了 N–H 酰亚胺受限 MM 对照；松弛后相对能量 RMSE 为 1.756 kcal/mol。这个局部构象参考不能代替本阶段的液体/聚合物物性验收，详见 `phase_4j117.md`。
