J159 · 100,320 原子完整压密基线

2026-12-07，原冻结任务完成全部八段压密和末尾 1 ps NPT。[完整协议、端点表和限制](../../j159_large_compression_completion.md)。这是单个 PE DP100 规模样本，不改变历史固定面板分母，也不代表 J159 全范围或物性资格完成。

- 压密末目标 0.60 g/cm³；短 NPT 末密度 0.6013701079 g/cm³、末温 299.574 K、瞬时末压 −114.045 atm。
- 十个 MD 端点保持全部 100,320 原子并通过周期几何审计；194 条 thermo 记录和端点力有限，记录数不等于独立样本数。
- 九个跨阶段 restart 边界通过独立核验：压密父摘要正确，restart 字节相同，周期盒相同，最大周期坐标差 8.53×10⁻¹⁴ Å，最大速度差为 0。NVT→NPT 明确更换 ensemble，不要求相同恒温器扩展状态。
- 初始最小化仍未达力阈值，初始 NVT 末温仍为 208.35 K；长期平衡、穿环/动态穿链和物性均未测。

`results.json` 仅对应原任务第十次调用（NPT），耗时 420.275 s；`summary.json` 分列全部十次调用，累计 4,564.975 s，其中包含一次首段重复请求，不含上游装箱。`continuation-proof.json` 来自独立检查器 `2ddc44c`，`relaxation-analysis.json` 覆盖 NVT、全部压密及 NPT。相关归档/连续性测试 35 项通过，见 `evidence-tests.log`。

完整原始归档共 43 个文件、1,425,252,010 字节（1,359.23 MiB），984 个成员全部验证。12 个阶段包与既有归档/临时压缩缓存的原始成员哈希完全一致，因而直接复用压缩字节；NPT、调用历史及根目录元数据重新打包。最终归档包含全部数据，不依赖缓存目录才能恢复，也没有删帧或降低精度。

原始数据位于仓库外共享文件系统，需要对应挂载权限，并非公共下载链接：

```text
/inspire/ssd/project/sais-suiren-foundation-model-prediction/public/yh/island-data/evidence/j159-compression100320-complete-2026-12-07
```

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/phase_4j159_large_compression_complete/external-evidence.json \
  /path/outside/repository/retrieved-complete
PYTHONPATH=src:. python scripts/restore_j159_scale.py \
  /path/outside/repository/retrieved-complete \
  /path/outside/repository/restored-complete
```

压密驱动冻结于 `ba58678`；使用 `146b02c` 的源码工作树也保留同一包内容和驱动。新制备协议在独立工作树执行，直到该基线验收和恢复检查结束才合并。恢复后的冻结驱动继续要求其源码、源装箱和引擎绑定；完整目录里的 manifest/收据及此处清单记录所有摘要。只验证归档/重建本身无需原生引擎。迁移镜像与存储约定见[说明](../../evidence_storage.md)。

实际恢复验证完成：43 个文件按清单取回，984 个归档成员重新校验；24 个检查点和原调用收据与原任务一致。冻结驱动在恢复目录重复请求 NPT，21.63 秒通过，全部检查点不变，没有第九段压密或生产段。证明、调用收据、请求、结果和资源采样见 `restoration-proof.json`、`restored-replay-*`。这次恢复重放不计入原任务的 4,564.97 s。

合并新制备协议后，106 项相关配置、原生 MD、归档和连续性回归全部通过，见 `integrated-regression.log`。另用合并代码 `72c0299` 的公共 `run_recipe` 接口在恢复目录重放原配方，8.55 秒通过，24 个检查点不变且无生产段；见 `release-replay-proof.json`。这项默认兼容性检查与先前冻结驱动重放分开记录，没有重新执行大体系 MD，也不更改原实验的源码身份。
