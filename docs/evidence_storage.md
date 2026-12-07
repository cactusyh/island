ISLAND 计算证据存储约定

自 `5be433b` 之后的新计算采用源码与原始数据分离。Git 保存代码、协议、结果摘要、校验清单及恢复方法；完整轨迹、检查点和原始运行归档保存到仓库之外。该提交及此前的历史证据继续保留，不删除、不重写历史。

当前落地的存储位置是本项目共享文件系统上的 `../island-data/evidence/`，位于 Git 仓库之外。它提供本项目环境内的持久目录，**不是公开下载服务，也不代表已有异地备份**。GitHub 用户需要访问该挂载，或获得一份与清单 SHA256 相符的镜像。后续可迁移到对象存储或 GitHub Release 附件；迁移后应先拉取并验证，再更新存储入口。

每次验收使用新的不可覆盖目录，例如 `j159-compression100320-stage2-2026-12-07/`。先用现有归档器验证冻结源码、执行收据和检查点，输出完整归档，再创建小型目录索引。示例中的路径和冻结提交应替换为对应实验的实际值：

```bash
PYTHONPATH=src:. python scripts/archive_j159_scale.py \
  /path/to/trial /shared/island-data/evidence/unique-run \
  --commit ba58678 --compression xz --max-member-mib 64

PYTHONPATH=src:. python scripts/external_evidence.py index \
  /shared/island-data/evidence/unique-run \
  docs/evidence/unique-run
```

`index` 要求原始归档位于源码仓库之外，校验归档成员后才写入新的目录索引。`external-evidence.json` 记录访问地址、每个文件的字节数和 SHA256、总大小与验证成员数；另复制 `summary.json`、`results.json` 和 `campaign-receipt.json` 三份小型记录。清单覆盖完整归档，包括归档收据、重组清单和分析附件。归档目录应保持不可变；新增分析或推进阶段应创建新版本。

恢复时先取回完整归档并逐文件核对长度和 SHA256，再校验归档内部成员；全部通过后才接受目标目录。下载中断、缺文件或摘要不符不会留下可被误认为成功的目标目录，也不会覆盖已有目录。随后沿用已有无损恢复工具：

```bash
PYTHONPATH=src:. python scripts/external_evidence.py fetch \
  docs/evidence/unique-run/external-evidence.json \
  /path/outside/repository/retrieved-archive

PYTHONPATH=src:. python scripts/restore_j159_scale.py \
  /path/outside/repository/retrieved-archive \
  /path/outside/repository/restored-trial
```

支持 `file://` 和 HTTPS。若数据迁移，可在 `fetch` 时用 `--base-uri https://example.org/unique-run` 或 `--base-uri file:///new/mount/unique-run` 覆盖下载地址；原清单中的哈希仍必须匹配。工具不上传数据、不创建公共 Release，不把访问凭据写入索引。HTTPS 镜像需提供以原文件名可访问的目录前缀；每次读取的网络等待上限为 60 秒，与 PACKMOL 的运行时限无关。当前 HTTPS 路径经过模拟响应测试，真实大数据恢复使用共享文件系统。

可随时重新核验一份本地归档：

```bash
PYTHONPATH=src:. python scripts/external_evidence.py verify \
  docs/evidence/unique-run/external-evidence.json \
  /shared/island-data/evidence/unique-run
python scripts/check_evidence_policy.py
```

新增 CI 检查相对于历史基线的新建/修改 `docs/evidence/` 文件：单文件上限 1 MiB，拒绝压缩包、原始轨迹和二进制负载。历史文件原样保留；修改旧的大型压缩包同样会触发检查。小型测试夹具可继续放在 `tests/`，此检查不改变原有科学测试合同，也不扫描全仓库的所有文件类型。默认检查还包括未跟踪且未被忽略的证据文件，便于提交前发现误放的数据。

一次归档恢复成功证明字节完整性和检查点可还原；继续计算仍需相应冻结源码、引擎和源装箱输入。归档工具不会把短 MD 通过解释成热平衡或物性合格。失败实验和原始日志也应保留，使用同一存储分离方式。


大体系继续增加阶段时，`archive_j159_scale.py --reuse-archive /path/to/prior-archive` 可复用已验证的完整阶段压缩包；可重复传入多个归档目录。工具先验证旧归档，再逐项比较当前成员列表和原始文件 SHA256；完全一致才复制压缩包，并再次核对压缩文件 SHA256。成员新增、内容变化或压缩格式不同会重新打包；缓存损坏会报错。最终仍校验完整新归档，并把复用来源写入 `summary.json`。复用只节省压缩计算，不删除原始数据，也不使新归档依赖旧目录才能恢复。
