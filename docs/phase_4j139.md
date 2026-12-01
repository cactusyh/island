# J139　含硅端基的 PCFF 研究配置

显式选择 `pcff-silyl-ether-v1`。二甲基 Si–H 硅氧烷使用 FRC 已有的 sio 类型。饱和 Si–O–C 的局部氧 osk 继承 o 的价键等价类、LJ 参数和 C–O 增量。氧方向的新增增量为 −0.228621 e，气相 HF/6-31G* 静电势只拟合一个自由度。两个独立片段的 ESP RMSE 从 0.00670、0.00632 降至 0.00270、0.00283 Eh/e。该增量是研究拟合值，其他 Class-II 项使用原生字段及其等价规则。EMC 导出电荷有四位小数精度。

同一 22 个含 Si 图及无硅对照的结果保存在 panel.json.gz。甲氧基三甲基硅烷和三种 PDMS 端基均完成原生分配与短程 MD。六个局部和链模型另做了电荷差、重排与中心差分检查。

    python scripts/fit_j139_silyl_ether.py work/esp
    python -m island.forcefields.emc_profiles pcff-silyl-ether-v1 work/pcff
    python scripts/check_j139_silicon.py work/pcff work/esp/zero work/check

[拟合与留出](evidence/phase_4j139/fit.json) · [原生数值检查](evidence/phase_4j139/result.json) · [QM 与 ESP 原始数据](evidence/phase_4j139/esp.tar.gz)
