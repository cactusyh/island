# J128　N-取代酰亚胺的凝聚相检验

用 Izotova、Ashurov、Ibragimov 和 Weber 报道的 N-苯基邻苯二甲酰亚胺 Pbcn 晶型重建单胞。COD 2221069 保留了原始 CIF、实验温度 293(2) K、Z=4 和晶胞参数。1.399 g/cm³ 是由晶体组成与衍射晶胞得到的晶体学密度。模拟采用 1 atm。来源 [论文](https://doi.org/10.1107/S1600536809006746) · [COD](https://www.crystallography.net/cod/2221069.html)

用 J127 的 OPLS 研究参数，在 4×1×3 超胞上运行三组独立初速度，共用同一实验初始晶型。每组 1,248 个原子，3 ps NVT、10 ps 各向异性 NPT、20 ps NPT 采样。三组全生产段平均密度为 1.34853 g/cm³，副本均值的标准误为 0.00120 g/cm³。相对晶体学密度偏低 3.61%。平均晶轴 a、b、c 偏差分别为 −3.77%、−0.17%、+8.05%。轴向形变和有限采样均限制性质预测。每组仅有 200 帧，默认诊断在扣除 burn-in 后要求至少 512 帧。

另以三个独立堆积种子构建含丁二酰亚胺侧基的 DP4 均聚物，每盒四条链。每组运行 2 ps NVT、8 ps NPT、8 ps NPT 生产段。扣除 25% 后，各组密度分别为 1.104、1.104、1.082 g/cm³，平均回转半径平方分别为 18.84、19.81、17.57 Å²。三组的温度诊断通过，密度、势能和链尺寸均未达到默认平衡门槛。证据包含分箱后的 N–烷基二面角及有效样本数。该低聚物没有独立实验参照。

在装有 gemmi、RDKit 和项目原生模拟依赖的环境下，从仓库根目录运行

```sh
python scripts/validate_j128_crystal.py docs/evidence/phase_4j128/2221069.cif /tmp/j128-crystal
python scripts/validate_j128_oligomer.py /tmp/j128-oligomer
```

[晶体与低聚物原始采样及诊断](evidence/phase_4j128/)

## 小分子液体和蒸气

NIST 给出 N-甲基丁二酰亚胺的常压沸点 507.2 K，以及 0.027 bar 时的沸程 398–401 K。按理想蒸气、液相摩尔体积可忽略的 Clausius–Clapeyron 近似，两个压力点间的有效汽化焓为 **56.71 kJ/mol**。仅传播低压沸程端点得到 55.72–57.72 kJ/mol，该区间没有包含完整实验不确定度。数据分别来自 Weast 与 Grasselli (1989) 及 Frinton Laboratories (1986)。[NIST 相变数据](https://webbook.nist.gov/cgi/cbook.cgi?ID=C1121079&Mask=4)

在 399.5、446.95、507.2 K 各做三组独立的 48 分子液相 NPT 与单分子气相动力学。液相每组 2 ps NVT、5 ps NPT、10 ps 采样；气相每组 5 ps 热化、10 ps 采样。计算每分子的气液势能差并加入 RT 和液相 pV 修正，再在逆温度坐标上用 Simpson 权重积分。三个种子的结果为 **83.67 ± 0.97 kJ/mol**（副本均值标准误），高出约 27.0 kJ/mol。预测的对数压力比为 5.35，参考值为 3.63。九组液相密度均未达到默认平衡门槛，九组汽化焓序列中一组通过。该结果显示需进一步检查采样、气液构象和非键作用。它不能为汽化焓、蒸气压或聚合物内聚能提供定量资格。

```sh
python scripts/validate_j128_liquid.py /tmp/j128-liquid --workers 3
```

[逐温度统计](evidence/phase_4j128/liquid.json) · [原始液相及气相时间序列](evidence/phase_4j128/liquid-series.tar.gz)
