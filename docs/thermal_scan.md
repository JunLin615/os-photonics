# 同一指令宽度能否识别材料分支？ / Thermal scan ambiguity

本例全部为合成量。无实测材料参数、样机数据或仪器操作。保留
[脚本](../benchmarks/thermal_scan.py)并在独立环境中安装以下两个快照。

* [os-photonics 05bd3c4fab7168edd255237f224a090bffa4f0ac](https://github.com/JunLin615/os-photonics/tree/05bd3c4fab7168edd255237f224a090bffa4f0ac) 放在 optics-pin
* [os-physics c02eef56d1c519d8b876d8063dbd834e85165fa2](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2) 放在 physics-pin

[安装检查](../.github/workflows/scan.yml)指定两仓提交。提前备好 Node ≥18、Python 环境和包含构建依赖及科学计算依赖的本地 wheel 目录后，可离线安装复算。脚本记录的是参考提交，本地使用者需核实自己的源码版本。

```sh
python -m pip install --no-index --find-links ./wheels ./optics-pin ./physics-pin
python benchmarks/thermal_scan.py --out traces.json
```

保持 Python 断言开启，输出路径须不存在。JSON 的 scans 包含 12 条独立轨迹，每条 rows 从平衡态重新计时。time_s 是秒，direction 为升温 +1 或降温 −1，command_K 为指令，sample_K 为热历史实际样温，reference_K 为解析对照，transmission 为无量纲功率透射率。驻留轨迹仅记录各步末值，插值得到的 crossing_s 在此仅为行间坐标。

## 独立复算

取 G = 1 W/K，C = Gτ。Physics 单节点热历史使用 330 K 热浴及 G(u−330 K) 的附加功率，故 τ dx/dt = u−x。每个方向 s 分别从 330 或 350 K 平衡出发，指令 u 变化 20 K。线性扫速大小 v 时连续解为 x = u−svτ(1−exp(−t/τ))。数值解每 0.25 s 取区间中点作恒定输入，指数推进。与 0.5 s 对照时要求最大样温误差缩小至少 3.9 倍。另每步跳 0.1 K 后保持各模型自己的 5τ（60 或 40 s），第 i 步末滞后为 s·0.1 K·(1−exp(−5i))/(exp(5)−1)。

合成折射率 n = 1.6−0.2 tanh((x−340 K−sB/2)/(0.8 K))。Photonics film 在 532 nm 从空气正入射无膜透明基底，逐点核对 T = 4n/(1+n)²。以 n = 1.6 对应的共同 T 阈值线性插值，取升温减降温。远离初始瞬态时指令宽度约 B+2vτ，样温宽度约 B。

| 观测宽度 (K) | τ=12 s，B=0 | τ=8 s，B=0.40 K |
|---|---:|---:|
| 指令 0.05 K/s | 1.200043 | 1.200065 |
| 独立样温 0.05 K/s | 0.000000 | 0.400000 |
| 指令留出 0.025 K/s | 0.600022 | 0.800033 |
| 指令逐步驻留 | 0.001364 | 0.401364 |

## 支持的判定

假设每个宽度有 ±0.01 K 的绝对误差，快扫指令宽度的两个区间重叠。采用独立样温、留出扫速或按已知时间常数驻留，各自均能让这两个候选模型的预测区间分离。驻留仍有残差，解析极限附加宽度为 0.2 K/(exp(5)−1)。数值阈值插值也引入误差，脚本分别检查指令宽度和样温宽度偏差小于 0.0003、0.0002 K。

## 不支持的判定

不能从单一未校准快扫宽度证明本征滞回，也没有证明完整无噪时序完全相同。这里的样温来自独立热方程，实际使用需另行校准温度和时间同步。真实材料可能随扫速、历史、空间梯度等变化，两点外推截距不能单独证明本征分支。模型未包含传感器滞后、曝光平均或光致升温。
