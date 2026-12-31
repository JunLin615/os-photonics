# Finite-area research camera / 有限面积科研相机

Use the [multi-arm camera](space_beat.md) installation, input conventions
and read-only OS Optics projects. The standalone API and CLI accept the same
JSON data. 本功能沿用[多路相机](space_beat.md)安装、输入和只读 OS Optics
工程约定。Python 和命令行共用 JSON 输入。

```sh
python -BI -m os_photonics.space_pixel --example > pixel.json
python -BI -m os_photonics.space_pixel < pixel.json > image.json
```

```python
from os_photonics import space_pixel
job = space_pixel.example()
result = space_pixel.solve(**job)
print(result["status"], result["feedback"], result.get("readout"))
```

## Detector / 探测面

Give `pixel.width_nm` as two positive active widths along the observation
u and v axes, each at most the pitch. Clip each centered rectangle to the
native circular aperture. Split at changes of chord boundary. Use
`pixel.order` Gauss points per coordinate per piece, substituting
x = radius sin(angle) along curved pieces. Within every coherence group,
add fields locally before integrating energies over area. Each node gets
its own arrival times, projected polarization and RC gate. The slice fields
in sqrt(J) already include the square root of the area fraction. Slice
arrays use [node][0] with the node order given by `node_xy_mm`, row-major
zero-based `node_pixel` and `node_fraction` in pitch² units. An entirely
dark array retains one zero-weight clock. `area_nm2` and readout arrays
are per pixel. A missed node can withhold the entire slice. The original
single-arm and combined excess-energy checks still apply.

`pixel.width_nm` 是沿观测面 u、v 的两个正有效宽度，各不超过格距。
居中矩形与原生圆孔求交，在弦端边界变化处切段，曲边用角变量，
每段每维用 `pixel.order` 阶高斯求积。同组逐点叠加复场，再积分能量。
每点独立计算两沿时钟、投影偏振和单极门响应。分段场单位为根号焦耳，
已乘面积权重的平方根。分段数组按 [点序][0] 读，依次查面内坐标、
从零按行展开的像元号和以格距平方为单位的面积权重。全暗时保留一个
零权时钟。面积与读数按像元给出。一点未追及即可使整段未决。
保留原单路及总能量超额检查。

## Thermal displacement / 热形变回算

`pixel.piston_nm_K` is a signed matrix of calibrated normal motion per K
above ambient. Positive motion follows the instantaneous observation normal.
Starting from constant initial temperature, interpolate each pixel's piston
linearly in thermal time. Recompute the three crossing times and the optical
phase at the middle crossing, then solve the full thermal history again.
Stop when the maximum change over all knots and pixels is at most
`pixel.tolerance_nm`. `piston_nm` gives the motion actually traced.
After `pixel.max_iterations` unsuccessful passes, inspect the last trial
and `unresolved_feedback` without a readout. The residual tests iteration
only. The model assumes independent planar moving patches, small motion
without mutual shadowing, prescribed linear response and no mechanical work,
sensor reflection, deformation of upstream optics or continuous bending.

`pixel.piston_nm_K` 是各像元相对环境温度的法向位移系数矩阵，沿瞬时法线
为正。初值用恒定初温，按热时钟线性插值位移，重算前中后三个到达时刻、
中点光程相位和全热史。全时空节点最大位移变化不超过
`pixel.tolerance_nm` 时返回，`piston_nm` 为实际追迹所用位移。
达到 `pixel.max_iterations` 仍未收敛时保留末次试算，状态
`unresolved_feedback` 且不给读数。残差只判断迭代。各像元作小位移平面，
假定互无遮挡、已知线性形变系数，不计机械功、传感器反射、上游形变或连续弯曲。

## Noisy calibration / 含噪标定

Call `space_pixel.calibrate(**job["calibration"], read_K=temperature)`
independently. Give each binary trial a positive Gaussian charge standard
deviation matrix `sigma_C`. At threshold θ the trip probability is Φ((q +
slope × (read temperature − trial temperature) − θ)/σ). Convolve independent
Bernoulli trials per pixel. Invert both inclusive tails of the total trip
count at (1 − `confidence`)/2. Null endpoints are unbounded.
`above_threshold` compares the predicted mean total charge with this
closed interval, returning null for ambiguity. This marginal frequentist
interval assumes known noise and slope. It does not test the trial ordering,
cover the array simultaneously or guarantee a particular noisy exposure.

可单独调用上述标定接口。每次二元试验给出正的高斯电荷标准差矩阵
`sigma_C`。将试验电荷平移至读出温度，按上式得到各次触发概率。
逐像元卷积独立伯努利试验，用总触发数的两侧含端点尾概率反演置信区间，
无界端为 null。总电荷均值与闭区间比较，不确定给 null。
这是已知噪声和斜率下的单像元频率学区间，不检验试验次序，
不保证全片同时覆盖或单次含噪触发。

## Synthetic evidence / 合成证据

Run `examples/space_pixel.py` with the installed package. The 3×5 example
takes four passes at 10⁻⁵ nm tolerance. The 2 pJ input gives 751.663 fJ
collected, including 0.151 fJ interference. Four pixels exceed the entire
95% interval, eight fall below and three overlap. Tests compare a disk
area, two-wave sinc contrast, displaced path and clock, and exact binomial
limits. These are synthetic calculations without camera measurements.

安装后运行上述示例。3×5 合成阵列在 10⁻⁵ nm 容差下迭代四次。
2 pJ 入射收集 751.663 fJ，其中干涉 0.151 fJ。按 95% 区间，
4 个触发、8 个未触发、3 个未决。测试核对圆面积、双波条纹对比度、
位移后光程与时钟及二项精确区间。未使用相机实测。

| Area order / 面积阶数 | Motion slices / 运动段 | Heat steps / 热步 | Photocharge / fC | Peak piston / nm |
| --- | --- | --- | --- | --- |
| 3 | 2 | 12 | 229.74065 | 9.72852 |
| 5 | 2 | 12 | 229.74050 | 9.72851 |
| 3 | 4 | 12 | 230.23659 | 9.76962 |
| 3 | 2 | 24 | 229.00260 | 9.92568 |
