# Coherent gap comparison / 相干反射下的间隙辨识

Run `node examples/subcylinder_gap.cjs` and `node tests/subcylinder_gap.cjs`.
Both use [subcylinder](subcylinder.md) without modifying the plane-wave
experiment. All powers are synthetic and in pW at the ideal detector.

Use a normal-axis TE (Ey) line beam at 532 nm in air, incident along +z on
glass of index 1.5. The uniform angular fan ends at NA 0.6 and focuses at
the interface origin. The cylinder is centered on axis at z=−R−gap,
R=60 nm, index 1.5+0.02i. The incident power is 0.001 W/m over an observed
1 mm length along y, hence nominally 1 µW. Collect both signs of angle
in reflection. The central channel includes the specular background
coherently. The dark channel excludes all incident angles with an ideal
stop. The full upper hemisphere is a separate comparator.

使用空气中 532 nm 的 TE 线束，沿 +z 正入射到折射率 1.5 的玻璃，角谱等幅，
照明 NA 为 0.6，聚焦于界面原点。圆柱半径 60 nm，折射率 1.5+0.02i，
圆心位于 z=−R−间隙。沿 y 取 1 mm 长度，入射总功率标称 1 µW。反射侧两路均收
正负角。中心保留镜面干涉，暗场理想遮断照明角域。所有读数为合成值，单位 pW。
本算例改变了照明和检测，原平面波下的整区检偏结论仍适用其原有条件。

| Reflection / 反射 | 20 nm | 21 nm |
|---|---:|---:|
| NA 0–0.4 total / 中心总功率 | 598.906 | 733.741 |
| same, scattering alone / 纯散射 | 27230.744 | 27756.964 |
| same, background / 镜面背景 | 27648.995 | 27648.995 |
| same, interference / 干涉 | −54280.833 | −54672.218 |
| NA 0.6–1 dark / 暗场 | 30770.258 | 31450.913 |
| all upper / 上半空间 | 32167.110 | 32977.937 |

Near cancellation increases the fractional change of central power.
Use the total directly. Subtracting a blank changes the noise model.
At known nominal brightness only the central total in this table can
distinguish the gaps under the uncertainty model below. The full upper
power includes NA 0.4–0.6, omitted from the two-channel design.

中心反射接近相消，故总功率相对变化明显。直接读取总功率，另扣空白会改变误差模型。
在已知标称亮度和下述误差条件下，上表只有中心总功率可区分两假设。两路设计未收集
NA 0.4–0.6，全上半空间对照含此区。

## Ambiguity threshold / 歧义阈值

For power P and nonnegative reading y take |P−y| ≤ e y + f, e=0.02,
with a common absolute allowance f per channel and independent errors.
Two predictions x=s A and z=t B can share a reading iff
2f ≥ |x−z|−e(x+z). Within each hypothesis a single scale applies to
all channels. Minimize the maximum required nonnegative f over allowed
s,t. Scaling both down preserves overlap, so one can be fixed at the
lower limit. On each edge the objective is a maximum of affine functions.
Check endpoints and line intersections. Output includes a common
reading vector at the first overlap. The test independently lower-bounds
the nominal two-channel threshold by combining two inequalities to
eliminate one unknown scale.

对每路独立误差取 |P−y| ≤ 0.02 y + f，y 为非负读数，f 为各路相同的绝对误差额度。
同一假设内各路共用照明倍率，两假设可拟合不同倍率。两预测允许同一读数的条件如上。
同步降低两倍率不破坏读数区间重叠，因此可将其中一个置于下限，再查另一倍率上分段
线性函数的端点与交点。输出给出临界重叠读数，测试还用消元独立验证双路阈值。

Guaranteed separation requires **strictly less** than the following f.
Zero means that even relative error alone allows ambiguity.

保证区分要求绝对误差额度**严格小于**下表阈值。零表示仅相对误差已允许歧义。

| Case / 条件 | First overlap pW / 首次重叠 |
|---|---:|
| 1 µW known, central / 已知功率中心路 | 54.091055 |
| 0.5–2 µW unknown, central / 未知功率中心路 | 0 |
| 0.5–2 µW unknown, central + dark / 未知功率双路 | 16.952424 |
| same, R in {59,60,61} nm / 加半径三选一 | 9.013346 |
| same nominal R, focus z in {−10,0,10} nm / 标称半径焦点三选一 | 0 |

For the last row, 20 nm with z=−10 nm at 0.52291337 µW and 21 nm with
z=+10 nm at 0.5 µW allow the same readings near 339.75 and 15909.65 pW.
Radii and focus choices are checked separately over all discrete pairs.
The thresholds are conditional on those sets and ideal coherent alignment.
They do not bound continuous geometry, leakage, index or calibration errors.
There is no shot noise, clipping or exposure model here.

最后一行反例中，20 nm 间隙配 −10 nm 焦点、0.52291337 µW，21 nm 间隙配
+10 nm 焦点、0.5 µW，两者都允许约 339.75 和 15909.65 pW 的读数。
半径与焦点分别枚举，未联合或连续扫描。阈值限于给定离散候选和理想相干对准，
不含折射率、串漏、标定、散粒噪声、饱和及曝光限制。

Changing nominal multipole order and base panels from (12,4) to (16,8)
changed both channels by less than 10⁻⁷ pW. The internal diagnostics,
scaled to nominal power, were also below 10⁻⁷ pW on the sampled geometries.
These are observed numerical changes only. No error bound on physical
model discrepancy or general 1 nm resolution follows.

标称算例多极阶数与基础面板数从 (12,4) 增至 (16,8)，两通道变化均小于 10⁻⁷ pW。
各离散几何的内部诊断按标称功率换算也低于 10⁻⁷ pW。此为数值变化记录，不能据此
给出模型误差上界或宣称普遍的 1 nm 分辨率。
