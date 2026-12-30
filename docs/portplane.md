# Two-port reference-plane recovery / 双端口参考面位置辨识

Run the installed example / 安装后复算

```python
from os_photonics import solve
request = solve({"task":"examples"})["portplane"]
response = solve(request)["result"]
print(response["validated"]["regions"])
```

```js
const portplane=require('./os_photonics/portplane.cjs');
const z=[0,0],o=[1,0],p=t=>[Math.cos(t),Math.sin(t)];
const row=(w,b,t)=>({wavelength_nm:w,beta_rad_m:b,
  reference_S:[[z,o],[o,z]],target_S:[[z,t],[t,z]]});
const input={channels:['L','R'],source:'synthetic through',propagation_source:'synthetic leads',
  reference_planes_nm:[0,1000],outward_sign:[-1,1],target_bounds_nm:[[-1400,0],[1000,1400]],
  fit:[row(1000,[2e6*Math.PI,2e6*Math.PI],p(.6*Math.PI)),
       row(500,[4e6*Math.PI,4e6*Math.PI],p(1.2*Math.PI))],
  holdout:[row(800,[2.5e6*Math.PI,5e6*Math.PI],[-1,0])]};
const result=portplane(input);
console.log(result.fit.regions.length,result.validated.regions.length,
            result.validated.regions[0].witness_nm); // 2 1 [-200,1100] approximately
```

## English

[portdata](portdata.md) moves known planes. [portgauge](portgauge.md) checks
arbitrary port phases at one frequency. Here two unknown plane coordinates
must explain **all** frequencies. The calculation assumes stationary,
lossless matched leads with known propagation and the same physical
device at both calibrations. Use identical ordered propagating power
channels, reciprocal incident/outgoing mode conventions and an unchanged
phase basis across calibrations. S can vary freely between wavelengths.

Use two distinct channel names, data source and propagation_source.
All positions are lab coordinates in nm on the respective channel axes,
with outward_sign +1 for increasing outward or −1 for decreasing outward.
Provide known reference_planes_nm and closed target_bounds_nm per channel.
Fixed coordinates are allowed. Use 2 to 32 distinct positive vacuum
wavelengths in nm, with at least two in fit. Each row gives two real
positive beta_rad_m in rad/m and dimensionless complex reference_S and
target_S matrices as [real,imag] entries, outgoing rows and incoming
columns. Optional row absolute_error bounds the combined complex distance
error per entry, e.g. sum of separate absolute error radii. Global
tolerance adds 1e−9 by default. For beta calibration bounds see below. Reference
positions are exact. Gain and mode conversion are excluded.

For exp(−iωt), put dᵢ = outward_signᵢ (targetᵢ − referenceᵢ) × 10⁻⁹ m.
Multiply each reference Sᵢⱼ by exp(i(βᵢdᵢ + βⱼdⱼ)). Reflection counts
the same extension twice. Given magnitudes u,v and allowed complex
distance e, reject e < |u−v| and ignore phase for e ≥ u+v. Otherwise
the permitted phase around the measured phase difference has half width
2 asin(√((e²−(u−v)²)/(4uv))). Each integer wrap gives a straight strip
in the plane coordinates. Clip the prior rectangle against these strips
without choosing a nearest cycle. The algorithm pads phase constraints
by 64 machine epsilons times one plus the coordinate phase scale and
pads distance by 16 epsilons times the larger amplitude. Bounds are
numerical approximations. Recenter coordinates when possible.
Limits are |coordinate| ≤ 10¹⁰ nm, β from 1 to 10¹¹ rad/m, coordinate
phase scale ≤ 10⁷ rad per entry and S magnitudes ≤ 10⁶.

fit.regions is a union of convex polygons, possibly segments or points.
Keep vertices_nm to preserve correlations. bounds_nm contains marginal
ranges, witness_nm is one representative and max_residual is its largest
complex discrepancy across the rows checked. A single region can still
span the entire prior of a port. validated intersects those same regions
with separate holdout frequencies and retains the zero-based fit_index.
It is null if omitted or the fit was unsuccessful. This is a consistency
test of the full fitted set. A witness selected using holdout data
requires fresh data for predictive validation. Incompatible constraints
return an empty set and the rejecting entry. If the intermediate region
count exceeds max_regions (default 128, range 1–512), or a witness fails
a numerical check, the affected stage returns unresolved and null regions.

For the synthetic through, the two fit rows give total extension
300 or 1300 nm. The 800 nm check uses a second lead with twice the
propagation constant of the first. If x and y are outward extensions
in nm, x+2y must equal 400 modulo 800. For total 1300, x+2y ranges from
1300 to 1700, excluding every such value. For total 300 only x=200,
y=100 survives at zero error. These deliberately synthetic propagation
constants illustrate identifiability. Use independently characterized
lead dispersion for an instrument. Run `node tests/portplane.cjs`.

## 中文

[portdata](portdata.md) 用已知位置移动参考面，[portgauge](portgauge.md) 检查单频任意相位。
本模型要求同一对未知位置解释所有频率。两次标定之间器件不变，引线无损、
匹配且传播常数已知。两端按相同顺序使用功率归一的传播模，入射与出射基互为
时间反演，标定间保持相位基准。器件本身的 S 可随波长变化。

给出两个不同的 channels、数据来源 source 与传播模型来源 propagation_source。
已知位置 reference_planes_nm 和待求范围 target_bounds_nm 用各端口轴上的实验室
坐标，单位 nm，闭区间允许退化为点。outward_sign 指明向外方向使坐标增加
(+1) 或减小 (−1)。fit 至少两行，含可选 holdout 共 2 至 32 个不重复的正真空波长
wavelength_nm。每行给出两个正实数 beta_rad_m（rad/m），无量纲 reference_S 和
target_S 均以出射为行、入射为列，元素为 [实部,虚部]。每行 absolute_error
为各元素复差的合并上界，可取两次标定误差半径之和，全局 tolerance 默认另加
1e−9。传播常数校准误差见下节。已知坐标视为准确，未含增益变化或模式转换。

按 exp(−iωt)，延伸量为外向符号乘坐标增量再乘 10⁻⁹ m。每个 S 元素增加
两端 β 乘延伸量之和的相位，反射累加两次。若复差限值小于两幅值之差的绝对值则
不相容，达到幅值和则相位无约束。其余情况依上式由弦长得到容许角，将所有可能
整周对应的条带逐一与先验矩形求交。对数值舍入按上文加小余量，区间为数值近似。
坐标绝对值最多 10¹⁰ nm，β 在 1 到 10¹¹ rad/m 间，单项坐标相位尺度最多 10⁷ rad，
S 幅值最多 10⁶。宜将原点移近参考面。

fit.regions 是若干凸多边形的并，可退化为线段或点。vertices_nm 保留坐标相关性，
bounds_nm 仅为各轴范围，witness_nm 是一个可行代表，max_residual 给出该代表在
所检数据上的最大复差。即使只剩一个区域，某个位置也可能完全未知。validated
以另给的留出频率筛选全部拟合区域，fit_index 从零起算。无留出或拟合失败时为
null。经留出数据选取的点还需新数据独立验证。不相容时返回空集和冲突元素。
中间区域超过 max_regions（默认 128，可设 1 至 512）或代表点数值复核失败时，
该阶段返回 unresolved 和 null 区域。

合成直通例前两行只能辨识总延伸量 300 或 1300 nm。800 nm 留出行两端 β 比为
1 比 2，要求延伸量 x+2y 与 400 相差 800 的整数倍，单位 nm。总量 1300 时
x+2y 位于 1300 至 1700，整段排除。总量 300 时零误差解仅有 x=200、y=100。
这里人为选择传播常数以展示可辨识性，实际仪器须独立表征引线色散。

## Shared propagation calibration / 共用传播常数校准

```python
from os_photonics import solve
request = solve({"task":"examples"})["portplane"]
row = request["holdout"][0]
row["beta_error_rad_m"] = [0.01 * beta for beta in row["beta_rad_m"]]
r = solve(request)["result"]["validated"]["regions"][0]
print(r["bounds_nm"], r["witness_phases"])
```

Each row can supply beta_error_rad_m, two absolute half widths δ in rad/m
(default zero, 0 ≤ δ < nominal β). A point survives if **some** allowed
pair of propagation constants explains the whole row. The two port errors
and the errors at different wavelengths may vary independently. If they
share a material or clock bias this gives an outer enclosure. Specify
calibration provenance in propagation_source. The leads must still be
lossless and matched. Power attenuation is outside this model.

For each fixed sign of extension d, the one-way phase q lies between
βd − δ|d| and βd + δ|d|, with d in metres. Intersect each interval with
its unwrapped reflection constraint divided by two. Intersect both
unwrapped through constraints on q₁+q₂. The two individual intervals
must be nonempty and their sum must intersect the through interval.
Expanding each maximum and minimum yields linear half-planes in the two
coordinates. Thus one propagation constant per port serves reflection
and both transmission directions simultaneously. At zero extension
the phase vanishes regardless of calibration. The solver splits only
where needed at sign changes. Pieces can touch or overlap, so count
regions as geometric pieces, not distinct solutions. For rows with
nonzero calibration widths, witness_phases gives one feasible unwrapped
phase_rad pair at witness_nm, keyed by wavelength_nm. It does not
estimate the true dispersion.

In the installed example the fit still fixes x+y to 300 or 1300 nm.
With 1% holdout uncertainty the surviving branch has x+y ≈ 300 and
400/1.01 ≤ x+2y ≤ 400/0.99 nm within numerical tolerance. Hence the
coordinate bounds are about [−203.9604,−195.9596] and
[1096.0396,1104.0404] nm. A separate synthetic test permits each phase
in [0.9,1.1] rad. Reflections demand both equal 1.08 rad, while the
through signal requires a sum of 1.86 rad. Independent fits would pass
both. The shared calibration rejects the impossible combination.

每行可给 beta_error_rad_m，即两端 β 的绝对误差半宽 δ，单位 rad/m，
默认零，满足 0 ≤ δ < 标称 β。只需存在一对允许的传播常数使全行同时成立。
不同端口、不同波长的误差可各自取值。若共用材料或时钟偏差，结果只是外包络。
在 propagation_source 中记录校准来源。引线仍须无损匹配，未处理衰减。

对固定正负号的延伸量 d（米），单程相位 q 的范围为 βd ± δ|d|。与相应反射
展开相位区间的一半求交，再将两个单程区间之和与两个方向透射共同要求的区间
求交。每个单程区间及和的交集均须非空。展开最大最小值后得到坐标的线性半平面，
因此一个端口的反射和双向透射共用同一传播常数。零延伸时校准误差不贡献相位。
区域在必要处按延伸量符号分割，可能相接或重叠，区域数不能直接解释为解数。
存在非零校准误差时，witness_phases 按 wavelength_nm 给出代表点的一对可行
展开相位 phase_rad，不能据此确定真实色散。

安装示例将留出行传播常数的相对误差设为 1%。保留分支满足 x+y 约为 300 nm，
x+2y 在 400/1.01 与 400/0.99 nm 之间。两端位置范围分别约为
[−203.9604,−195.9596] 和 [1096.0396,1104.0404] nm。另一合成反例中每端
单程相位可在 [0.9,1.1] rad 内选择，反射要求两端均为 1.08 rad，而透射
要求和为 1.86 rad。逐项拟合都会通过，共用校准模型可识别矛盾。
