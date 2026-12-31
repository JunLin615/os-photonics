# Optical deposition history / 沉积光学监测

## Batch files and illuminated area / 批次导入与照明面积

From the checkout with Node 18+ and the Python package installed, run

```sh
python -m os_photonics.deposition examples/constants.csv examples/thickness.csv < examples/batch.json > batch-request.json
python -m os_photonics < batch-request.json
python examples/site_aperture.py
```

Keep both UTF-8 CSV originals and the generated request with SHA-256 digests,
source, instrument, kind (synthetic or measured) and batch. Use the exact
example headers. Supply passive n,k at unique vacuum wavelengths in nm per
material. Specify the material and nominal nm in JSON, each actual thickness
in nm once per site and zero-based layer in the map, repeating the site's
mm coordinates and positive weight consistently. The Python importer builds
a [tolerance](tolerance.md) scenario. The separate
[coherent projection](../examples/site_aperture.py) needs illuminated areas
in mm² and signed external OPD in m. The time history task below uses other data.

```python
import json
from os_photonics import solve
with open("batch-request.json") as f:
    q = json.load(f)
q["footprint"] = dict(source="synthetic slope bound", x_mm=[0,2],
    y_mm=[-.001,.001], shape=[128,1], slope_nm_per_mm=[37.5,0], error_nm=[0,0])
print(solve(q)["result"]["scenarios"][0]["footprint"])
```

离散权重 3:1 给出平均反射率 0.09 和合格率 75%。矩形内均匀照明的面积统计另算。
每层需要独立来源的厚度斜率上限和测点绝对误差上限。不能从两个测点推断全片斜率上限。
合格表示同时满足工艺约束和局部加权功率限制。未决面积保留在区间中。

For each layer assume a nonnegative thickness field with Euclidean Lipschitz
constant L in nm/mm over the sites and rectangle. Reject pairs differing by
more than L times separation plus twice the layer's site error e. Otherwise
the maximum of zero and all lower cones d−e−Lr is itself feasible. On each
of nx by ny equal cells intersect [d−e−LD,d+e+LD] over sites, D the farthest
corner distance. Propagate the independent layer boxes through the transparent
propagating [reflection bounds](marginbound.md) for each optical sample.
Average powers locally, classify whole cells against the same limits as the
sites, then average over area. Bounds may be loose due to lost correlations,
finite plate phase, data errors and cell size. Refine both axes to check.
Floating point, fixed coordinates, local planar optics, no diffraction,
no probability of production yield. Retain the inputs for traceability.

One feasible strip has H thickness 150−37.5x nm and L thickness 200 nm.
At 600 nm the latter disappears optically. With u=πx/4,
R=9 sin²u/(16+9 sin²u). Integration over x=0…2 mm gives 1−4/5=0.2.
The R≤0.1 threshold comes before the thickness cutoff and gives area
fraction 2 asin(4/9)/π up to power tolerance. The example encloses these
values in [0.19857,0.20145] and [0.28906,0.29688] respectively.

### Two-sided coating files / 双面膜厚图

For a finite plate put back_layers next to layers in the batch JSON.
Use the same layer schema, with rear layers ordered from substrate to
exit. Put substrate_thickness_nm and coherence in conditions. Move any
old conditions.back_layers to the top level and supply the corresponding
CSV rows. Number front layers then rear layers continuously from zero.
Each site needs both faces in one registered surface frame. The substrate
is excluded. Run `python -I tests/deposition_files.py` after installation.

Use `from os_photonics.deposition import site_map` and set
`receiver["calibration"]["site_map"] = site_map(batch)` to transfer
the original offsets to [coating_batch](coating_batch.md). The
coherent reflected_pupil adapter accepts semi-infinite substrates only.
Earlier versions could discard finite plate settings there.

有限板后膜 back_layers 与 layers 同级，按基板至出口排序，基板厚度和
相干条件放入 conditions。旧 conditions.back_layers 请移至顶层并补齐
CSV 实际厚度。层号从零起先前膜后后膜，不含基板，各点两面须已配准。
可用 site_map(batch) 向接收机传递原始厚度偏移。reflected_pupil 仅支持
半无限基底，旧版可能丢失有限板参数。

### Clipped Gaussian / 偏心与裁剪

Continue the strip calculation with a separable Gaussian incident on the
coating plane. The two radii are 1/e² **intensity** radii in surface mm.

```python
for cx in ([0,0], [0,.05], [2,2]):
    q["footprint"]["gaussian"] = dict(center_x_mm=cx, center_y_mm=[0,0],
        radius_mm=[.5,.001], power_W=1)
    print(solve(q)["result"]["scenarios"][0]["footprint"]["gaussian"])
```

At either edge about 0.477250 W reaches the rectangle. Moving the center
from x=0 to x=2 mm changes the reflected bounds from 8.966–9.890 mW
to 167.338–167.792 mW. At x=0 a 10 mW ceiling holds under the stated
assumptions. With x anywhere in [0,0.05] mm the upper bound rises to
13.282 mW. The linear H profile at 0.05 mm actually exceeds 10 mW by
independent midpoint integration in the installed smoke check.

Each cell receives the product of two erf differences divided by four.
Each axis attains maximum mass at the allowed center nearest the cell
midpoint and minimum at a far endpoint. Bound the aperture separately and
intersect complementary powers using that common captured mass. Intervals
can widen when different cells favor different center positions. Numerical
pads of 5e−14 per axis and 1e−11 in summed power fractions limit tail
resolution. No formal rounding guarantee. Area statistics are unchanged.

总入射功率定义在整个平面。口径外功率去向未知，不计作膜吸收。
on_passing_area_W 是落在合格区域的入射功率。各通道区间端点不能任意拼接。
假定所有光学样本共享给定光斑，忽略相干衍射和探测器截光。

### Split reference before the coating

With the 128-cell strip and 1 W beam above, set center_x_mm=[0,.05]
and add this object inside gaussian as split_sensor:

```json
{"axis":"x","source":"synthetic","edges_mm":[-0.3,0,0.3],"left_e":[9999,10001],"right_e":[9999,10001],"saturated":false,"simultaneous":true}
```

The two effective electron intervals must include dark subtraction
and relative gain calibration errors. A common unknown positive scale
cancels. Both halves span the same orthogonal extent, share a timestamp
and see a calibrated image of the **incoming** beam in coating mm.
edges_mm gives the low edge, split and high edge along x (or y).
The reference aperture and the product area can differ. In this example the beam width,
registration between planes and split location are fixed here.

For increasing center, the ratio of the two Gaussian densities at any
two centers is monotone across the sensor. Consequently the right/left
mass ratio increases, even after clipping. Bisection eliminates only
centers outside the ratio interval using padded finite-aperture masses.
The output registration gives the retained outer center interval.
Readings must be simultaneous, positive and unsaturated. Contradictions
or a numerically dark reference aperture raise errors. No correction
is available for unknown differential gain or a distorted beam.

For this synthetic split, the retained center range is about 0–0.000047 mm.
The 10 mW reflected-power ceiling now holds for the stated thickness
assumptions. The counts are hard calibration intervals, with no Poisson
coverage implied. Do not use reflected counts as the reference.

### Beam radius uncertainty

Either entry of radius_mm can be a positive [minimum, maximum] interval.
For a fixed radius the greatest cell mass occurs at the nearest allowed
center to its midpoint, and the smallest at the farthest. For the
maximizing center outside the cell, let A and B be the nearer and farther
edge distances. Also test the stationary radius
sqrt(2(B²−A²)/log(B/A)). A centered beam integrated from 1 to 2 mm has
a larger captured fraction at 2.942 mm than at either 1 or 5 mm.
For nodal loads the conditional mean on an uncertain axis is bounded
by the entire cell. Different cells can overestimate the joint range.

For a symmetric split reference with center on the right, the right
interval has stochastically smaller distances to the center. In the
common distance range each half contributes one copy of the same
Gaussian density. Extra right mass is closer and extra left mass farther.
Thus the derivative of log(right/left) with respect to 2/w², the difference
of left and right conditional mean squared distances, is nonnegative.
Reverse signs for a left center. Check both width endpoints. Unequal
halves use conservative independent mass intervals instead.

With radius_mm=[[0.46,0.54],0.001], the same synthetic split readings
still constrain the x center below 0.000054 mm. Yet at zero offset and
0.54 mm radius the feasible linear thickness profile reflects about
10.829 mW. The centered 0.50 mm case gives 9.417 mW. Tight position
calibration alone cannot establish that the part meets 10 mW.

### Independent width measurement

Keep the split sensor and variable radii above. Add a separate slit
reference to gaussian:

```json
{"axis":"x","source":"synthetic aperture","edges_mm":[-0.25,0.25],"incident_fraction":[0.68268,0.6827],"simultaneous":true,"saturated":false}
```

The given axis is the restricted coordinate. The slit covers the full
beam in the orthogonal direction. Supply an absolute interval for power
inside the slit divided by the simultaneous incident reference power
over the full beam, including differential calibration. Map the slit
edges to the coating plane before use. The slit must contain the entire
retained center range. Under that condition both half integrals decrease
as the radius grows. Invert their total using the extreme center positions.
The output width_readout is an outer interval. Correlations with center
are discarded and feasibility of a particular joint pair is not implied.

The reference fraction 0.68268–0.68270 retains roughly
0.499989–0.500010 mm. It excludes the 0.54 mm counterexample and
restores the 10 mW reflected bound for the synthetic strip.
This conclusion assumes a separable Gaussian and the supplied geometry,
thickness slope and power. A saturated or inconsistent slit cannot
supply this calibration.

### Reference image transfer

Run `python examples/beam_transfer.py`. The synthetic example reads the
original two CSV files and batch metadata. Optional reference_offset_mm
in gaussian contains source and signed x,y intervals. Both pickup sensors
share a single image. After mapping to surface units and axes, the
convention is **reference center = coating center + offset**.
A missing offset assumes exact alignment. The split constraint is
applied in the image plane, then the slit, before projecting the
retained center back to the coating. Radii are common to both planes.
No magnification uncertainty, rotated ellipse or defocus is modeled.

The same centered pickup and 0.5 mm radius are compatible with x=0
and offset 0, or x=0.05 mm and offset −0.05 mm. The two linear-profile
witnesses lie on opposite sides of 10 mW. Even precise width and split
measurements cannot remove this geometric ambiguity. The application
checks the known-offset limit and both witnesses against the returned
intervals.

### Absorbing layers / 分层吸收

Use `footprint.method="taylor"` with transparent, propagating exterior
media and front coatings only. Pass `layer_span=[1,2]` for the second
film (zero-based, end excluded). The footprint reports total A and
selected_A separately. The optional Gaussian block also reports absorbed_W
and selected_absorbed_W. A power limit on A still applies to the whole stack.

At each sampled wavelength evaluate the indices, then apply complex Taylor
bounds for the two widest thickness coordinates, carrying the remaining
uncertainties in the disk remainder. Sum signed slopes across rays sharing
the same thickness before bounding them. Intersect R,T,A with energy
balance. Selected absorption uses net normal flux through both cuts,
including interference inside lossy media. See [band bounds](bandbound.md).
Large thickness ranges can give trivial bounds. Refine the grid and check
the effect of site errors separately.

The [installed test](../tests/smoke.py) (search for loss_reference) replaces
H,L by synthetic constants 2+0.1i and 1.5+0.06i. With a 1 W beam at x=0,
one third 600 nm 30° s and two thirds 550 nm 45° p, absorbed power lies
in [223.66,224.44] mW, of which [84.54,84.75] mW reaches the second film
as absorption. An independent characteristic matrix propagates the fields
back from unit transmitted E along a feasible linear thickness map.

分层吸收是指定膜段两侧净通量之差。口径外功率、膜内吸收、转化为热的比例和
热源的空间分布需分别记录。这里没有假定热化效率或温升。

### Different spots at different wavelengths

Use footprint.ray_beams **instead of** footprint.gaussian if the illumination
changes with the optical sample. Specify source, total incident power_W
before clipping and profiles in the order of samples (up to 64). Each
profile repeats wavelength_nm, angle_deg and polarization for validation,
then supplies center_x_mm, center_y_mm and radius_mm as above. Split and
slit readings must be specific to the corresponding sample. Do not put
power_W on individual profiles. Only samples weights apportion total
power. No interference between samples is included.

The returned ray_beams reports per-sample and total optical watts.
All samples encounter the same site-constrained thickness boxes. Summing
separate optical intervals can lose common-thickness correlations.
Area pass fractions remain the spatially uniform reference test and
are not a local pass criterion for the changing spectral mixture.
This path does not produce nodal loads.

With the two absorbing-film samples above, set x centers in mm to
(0,0), (0,2), then (2,0). The intercepted power remains 477.25 mW.
Second-layer absorption runs about 84.52–84.78, 87.17–87.39 and
79.48–79.71 mW respectively. Moving the 550 nm spot alone can cross
an 85 mW limit even though **total** absorption falls. See colored_strip
in the installed test for the spectral and spatial quadrature check.

### Known incident spot and spectral marginals

If the association is unknown, replace ray_beams by
footprint.spot_marginals. Supply source, total uncut power_W,
quantity (R, T, A or selected_A with layer_span), and spots. Each spot
has positive weight, center_x_mm, center_y_mm and radius_mm. These are
known Gaussian templates in the coating plane. Their relative weights
and the optical samples weights are separate marginals of the incident
power. An optional allowed matrix (spot rows, sample columns) excludes
only independently ruled-out associations. No independence assumption.

The coupling result gives fraction intervals per template/sample pair,
the outer range_W over transport plans, and lower and upper assignments.
Each assignment includes its own re-evaluated power interval. The
transport dual bounds apply to the interval costs. A common thickness
map may prevent simultaneous attainment of several cell extremes.
Use the individual flow intervals to check whether different admissible
joint distributions actually change the decision.

Example with equal spot weights and the two samples above:

```json
{"source":"synthetic","quantity":"selected_A","power_W":1,
 "spots":[{"weight":1,"center_x_mm":[0,0],"center_y_mm":[0,0],"radius_mm":[0.5,0.001]},
          {"weight":1,"center_x_mm":[2,2],"center_y_mm":[0,0],"radius_mm":[0.5,0.001]}]}
```

One assignment places the entire 600 nm sample on the second spot,
giving 80.148–80.355 mW in layer two. The other places it on the first,
giving 86.510–86.729 mW. Both have the same spatial and spectral
marginals. A wavelength-resolved image or equivalent independent
information could distinguish them. Equal integrated power cannot.

### Wavelength-selective pickup

To constrain the preceding association, put this monitor inside spot_marginals:

```json
{"source":"synthetic calibrated image","wavelength_nm":600,"response":[0.9,0.1],
 "range_W":[0.03,0.04],"simultaneous":true,"saturated":false}
```

Use calibrated equivalent watts for a reference upstream of the coating.
The pickup responds only to the indicated line. Each response is the
fixed collected fraction for one template, independent of polarization
and angle at that line. Account for any splitting or gain in converting
the readout to the beam's power scale. The pickup does not subtract
power from the specified illumination. Out-of-band leakage or unknown
spot-dependent gains would require new calibration bounds.

If t is the power fraction of the 600 nm line on spot one, the reference
is (0.1/3 + 0.8t) W in the 1 W example. At 30–40 mW, second-layer loss
is at most 80.514 mW. At 290–300 mW it is at least 86.271 mW.
400–420 mW exceeds even the attainable pickup maximum and returns
incompatible. Inspect status before using a range. An unresolved
transport optimization gives no conclusion.

### Pickup leakage can undo that distinction

For exactly two spots, each response may be a hard [low,high] interval.
Optional background_response gives a second such pair of entries, one
per spot, common to the remaining wavelengths. The four coefficients
vary independently within their ranges. Use a conservative outer box
if the calibration is correlated. All fractions refer to equivalent
monitored power with the same scaling as the beam.

Let p₀,p₁ be the two spot fractions and Q the monitored line fraction.
The grouped incident fractions for monitored and other wavelengths,
by spot, are t, p₀−t, Q−t and p₁−Q+t. Their dot product with the four
responses is linear in t. Intersect bounds from the lowest and highest
possible readings before optimizing transport. A numerical pad of 1e−13
in incident fraction is used for those two inequalities.

For 290–300 mW and response [[0.89,0.91],[0.09,0.11]], set
background_response to [[0,0.005],[0,0.005]]. At least 31.25% of
incident power must then be 600 nm on the first spot and the selected
layer exceeds 86.11 mW. Raising both background ceilings to 0.4
permits both original assignments. At nominal responses 0.9 and 0.1,
one gives 300 mW with a common background response of 0.4 and the other
with zero. These are different admissible calibrations for one observation.

### Common scale and a nonflat normalization channel

For two spots, replace monitor.range_W by this monitor.ratio object.
The outer response and background_response still describe the numerator.

```json
{"numerator_e":[2250,2250],"denominator_e":[2500,2500],
 "response":[0.8,0.2],"background_response":[0.1,0.1]}
```

Both intervals describe simultaneous, linear, dark-corrected equivalent
electrons under the same unknown positive conversion scale. Include any
relative gain uncertainty. The incident power for the coating is still
specified separately. No shot-noise confidence level is implicit.

Obtain the interval of count ratios by opposite endpoints. For the
lower test multiply the upper reference response by the upper observed
ratio and compare with the minimum numerator. Reverse endpoints for the
other test. Both inequalities remain affine in t. Refuse a denominator
interval containing zero or a potentially dark modeled reference.
Use independently variable calibration boxes, not an assumption about
statistical independence. Known parameter correlations can tighten them.

With numerator responses [0.9,0.1] at 600 nm and zero elsewhere,
the above ratio gives (0.1/3+0.8t)/(0.4/3+0.6t)=0.9, hence t=1/3.
An identical second channel and equal readings would leave all t
possible. Scaling both count intervals equally cannot resolve that case.

### Counting statistics before ratio formation

Run `python examples/spot_counts.py`. For a local request use
`os_photonics.spot_counts.prepare(case, observation=observation)`
or pipe a JSON object with case and observation into
`python -m os_photonics.spot_counts`. A prepared result includes a
complete request to pass to solve. Preserve the original raw pair.

This control uses one simultaneous pair of raw Poisson electron counts.
Use mean dark bounds in electrons per exposure, exact linear common scale
and no clipping. For a preselected pair, invert two one-sided Chernoff
tails on each total mean at α/4 per tail, then subtract the dark intervals.
With probability at least 1−α the rectangle contains both signal means
under the model. This union bound does not require independent channels.
It is not simultaneous across a series of adaptively chosen exposures.
A reference interval reaching zero leaves the result unresolved.
Read noise, dead time and uncertain relative spectral calibration require
separate modeling.

For synthetic observations 2250/2500 at α=0.05 the selected layer
interval is about 84.47–86.73 mW, crossing 85 mW. A separate scenario
with 225000/250000 at the same optical power but more counts has a
lower bound of 86.25 mW. The raw ratio alone cannot express this
difference. These are confidence-based constraints, not hard guarantees.

### Surface loads / 表面节点载荷

With both packages installed (Physics
[c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)),
run `python examples/batch_loads.py`. Optional `gaussian.diagonal` "02"
or "13" enables nodal_absorbed_W for four corners ordered lower left,
lower right, upper right, upper left in surface x,y. The rectangle matches
the aperture exactly. When layer_span is present the nodes refer to that
span alone. The example projects to bench z=0 with x,y converted from mm
to m, +z incidence and outward −z triangles. Unit local thermalization is
an explicit example assumption. These bounds are marginal, so never send
the four upper endpoints as one load case.

On the 02 split, node 2 has shape function min(u,v) in unit coordinates.
The opposite pair of nodes on the other diagonal use convex positive parts.
Within a cell the separable Gaussian has independent coordinates. Conditional
means of each truncated normal increase with beam center. Evaluate them at
the center limits using Gaussian endpoint densities. Bound the expected
shape function between its value at the means and the bilinear corner
interpolant there by Jensen's inequality in each coordinate. Multiply the
result by the cell mass and absorption bounds. Small tails fall back to
geometric cell limits. The example independently integrates the survival
function of the minimum and checks the effect of replacing the Gaussian
by a cellwise uniform heat flux in Physics.

合成 2 mm 方片吸收约 279.43 mW。对角线端点约分到 104.56 mW，
若整片均匀分布则为 93.14 mW。总功率守恒不足以验证节点分配。
16×16 网格的节点区间宽度小于 0.34 mW。这里只验证表面投影，未求温度或体内热扩散。

### Signed path sensitivity / 带符号光程响应

In the same example set `gaussian.influence` to a source string and four
`opd_m_per_W` values in the same node order, as a JSON object. Each
coefficient is a prescribed linear change in sample minus reference
optical path per absorbed watt, including any double pass and conversion
factors. Hold reference planes and conditions fixed. The response is
`gaussian.influence.opd_m` in the result. No mechanical calibration or
transient heat solution is implied.

For normalized x,y coordinates u,v the interpolated response is
k₀+(k₁−k₀)u+(k₃−k₀)v+(k₀−k₁+k₂−k₃)N₂. Here N₂ is min(u,v) on 02 and
max(0,u+v−1) on 13. Use this expression for the common cell absorption
floor and allow any remaining absorption to correlate with the extreme
signed influences. This preserves exact cancellation of the diagonal term
for a linear ramp. Multiplying an uncertain signed mean by the total
absorption can miss correlations within a cell.

合成系数 [−1,1,1,−1] µm/W。固定横坐标 1.05 mm 时，尽管单格各节点独立
上下界组合无法判别符号，截断高斯一阶矩给出 +10.7891 nm。镜像位置反号。
横坐标只知在 [1.04,1.06] mm 时，两端可行解分居 10 nm 两侧，不能确认达标。

## Time history / 时间历程

```python
from os_photonics import solve
case = solve({"task":"examples"})["deposition"]
for h in (2, 1, .5):
    r = solve(dict(case, quantum_nm=h, max_tick=int(500/h)))["result"]
    print(r["chi2"], r["path"][-1]["possible_ticks_nm"])
```

Offline inference from a stored record, without instrument control.
At time zero the new layer has zero thickness. At each positive time_s
it precedes the existing base.layers, viewed from the deposition side.
Use a [film](film.md) or [backside](backside.md) base and a known layer
material n. The material model is fixed during growth. The common
source, instrument, specimen and kind (synthetic or measured) apply
to every frame. Observations have unique ids, fit or holdout split,
quantity R or T, value, positive independent sigma and weighted
[samples](calibrate.md) at that time. Every frame must include fit data.
rate_nm_s limits the mean rate between successive frames. It is not a
penalty favoring any particular rate.

Search integer ticks from zero through max_tick, each quantum_nm thick.
Accumulate squared standardized residuals. A sliding minimum computes
the cheapest feasible predecessor for every tick. A reversed pass computes
the cost of the best continuation. Retain a tick if the sum is within
delta_chi2 of the best complete path. possible_ticks_nm lists consecutive
runs of **grid points**. Arbitrary combinations across frames may be
incompatible. final_stack uses a single best path. Holdout readings
only score this path. A tie is not resolved by the validation data.

No temporal drift, uncertainty in optical constants or correlated errors
are included. Use the calibrated rates and instrument model appropriate
to the specimen. no_grid_path may indicate an inadequate grid. Repeat with
a smaller step and larger maximum thickness before interpreting ambiguity.

合成见证片的折射率为 2，监测波长 600 nm，入射和出射均为空气。
仅保留最后一帧时，1 nm 格点给出 146–154、296–304、446–454 nm
三组解。联合四帧和 0.4–1.6 nm/s 的速率范围后，终点只保留
296–304 nm；步长减半后为 295.5–304.5 nm。400 nm 留出读数不参与选解。
这些离散集合不是连续置信区间，也不能自动转用于另一块样品。

## Shutter integration during growth / 生长期间的有限曝光

```python
from os_photonics import solve
q = {"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.2],"delta_chi2":1,"frames":[{"time_s":30,"observations":[{"id":"0","split":"fit","quantity":"R","value":0.08781409693433817,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[10,30]}]},{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.2934895302912123,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[40,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}]}
for h in [1,.5,.25]:
    fit = solve(dict(q,quantum_nm=h,max_tick=int(75/h)))["result"]
    print(fit["chi2"],fit["path"][-1])
```

Optional window_s=[open,close] on a fit or holdout reading uses a
rectangular exposure in the same seconds as time_s. Keep it inside
the preceding frame interval, starting at zero for the first frame.
A missing window retains the instantaneous endpoint. Assume constant
growth rate **within each interval** and stationary incident weights.
For growth stages use the local stage clock. Final probes remain static.

Precompute a cumulative integral of power linearly interpolated
between thickness ticks. Integrate the two partial edge segments
separately. A stationary thickness has its tabulated power. The
observation now scores a pair of successive thicknesses, so visit
each rate-admissible edge in both directions in the path search.
The work estimate for finite-window fit transitions is limited to
two million per layer. Multilayer growth counts a conservative
square of the grid width for each such frame in its prefix budget.
Refine the grid to assess interpolation and rate quantization.
The result is conditional on this within-frame growth model.

合成等速 1 nm/s。两帧分别在 10–30 和 40–60 s 积分。以空气两侧、
n=2 的单膜为例，R=1−16/(16+9 sin²(πd/150))。前 75 nm 内用
透射原函数 120/π atan(1.25 tan(πd/150)) 生成读数。三档网格均
得到 30、60 nm。删去曝光窗口后，0.25 nm 网格却给出 20.25、
49.25 nm，拟合读数各差不到一个标准差，但留出的 60 s 瞬时读数
差约 44.35 个标准差。没有实测噪声或膜料漂移。

## Time per thickness step / 帧内非匀速

```python
from os_photonics import solve
data = {"task":"deposition","source":"synthetic monitor","kind":"synthetic","instrument":"ideal","specimen":"air witness","base":{"substrate_n":1,"layers":[]},"layer":{"n":2},"quantum_nm":1,"max_tick":75,"rate_nm_s":[0.5,1.5],"delta_chi2":1,"frames":[{"time_s":60,"observations":[{"id":"1","split":"fit","quantity":"R","value":0.16189742623011072,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}],"window_s":[0,60]},{"id":"end","split":"holdout","quantity":"R","value":0.33721549620917757,"sigma":0.001,"samples":[{"angle_deg":0,"wavelength_nm":600,"polarization":"s","weight":1}]}]}],"rate_model":"tickwise"}
for rate_model in ("constant", "tickwise"):
    row = solve(dict(data, rate_model=rate_model, quantum_nm=.25, max_tick=300))["result"]["path"][0]
    print(row["possible_ticks_nm"],row["readings"])
```

rate_model defaults to constant. With tickwise, require positive rate
limits and one or two integrated **fit** readings covering each entire
frame interval. Other readings are instantaneous at the endpoint.
Allow rates to change at each thickness tick. Include the model in
each growth stage that uses it. Partial shutters and more than two integrated
channels need a different joint optimization.

For a transition through n ticks, assign each tick h/vmax to h/vmin
seconds. Optical power is linearly interpolated within a tick, so its
time average there is the mean of its two endpoint powers. Starting at
the minimum duration, allocate remaining time in increasing or decreasing
order of tick means to get both exact extremes on this grid. Interpolate
the duration vectors to reach the closest power to the observation.
profile.seconds_per_tick is one witness in growth order. No rate smoothness
penalty, pauses or sub-tick variations are included.

Use supported on endpoint holdouts to inspect the predicted hull and
smallest absolute standardized residual across retained ticks of **this**
path search. A hull may span gaps. A good match to one retained tick
does not imply a joint fit to all holdouts. A growth history replayed
at a fixed terminal tick is conditional on that endpoint and its prefix.
The original holdout_chi2 continues to score only the selected path.

60 s 匀速合成曝光对应 60 nm。允许每个格点改变速率，0.25 nm 网格下
保留 47–73.5 nm。首个最优解为 47 nm，留出瞬时反射率偏差超过
50 个标准差，60 nm 同样可行且与留出值相符。不能据首个最优解
排除整个模型。测试另枚举跨越非单调条纹的六步时间分配顶点。

### Simultaneous full-frame wavelengths / 同步双波长

Extend data above with a second observation before calling solve.

```python
data["frames"][0]["observations"].append({"id":"other","split":"fit","quantity":"R","value":0.22540171584659274,"sigma":0.0005,"samples":[{"angle_deg":0,"wavelength_nm":400,"polarization":"s","weight":1}],"window_s":[0,60]})
out = solve(data)["result"]
print(out["path"][0]["possible_ticks_nm"],out["path"][0]["profile"])
```

Each feasible duration vector now gives a point in the two-dimensional
plane of standardized residuals. The same durations apply to both
wavelengths. Minimize squared distance to zero in this convex polygon.
At residual r, obtain the vertex v minimizing r·v by sorting projected
tick costs. Add that point to the current vertex or segment and retain
the closest face of their convex hull. A triangle containing zero gives
a feasible exact fit in real arithmetic. Store convex weights and
recompute both responses from the resulting physical durations.

The suboptimality is bounded by min(|r|², 2r·(r−v)) by convexity.
Stop at gap_chi2 ≤ 1e−8(1+|r|²), otherwise report an error after
64 iterations. Widen the retained path threshold by projection_pad_chi2
to cover these local gaps. This is a numerical estimate without
directed rounding. See tests/deposition.cjs for an independent
enumeration of six-step duration vertices and every joining segment.

合成例使用 600 和 400 nm 同时监测。1 nm 网格下分别拟合保留
47–73 和 44–75 nm。各自选择速率再取交集会把 47 nm 判作可行。
同一时间分配下只保留 53–66 nm。profile.predictions 顺序与 ids
一致。独立标准差是建模假设，实际通道共用标定偏差时需另行处理。

### Spectral power share on a common footprint / 同一光斑配对的谱线占比

Run `python examples/spot_counts.py`. Set `footprint.spot_marginals.share_nm`
to one sampled wavelength. The returned `coupling.spectral_share.range`
bounds that line's share of the requested power quantity over all
angles and polarizations. This is an optical power ratio before detector
weighting. A possible dark output leaves the share unresolved.

For a lower endpoint use the lower target coefficients and upper
complement coefficients, reversed for the upper endpoint. With S the
line contribution and D the total, optimize S−uD over the same transport
plan including any pickup constraint. Update u to the resulting S/D.
The terminal transport dual bounds the signed residual per incident watt.
Divide any adverse residual including numerical padding by the global
lower bound on D per incident watt. The low/high flows use coefficient
enclosures. A single thickness map need not attain their values.
The 32-iteration limit and numerical guards can leave a result unresolved.
No directed rounding or clipping correction beyond the modeled aperture.

合成条带改查透射功率。600 nm 分量最小时，550 nm 分量取不到自己的
最大值。独立拼接得下界 27.347%，同一配对得 27.778%–31.968%，
可确认达到 27.5%。仅凭两组边缘分布不能确认达到 31%。加入上述
高计数监测后再检查 31%，沿用其条件和单次统计覆盖范围。示例独立
枚举一维可行线段的两个端点核对无监测解。占比按瓦计算，未换算成
光子数或电子数。

### Primary electrons after the coating / 膜后初级电子

For R or T add the following to the same spot_marginals object.

```json
{"share_nm":600,"detector":{"source":"synthetic receiver","uniform_over_rays":true,
 "lines":[{"wavelength_nm":600,"qe":[0.39,0.41]},{"wavelength_nm":550,"qe":[0.79,0.81]}]}}
```

Run `python examples/spot_counts.py`. Use only for full collection of the
specified port with QE bounds covering every modeled position, direction
and polarization at each wavelength. Supply a fraction or an ordered pair.
An omitted wavelength is listed in missing_nm with QE [0,1]. No spectral
interpolation. uncalibrated_W bounds total collected power affected by
those gaps. The primary_e_s interval uses P λ QE/(hc) for vacuum λ in m
and power in W. detector.spectral_share describes the fraction of expected
primary electrons. The sibling spectral_share remains a fraction of watts.
A possible zero total leaves the fraction unresolved. The example uses
1 W for normalization only. This is a linear model before gain, dark
current, counting noise or saturation. It assumes at most one primary
electron per photon.

两条谱线的合成标定给出 600 nm 初级电子占比 16.807%–21.014%，
低于 25%，而其光功率占比超过 25%。去掉 550 nm 标定后，有
161.82–165.59 mW 未标定，无法再作相同判断。两条均缺时，总电子率
下界为零，占比未定。输入监测的统计误差与输出端电子率的模型范围分开。

### Receiver check after design / 设计后的接收端检查

Run `python examples/robust_dichroic.py`. The existing discrete angular
and spectral challenge retains D500 and D510. As an additional synthetic
use case take equal uncut incident watts in 532 nm p at 50°, 650 nm s
at 40° and 800 nm p at 45°. Two equally weighted Gaussian spots share
1 mW before clipping. Association with rays is unknown. Each layer varies
by ±1% at the strip ends, with slope capped at 0.01000001 times its
nominal thickness per mm (slight slack for floating point). No back face.
Full collection with primary QE 0.8, 0.4 and 0.2.

| Candidate | 532 nm fraction of transmitted watts | Fraction of primary electrons |
|---|---|---|
| D500 | 4.37–6.14% | 9.15–12.63% |
| D510 | 2.74–3.58% | 5.70–7.38% |

Rounded 64-cell results. Both 16 and 64 cells give the same decision
against an illustrative 8% ceiling. For one allowed linear thickness
map a separate characteristic matrix and 512-point midpoint integration
check each spot/ray coefficient. This does not prove interval tightness.

原离散筛选保留两种候选。按上述三条光线的透射功率占比判断，两者
都低于 8%。按激发光贡献的初级电子占比判断，仅 D510 满足此例上限。
该结论只覆盖指定离散照明、合成材料、半无限基底和标定条件。
没有覆盖连续波段、真实批次或探测器饱和。

### Can one glass thickness cross the limit? / 共用基片厚度

Continue the same D510 replay with a bare back surface in air. At zero
round-trip coherence, the predicted primary fraction at 532 nm is
5.87–7.60%. With full coherence and unrestricted phase the enclosure
is 4.36–9.91%. Independent extremes of three phases may be unreachable.

Use the linear map above and assign fractions (1, 1/2, 0) of the
532, 650, 800 nm inputs respectively to the left spot. This satisfies
both marginals. Include the same glass layer in every characteristic
matrix, replacing the semi-infinite glass load by air. A uniform
500.000 µm glass plate gives 6.14416%, 500.100 µm gives 9.01481%.
Changing integration from 128 to 256 midpoints moves either fraction
by less than 2×10⁻⁷. These are examples within the phase envelope,
not extrema or a guarantee for a nominal plate with unknown thickness.

This is a local plane-wave test, coherent within each stack, incoherent
between spatial samples and lines. It omits lateral walk-off, diffraction,
surface wedge and any finite spectral linewidth in the coherent examples.
The mm footprints weight local responses. They do not establish return
overlap for a physical glass plate. A finite beam may need a field model.

D510 裸背面在非相干假设下仍满足本例 8% 门槛。相干时，保持同一入射
分配和面内厚度图，仅改变三条谱线共用的玻璃厚度即可跨过门槛。
这是局部平面波的相位敏感性对照，未验证有限光束往返后的横向重合。

### Finite strip with displaced returns / 有限条带走离

Run `python examples/strip_return.py`. Use
`os_photonics.strip_return.propagate` or pipe one JSON object into
`python -m os_photonics.strip_return`. All lengths except the fractional
slope are nm, incidence is in degrees. The center and edges are signed
surface coordinates. Example:

```json
{"source":"synthetic","layers":[{"n":2,"thickness_nm":100}],
 "substrate_n":1.52,"thickness_nm":500000,"wavelength_nm":532,
 "angle_deg":45,"polarization":"s","edge_nm":[-1000000,1000000],
 "center_nm":0,"waist_nm":300000,"slope_per_mm":0.01,"panels":4}
```

Use a transparent reciprocal front stack and bare glass back in air,
positive x incidence. Multiply every coating thickness by
1+slope_per_mm × x_mm. Normalize film transmission by flux, keeping
its phase. For each coating encounter unitarity gives reverse reflection
−conj(r)t/conj(t). Add the incident Gaussian and the delayed return
through this local two-port. The rigid field envelope exp(−((x−center)/waist)²)
advances by d tan θ_glass per crossing with carrier phase kz d, no
additional translation phase. Side exits do not return. R, T, side and
missed are fractions of uncut incident power per unit transverse length.
No y clipping. A missed ray never enters. Side flux leaves after entering.

Integrate independent paths starting over one round-trip displacement,
splitting whenever the final surface changes. Each subinterval uses
panels equal subdivisions and eight-point Gaussian integration.
quadrature_error checks only incident normalization. balance_error checks
flux bookkeeping. Neither estimates the output integration error. Refine
panels and verify significant outputs. A wide uniform strip is checked
against the analytic Gaussian overlaps of walkoff. For a strip narrower
than a single displacement no light reaches the back face.

每次回到前膜时使用该位置的实际厚度。有限边界按无回返的开口处理。
本例分别核对边缘流出、未入射、反射、透射，前两者均不计作吸收。
模型忽略传播衍射、涂层角度变化引起的包络变形、侧壁反射及边缘散射。
面内梯度可改变局部相位，未追踪由此造成的新传播方向。仅作刚性包络
假设下的相干对照，不能代替有限器件全波收敛检查。

For D510 assume mutually incoherent spots and lines, with coherent
returns within each spot. An independent Fresnel recursion integrating
over rear-face positions gives pump electron fractions 10.11118% and
10.52001% for 500.000 and 500.100 µm. Both now exceed 8%. In particular
the 800 nm beam starts near the positive edge and loses substantial
power through the side. This comparison changes both the overlap
and the collecting geometry. It does not isolate either effect alone.

D510 两个光斑彼此不相干，各斑内部往返相干。计入走离与条带侧边后，
两种共用厚度的电子率占比都超过 8%。不能沿用无走离例对较薄基片的判断。

### Two spots on one line / 同谱线双光斑

Supply optional `partner={"center_nm":700000,"weight":0.5,"gamma":[1,0],"radius":1}`.
The two inputs share direction, polarization, waist and frequency.
weight is the partner fraction before interference. gamma is the complex
degree of coherence ⟨conj(left) right⟩ for unit variance inputs. Bound
its modulus by radius ≤1. Preserve the *total* incident power even when
the Gaussians overlap. A disk allowing near-total incident cancellation
is rejected.

Each output in ports has a value for gamma and a range over its disk.
For diagonal contribution a and cross coefficient z, the normalized
power is (a+Re(γz))/(1+β Re γ). Here β is twice the geometric mean
weight times the full Gaussian overlap. A trial level v intersects the
disk iff |v−a| ≤ radius |z−βv|. Solve the quadratic for both extremes.
The range applies to this quadrature. Different outputs need not reach
their extremes at a common phase.

In the same script, the 650 nm pair uses equal weights. With coherent
in-phase illumination the 532 nm electron fractions are 10.08914% and
10.53258% at fixed total input watts. At fixed arm amplitudes the
650 nm power instead increases by a factor 1+exp(−(14/3)²/2), giving
10.08904% and 10.53248%. The incoherent case is recovered from the diagonal.
The example also compares both extremes against analytic clipped
Gaussian overlaps on a uniform narrow strip.

两束同波长光可共用一个复相干度。分母保留入射场重叠项，避免将干涉
引起的总入射变化误作器件效率变化。可见度半径取 1 时覆盖所有相对相位
与部分相干情形。不同波长仍按功率相加。各端口区间不代表同时可达。

### Diffractive strip check / 条带内衍射对照

Run `python examples/strip_diffraction.py`. Use
`os_photonics.strip_diffraction.diffract` or JSON via
`python -m os_photonics.strip_diffraction`. Take the strip_return
input above, remove panels, omit partner and specify cells (power of
two), padding (2,4,8) and returns (additional round trips).

Between two aligned aperture masks propagate a flux-normalized scalar
envelope on a padded Fourier grid. For spatial frequency f in cycles/nm,
the one-way multiplier is exp(2π i d sqrt(n²−(sin θ+λf)²)/λ).
Keep propagating glass orders only. A crop removes power outside each
aperture. The coating and bare rear coefficients use the central incidence.
This model adds diffraction along x while retaining local plane-wave
interface coefficients. It does not solve scattering at physical sidewalls
or oblique vector diffraction in two transverse dimensions. mask_loss
is power removed by both apertures, separate from missed illumination.

For the finite grid the cavity map is affine with contraction factor
at most ρ=max|r_front| |r_rear| because propagation is unitary and
cropping cannot increase the norm. If the last field has fixed-point
residual norm δ, its error is at most e=δ/(1−ρ). Either output amplitude
error is also bounded by e. Report e(2√P+e) for each power. These
iteration bounds exclude floating point, finite-window and discretization
errors. Compare different cell counts at fixed padding and different
padding at fixed cell count. The built-in wrap check covers the central
displacement only. Do not infer convergence from flux closure.

以 D510 的 650 nm 右光斑为例。对同一离散网格比较 2 与 8 次附加往返，
另查网格与填零窗口。小网格以直接傅里叶求和核对传播相位。
掩膜裁去的能量不计入吸收。迭代误差界不含空间采样、周期镜像、界面
角度近似或真实侧壁效应，不能用其单独判定精度。

### Receiver after propagation / 衍射后的接收量

The same example calls `os_photonics.strip_diffraction.receive`. For
JSON use the same module command with plate, rays, detector_source
and target_nm. The common plate contains the geometry, layers, source
and numerical settings. For each incoherent input supply wavelength_nm,
angle_deg, polarization, center_nm, waist_nm, power_W (uncut) and
optionally qe. Full rear collection. Equal wavelengths are grouped in
the target share. Different entries, even at the same wavelength, are
mutually incoherent. Each entry remains internally coherent.

Intervals propagate finite-grid iteration errors and assign [0,1] to
missing primary QE. A dark denominator leaves a share unresolved.
The raw coefficients, sampled incident normalization errors and aperture
losses remain in rows. Grid and padding differences are separate evidence,
outside those intervals. Compare the four runs before drawing a conclusion.

把同一基片的 532、650、800 nm 光分别传播，650 nm 两个入射位置按
功率相加。先用瓦数记录入射与透射，再按波长和量子效率换算初级电子率。
缺标定的光功率单列。数值区间不覆盖网格、有限窗口或材料模型误差。

### Is the incident field resolved? / 入射光采样

Set sampling to "cell" for the orthogonal projection of the surface
Gaussian onto unit-norm constant cells. The coefficient in each cell
is the integral of amplitude divided by √dx, evaluated using error
functions. No rescaling of the surviving power. The default "midpoint"
retains the original field samples. Both modes report sampled_incident,
projection_loss and input_l2_error. The latter is the square root of the
unrepresented power inside the strip plus the squared coefficient
difference from the orthogonal projection, all under the square root.
missed is separate, outside the strip. These are input diagnostics,
not a bound on errors from output propagation.

For an 8-cell strip with dx=250 µm and a 20 µm waist centered on a
cell, the midpoint samples represent about 9.97 times the uncut power.
The projection represents only 0.20053 and reports about 0.79947 as
unrepresented. Neither grid result supports a throughput conclusion.
Refine the field before using the detector readout. A small signed
quadrature error alone does not ensure a small field error.

650 nm 右光斑原中点计算在填零倍数 4 下，256 和 512 格透射率
约为 0.43849039 和 0.43847215。迭代误差远小于网格变化。窄光斑
对照中，粗采样会制造表观增益。常量单元投影可记录遗漏功率，
但不会恢复单元内部波形。输入误差、掩膜裁剪、物理吸收须分开。

### Heat from both directions / 前膜双向吸收

In `os_photonics.strip_return` select layer_absorption=true for a
passive absorbing front coating. Glass, outside ports and rear interface
stay lossless. This option belongs to the displaced rigid beam solver.
At each x use [filmports](filmports.md) for independent left, right,
in-phase and quadrature unit excitations. A layer dissipates
a|g|²+b|z|²+2 Re(c conj(g)z) for local incident and delayed fields g,z.
If u,v are the last two heat values then c=(u−a−b+i(a+b−v))/2.
This retains interference between the external and delayed fields
as well as between Gaussian inputs. The same phase convention applies
to transmission from either direction by flux reciprocity.

A and absorption_by_layer are fractions of the original uncut line
power, in front-to-back order. Multiply by the specified W/m to
obtain W/m of absorbed power. Use the range of ports.A for the sum
under unknown mutual coherence. Individual layer extrema may be
incompatible. Reported balance includes the integrated layer losses,
the two collected ports, and lateral escape. It excludes initial misses.

运行 `python examples/strip_return.py`。宽条带与独立高斯路径重叠的
总损耗比较。窄于单次横移的条带只有首次入射，每层应等于单程吸收
乘以截获比例。中等宽度时分别报告双向干涉产生的吸收与侧边流出。
未把吸收等同于进入特定试样的热量，未包含玻璃吸收或侧面反射。

### Spatial heat transfer / 条带热源映射

Install both this checkout and Physics
[c02eef56d1c519d8b876d8063dbd834e85165fa2](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2).
Run `python examples/strip_transfer.py`. With layer_absorption enabled,
heat_cells splits the front surface into equal x intervals and inserts
quadrature cuts for every cell boundary modulo a round trip.
spatial.cell_layer_fractions is ordered by increasing x then coating
layer, at the selected coherence. spatial.quadrature lists integrated
weights, not density samples. first_moment_nm gives Σ xᵢ Aᵢ for each
layer in signed surface coordinates. Multiply by the uncut incident
power and 10⁻⁹ to obtain W m.

The synthetic mapping uses 1 W/m across 1 mm of y. Only front film
absorption is thermalized. Collapse the deposited heat through the
250 µm thickness of a uniform conductor, k=1 W/(m K). At x=−0.5 mm fix
300 K and insulate the other faces. The hottest end rise is the first
power moment from that sink divided by k times the cross section.
Replacing each point by its cell center perturbs the moment by at most
half a cell width times total power. The example compares this bound,
the direct quadrature, cell-centered prediction and Physics output.

把合成光斑从 −0.22 mm 移至 +0.22 mm。台架 x 向右、z 指向基片内部。
按原入射功率分配各层吸收，先核对总瓦数，再比较 4 格、16 格及光学
积分的一阶矩。均匀摊开同一总功率会丢失热源距恒温面的信息。只检验
一维均质导热映射，忽略膜内温差、界面热阻及温度对光学常数的反馈。

### One phase for all cell loads / 共用相干度的温升界

In [the fixed receiver replay](../examples/strip_transfer.py) the 1 mW
source gives continuum end rises 0.391368 and 0.888980 K. Sixteen
thermal cells give 0.391437 and 0.888764 K. Uniform redistribution would
give 0.624046 and 0.607181 K, reversing the ordering of the two spots.

For paired illumination, spatial.cell_forms preserves each cell's
diagonal and complex cross coefficients after adding all layers.
Call `os_photonics.strip_return.project_heat(result,weights=weights,source=note)`
with a linear response per unit absorbed fraction. The example uses
incident watts times distance from the sink divided by k times area.
Add the coefficients with these weights **before** optimizing over the
coherence disk. Each endpoint includes the complex coherence and its
simultaneous cell fractions. Replay both load vectors through Physics.
This bound is conditional on the chosen cell grid and optical quadrature.

同一对光斑的相干度必须作用于全部单元。逐格分别最大化再相加会放大
温升上界。实例按同一相干度生成完整热源并将两个端点送入 Physics。
权重可换成其他线性响应，非线性材料或温度反馈需要另行处理。

For the example with |γ|≤0.95, the common end-rise interval is
0.575738–0.696576 K. Adding independent cell maxima gives 0.813903 K.
The difference changes the result at a hypothetical 0.75 K ceiling.

### Can a simultaneous meter shrink the range? / 同步功率约束

Pass monitor to project_heat. Supply source, port ("T" or "R"), range
(fraction of total uncut incident power), simultaneous=true and
saturated=false. Only full-port readings under the modeled illumination
and normalization apply. The optional conditioned result leaves the
original limits intact. Each monitor boundary is a chord of the coherence
disk since a ratio (p+Re(γq))/(1+β Re γ) equal to v is equivalent to
Re(γ(q−vβ))=v−p. Test free optima and chord endpoints. Along a chord
the thermal objective is monotone or constant. Check monitor fractions
with a numerical tolerance 1e−11. Near-degenerate cases need separate
precision checks. Neither coherence nor the heat map need be unique.

示例按 γ=0 生成同步全透射读数，容许绝对功率比例误差 0.0001。
把温升两端对应的相干度送回原光学计算，重算实际透射与逐格吸收。
饱和或错时不能收窄区间。单元独立极值相加可达 0.813903 K，
但共用同一相干度时最高仅 0.696576 K。

### Two full-port readings / 同步双端口读数

Alternatively supply monitor as [transmission, reflection], both
normalized to the same uncut power and taken under a common illumination.
Two strips can meet entirely inside the coherence disk. Include line-line
intersections in addition to the single-monitor candidates. Each accepted
endpoint reports both monitor_fractions. A near-parallel unresolved
intersection or lack of certified candidates can leave the answer
unresolved. A single port outside its own attainable interval is enough
to report incompatible. Boxed readings can overestimate possibilities
when both share an uncertain reference.

独立算术例令 γ=x+iy，两条读数分别把 x 限在 [0.1,0.2]，y 限在
[−0.3,−0.2]。整个矩形都在圆盘内部。取响应 0.2+0.02x+0.03y，
精确范围为 [0.193,0.198]。仅在单位圆上扫描相位会漏掉全部解。

### Diffraction and coating heat / 衍射与前表面吸热

Run `python examples/strip_diffraction.py` or provide the same plate
parameters with `"layer_absorption":true` to
`python -m os_photonics.strip_diffraction`. For every front-surface
x cell the four filmports probes recover a Hermitian absorption form
in incident and returning power waves. Keep their interference term.
The resulting A, absorption_by_layer (in physical layer order), and
spatial.cell_layer_fractions (in increasing x, then layer) all use
uncut incident power. Multiply by incident watts for cell watts.
The first moments use cell centers in nm. The balance subtracts mask_loss
separately. Unintercepted power and aperture loss have no assigned heat.

For a passive coating, the linear map to all dissipative channels is a
contraction. With forward iteration residual bound e in field norm,
the returning field error is at most δ=|r_rear| e. Cauchy–Schwarz
bounds the summed absolute changes in cell and layer powers by
δ(2√A+δ), reported as iteration_error_A_l1 with tiny negative powers
counted by magnitude. This covers iteration alone. Refine x and padding
separately. Interfaces still use the central angle and the glass is
transparent. The default strip omits y diffraction. See rectangular stops below.

宽光束正入射时，用把整块玻璃并入膜系的独立场积分核对每层吸收。
斜入射另验截边损失、迭代误差及能量收支。每格返回场和入射场相干，
不能把二者的单侧吸收直接相加。侧逸能量不能当作薄膜吸热。

### Unequal grids / 非匹配热网格

`os_photonics.strip_diffraction.heat_grid(result,incident_W=0.001,cells=13)`
uses the same physical endpoints on both uniform grids. Split each
layer's optical cell power by overlap length. This assumes uniform
absorption within each optical cell. The output cell_W and cell_layer_W
are integrated watts. Divide by each receiving volume for W/m³.
The change in signed first moment is reported in W m. Relative to a
distribution anywhere within each original cell, the mapping allowance
is total watts times half the sum of both cell widths. This excludes
optical field discretization, iteration, and depth collapse errors.

Run the pinned two-package strip_transfer.py example above. Compare
64 and 128 optical cells with 13 and 31 thermal cells at 1 mW.
The arithmetic two-to-three split separately tests layer order and
moment sign. The conduction check uses the same one-dimensional fixture.

两个网格同向且共享端点。逐层按重叠长度分配功率，不能直接插值每格
瓦数。末端温升误差由相对热沉的一阶功率矩变化除以导热率与截面积
之积得到。热源只含吸收，假定全部局域转热。该界不包含光学离散误差。

### Rectangular stops on both faces

For a rectangular plate, add e.g. `"y_aperture":{"edge_nm":[-4000,4000],
"cells":16,"waist_nm":1600,"center_nm":4000}` to the diffraction input
(Python or JSON). The incident field is separable with 1/e amplitude
radii in surface coordinates. The xz carrier plane, x coating gradient,
sampling rule and padding stay fixed. In receive mode rays share the y aperture and grid. Each ray may
override the common profile with center_y_nm and/or waist_y_nm. Omission keeps the original x-only model.

Each pass zero pads both axes, applies the phase with longitudinal
index sqrt(n²−(sin θ+λ f_x)²−(λ f_y)²), and crops to the rectangle.
This couples the two frequency axes even for separable inputs.
Both crops contract the discrete field norm, so the return residual
bound still applies. The padded grid is capped at 65536 points and
524288 divided by (returns+1). Reject evanescent grid orders.
Fixed-angle scalar ports omit polarization rotation, angular coating
variation, edge scattering and sidewall returns. Check window and
resolution separately from the iteration bound.

`python examples/strip_diffraction.py` checks a displaced impulse by
direct summation, then swaps axes at normal incidence. Placing the
beam on the y rim misses half the original power before propagation.
`mask_loss` accounts for subsequent clipping only. R and T use the
original incident denominator. Cell projection loss remains separate.

With `layer_absorption=True` the front coating can absorb. Each x column
uses its own two-sided layer quadratic forms at every y, including the
local complex return. `spatial.shape_xy` is [nx,ny], flattened index
x+nx*y. The two moment arrays are incident-normalized integrals of
absorbed power times x and y in nm by layer. The x-only mapper rejects
these results. Use `heat_rectangle(result,incident_W=.001,cells_x=13,cells_y=9)`
from the same module for uniform-area overlap onto the same rectangle.
Output coordinates are in m, layer and cell powers in W, signed moment
changes in W m. For each axis the centroid displacement from replacing
uniform optical cells by target centres is bounded by half the target
pitch. This accounts only for remapping. No temperature, depth profile
or underlying continuum accuracy follows from that bound.

The pinned `python examples/strip_transfer.py` replay also maps a
32 × 16 optical grid to 7 × 5 and 13 × 9 thermal grids. Assume 1 mW
incident, complete local conversion of front absorption, uniform
extrusion through 250 µm and k = 1 W/(m K). Only y− is held at 300 K.
Averaging across x cancels internal lateral fluxes. Consequently the
mean rise on the insulated y+ edge equals Σ Pᵢ(yᵢ−y_min)/(k A), where
A = 1 mm × 250 µm. Compare this moment before and after remapping to
the computed edge mean. Mirroring the spot leaves total heat unchanged
and the two rises must sum to total heat times 600 µm divided by k A.
This tests transfer and conduction under imposed synthetic assumptions.

### Chromatic registration / 谱线配准

Run `python examples/strip_diffraction.py` and inspect D510 rectangle.
Each line has 1 mW upstream. Only 532 nm moves to the y rim at +300 µm.
Two mutually incoherent 650 nm spots share that line's power equally.
The rectangular stop stays fixed. Compare the fraction of generated
primary electrons due to 532 nm to a synthetic 8% threshold. Moving the
beam changes collection without changing the coating. Do not renormalize
the input watts after clipping. The intervals cover return iteration on
each grid. Doubling x, y and padding separately checks sensitivity, with
no claim of a continuum bound or a measured detector response.

A ray can supply `center_y_radius_nm` for a continuous symmetric
registration interval under cell projection. The reported response
is nominal. The watt and electron intervals include the displacement.
For a shift of at most d at fixed y waist w, unit incident Gaussian
fields overlap by at least c = exp(−d²/(2w²)). Projection, clipping
and the converged passive cavity give a contraction K to the rear.
Complete it with the complementary channel sqrt(I−K* K). Cauchy–Schwarz
in these two channels gives

    c ≤ sqrt(p q) + sqrt((1−p)(1−q))

for nominal and shifted rear fractions p and q. Expand the interval
of asin(sqrt(p)) by acos(c), clip to [0,π/2], and square its sine.
This includes unsampled intermediate positions. Each ray may move
independently. No beam tilt, focus change, material change or spatial
discretization error is covered. A wide interval straddling 8% leaves
the comparison open and does not establish a crossing.

For tighter bounds supply `registration_panels` (1–16) on that ray.
The normalized Gaussian g translated in y has second derivative with
L² norm √3/w². On an interval of width h, the linear interpolant of
K g therefore has amplitude error at most √3(h/w)²/8. The interpolated
norm cannot exceed the larger endpoint norm. Apply this argument to
the complementary channel too, converting its upper bound into a
rear-power lower bound. Intersect with the overlap interval. Output
records all sampled T values, iteration errors and amplitude allowance.
This refinement assumes one fixed linear receiver for every shift.
For the ±14 µm case the example reserves the two half-panel centres
for separate checks.

### Shared translation / 共用横向平移

Set `common_y_shift=True` in receive for a single unknown signed y
translation of all spots. Give every ray the same positive
center_y_radius_nm and registration_panels. Read the additional
common_y_shift optical_share and primary_share. Top-level intervals
still allow independent displacements. This linkage needs separate
physical justification. It does not follow from a common aperture.

For a normalized translated field g and E=K* K, rear power is
(1+〈g,(2E−I)g〉)/2. The operator in the inner product has norm
at most one. From ‖g′‖=1/w and ‖g″‖=√3/w² the power curvature is at
most (1+√3)/w². Enlarge each nodal interval by that bound times h²/8
for knot spacing h. Linear interpolation then encloses power throughout
the panel. Sum the weighted intervals at common offsets. Ratios of
affine functions with positive denominators attain extrema at endpoints.
If the lower line goes negative, report unresolved. Clipping individual
negative knots could invalidate the lower interpolant.

The synthetic example starts all three wavelengths at the +300 µm rim
and allows ±28 µm. It compares common motion to actual opposite-endpoint
combinations permitted only by independent registration. Both use the
same finite grid, upstream watts and primary efficiencies.

Run this fixture from an installed checkout without a network service.

```sh
python -m os_photonics.strip_diffraction < examples/d510_registration.json > report.json
python -c 'import json; r=json.load(open("report.json")); print(r["primary_share"],r["common_y_shift"]["primary_share"])'
```

从空气侧入射，x 为入射面内的横坐标，y 为垂直于入射面的横坐标。
所有长度输入均为 nm，功率为孔径前的 W，量子效率为每个透射光子产生的
初级电子期望数。各行互不相干，同一行内部保留往返干涉。平板两个面
使用相同矩形开口，玻璃内传播使用二维角谱，膜系界面固定在载波角度。
未入孔、单元投影损失、往返途中遮挡和薄膜吸收分别核算。二维吸收网格
按 x 最快排列。跨仓热算例假定吸收全部转热并沿厚度均匀分配。

上面的命令依次输出允许各行独立错位和要求所有行沿 y 同向等量平移时
的初级电子占比范围。只有独立配准证据支持后一个条件时才可采用它。
重叠界和插值界适用于固定的被动线性接收系统及单元投影采样，未覆盖
光斑倾斜、焦距变化、数值舍入、连续空间离散和真实界面角度响应误差。

### One depth shared by all local phases / 三线共用玻璃厚度

Run `python examples/common_plate.py` with NumPy. Reuse the D510
linear strip map, left fractions (1,.5,0) and primary detector weights
from the common glass example. `common_plate.channel` builds the
reverse reflection of the front stack from lossless propagating layers
listed from air to substrate. At depth h in nm each local contribution
is proportional to 1/|1−r exp(i k h)|² with round-trip reflection r
and phase rate k. Bound the denominator below by (1−|r|)². Summing
absolute second derivative bounds gives interpolation errors for
the target and other counts. The ratio of the affine interpolants
has extrema at the endpoints. Its change is bounded by the larger
count error divided by a lower bound on total counts.

For 256 spatial midpoints, 2048 thickness panels over 500000–500100 nm
give minimum share .06141016–.06141029 and maximum .09017584–.09017600.
At least 60.1074 nm satisfies the .08 ceiling, 39.84375 nm exceeds it,
and .048828125 nm remains undecided. Lengths are not probabilities.
An independent characteristic matrix at 11 depths agrees within
4e−14 at each spatial resolution. Spatial integration, floating-point
error, walk-off and diffraction are outside the thickness bound.

以上范围只对固定空间离散和入射配对成立。128 与 256 个中点的差异另列。
共同厚度扫描保持三条谱线相位的关联，未决区间未算作达标。阈值两侧
的厚度长度不能直接解释为成品率。

### Spatial quadrature bound / 空间积分余项

Use `python examples/plate_space.py` for the same coherent share with
Gaussian illumination and linear thickness gradients. For normalized
lossless interfaces let M be the product of the larger of each
adjacent admittance square-root ratio and its reciprocal. Let S sum
the absolute layer phase slopes per mm. By expanding the propagation
factors about real x, the transfer matrix changes by at most
M(exp(Sr)−1) on a complex disk of radius r. Choose this below or
equal to .9. The inverse transmission amplitude has modulus at least
one on the real axis. Its analytic continuation and the conjugate
continuation therefore each have modulus at least .1 on that disk.
Multiply 100 by the Gaussian peak sum and exp(2r²/radius_mm²) to
bound the analytic integrand by B.

Cauchy's derivative estimate in the Gauss remainder gives error at most
B times total length times (panel width/r)^(2n) divided by
(2n+1) binom(2n,n)². Propagate separately into both counts, including
the sampled endpoints. At 64, 256 and 1024 panels with eight nodes,
the same 60.107421875 nm meets the ceiling and 39.84375 nm exceeds it.
The 16-node control differs by up to 2.28e−13 in weighted counts,
larger than several analytic remainders. These bounds omit floating
point error and are not machine certificates.

解析余项仅约束精确算术下的积分离散误差。实算差异已超过部分极小的
余项，不能将其当作包含舍入的保证。仍采用局部平面波和固定光斑配对。

### Unknown association at common depth / 共用厚度下的未知配对

`plate_coupling.compare` accepts up to eight line pairs, each prepared
for the full incident power of that line at the left and right spots
separately. The first is the target. powers and left_power are incident
marginals in the same units. left_bounds are per-line fractions. Supply
exact decimals as strings when an equality is significant.

At a vertex, at most one left fraction can be away from its endpoints,
since two free fractions could trade power. With a positive denominator
the share at fixed depth lies between the vertex shares. Retain both
assignment indices for panels with opposing decisions throughout.
An index of −1 denotes missing evidence.

Run `python examples/plate_coupling.py`. Of 100 nm, 60.107421875 nm
meets .08 for all six vertex assignments at 2048 panels. For another
39.84375 nm the original locked allocation exceeds the ceiling but a
different allocation meets it at the same depth. No panel forces failure
for every assignment. The remaining .048828125 nm is unresolved.
A separate 0.1-step fraction grid at 11 depths stays inside the bounds.

每条线的两种光斑响应各自按该线全部功率计算，再按同一组比例合成
分子和分母。固定配对下超限的 39.84375 nm，在未知配对时存在同厚度
相反结论。逐段见证不保证所有厚度都由同一个配对达到极值。

### Choose one association / 固定配对的最坏情况

`plate_minimax.minimax` takes the same line pairs and incident marginals
with a depth interval, panels and optional iteration count. Requires
SciPy. For a trial share it minimizes the maximum target count minus
that share times total count on a grid. Use the LP only to suggest
weights. Recheck the normalized vertex mixture over the full interval
by bounding pump above and other counts below. Conversely a nonnegative
weighted sum over depth nodes gives a lower bound on the maximum share
by dividing weighted pump by weighted total. Minimize that ratio over
the assignment vertices to bound every mixture. The reported dual
lists depth in nm and normalized weight. No convergence assumption is
needed for these bounds, which still omit floating-point rounding.

Run `python examples/plate_minimax.py`. The fixed left assignment
(0,.5,1) has a worst primary share below .069445 on 500000–500100 nm
and below .075453 on 499500–500500 nm at 2048 panels. Lower bounds on
the respective optima are .06944453 and .07544900. The original
(1,.5,0) counterexample remains. A separate opposite-fringe test needs
an interior mixture to improve on both extreme assignments.

选择固定左斑比例 (0,.5,1) 时，两段共用厚度范围均可满足 8% 上限。
这是按已知线功率设计入射关联的结果，不能替代对未知配对的检查。
独立的深度权重提供下界，固定配对给出全区间上界。

### Association tolerance / 光斑配对公差

`plate_budget.budget` holds both incident marginals fixed and clips
each nominal left fraction plus or minus a shared absolute radius
to [0,1]. For each feasible vertex bound target count minus ceiling
times total count. A nonpositive upper bound at every vertex protects
the entire depth range. A positive lower bound at a single node
witnesses violation. Bisect the two tests separately. The safe depth
entry identifies the largest padded score, not a physical maximum.

Run `python examples/plate_budget.py` with left fractions (0,.5,1).
After 24 bisections at 2048 depth panels the tolerance is between
.50583285 and .50583375 for 500000–500100 nm. Widening the thickness
range to 499500–500500 nm reduces the bracket to .21627014–.21634961.
The upper witnesses are near 500097.31 and 499665.53 nm respectively.
These are absolute fractions of each line, not relative errors.

固定两斑总功率与各线功率，左斑分配比例的独立偏差受同一半径约束。
厚度区间扩大后允许半径下降。两端之间仍未决。输入功率、材料常数和
量子效率按给定值，结果未包含额外制造误差或浮点舍入。

### Installed plate budget / 安装后复算

```sh
python -I -m os_photonics --python-example plate_report | python -I -m os_photonics.plate_report
```

Requires NumPy. The synthetic D510 example supplies 1 mW equally
split among three lines. Set target to one line ID. For each line
give incident power_W before clipping, vacuum wavelength_nm, angle_deg
from normal, polarization s or p, primary quantum efficiency qe,
nominal left fraction, and real indices from incident air to the
substrate (listed film layers only, substrate_n separately).
The bare exit is air. All channels must propagate. Responses are
coherent locally and mutually incoherent across lines and positions.

The film thickness at lateral x in mm is nominal_nm + slope_nm_mm
times x. Both spots share 1/e² radii radius_mm and radius_y_mm.
Their x centers are in centers_mm, y centers zero. The aperture is
x_mm by ±half_height_mm. Use the same thickness_nm substrate interval
for every channel. Keep the original request with the report. Read
fractions and powers given as rational strings using Fraction.
line_order puts the target first. The score is the QE-weighted
power-wavelength excess over the ceiling times weighted total.
It omits the common photon conversion factor. A bounded report
brackets the allocation tolerance. An unresolved one does not
decide the threshold.

安装示例使用三线等功率、同一裸背玻璃厚度。各光斑功率在切边前给出，
左斑比例按输入功率约束。膜层从空气侧依序给出各线实折射率。输出按
目标线优先排列，功率与分配比例可用分数字符串。仅限局部相干模型。

### Leave the local model / 有限条带留出复核

Run `python examples/plate_escape.py` with Node and NumPy. Use the
installed D510 inputs, translating rigid envelopes toward positive x
inside the finite plate. Returns within a spot interfere, while spots
and lines are mutually incoherent. The one-dimensional model omits
the common y clip. Sample 499500–500500 nm at 100 nm steps plus
499665.52734375 nm. Two and four quadrature panels agree within
1e−6 on all 36 fractions. This is not a depth enclosure.

| Left fractions | Within .08 | Mean signal T | Pump side fraction |
| --- | ---: | ---: | ---: |
| (1,.5,0) | 0/12 | .5118–.5340 | <5e−8 |
| (0,.5,1) | 12/12 | .7016–.7250 | .0202–.0210 |
| Local safe endpoint | 12/12 | .6607–.6837 | .0158–.0164 |

The last allocation is one extremizing node from the local budget.
The minimax allocation also reflects at least .932 of the uncut pump.
Side loss changes with placement and is not reflected power.

有限条带中，原配对 12 个厚度均超限。新配对和局部公差端点配对均
满足份额上限，但后者信号平均透射均低于 .70。逐线返回侧漏、未入射、
反射和透射。刚性包络检查不含传播衍射，不能代替连续厚度包络。

### Signal and pump together / 联合信号目标

Run `python benchmarks/escape_margin.py`. Keep the 8% ceiling and
add a .70 minimum mean transmitted power fraction on the two signal
lines. This is a separate synthetic challenge from the earlier
broadband .70 criterion. Reconstruct transmitted fields from rear
positions using strip_y.paths at zero transverse frequency. Four
and eight panels differ by less than 3e−15. At the original 12
depths the individual line transmissions agree with plate_escape
to 5e−14. Check all vertices of the fixed-marginal allocation box.

| Absolute radius | Original 12 | Midpoint holdout 10 | Extra 80 |
| --- | ---: | ---: | ---: |
| 0 | 12 | 10 | 80 |
| .001 | 12 | 10 | 80 |
| .005 | 12 | 10 | 77 |
| .01 | 11 | 9 | 75 |

All pump shares are below .038. At 500380 nm the .005 radius allows
mean signal .699265 despite passing both sparse sets. Values between
the 10 nm samples remain unchecked here.

原 12 个厚度和中间 10 个留出全部满足要求时，半径 .005 的额外网格
仍有 3 项未达信号目标。功率份额均未超限。只对刚性传播模型及离散
厚度成立，不能把加密前后的通过数当作连续公差证明。

### Resolving thickness fringes / 分离厚度条纹

`return_fringes.prepare` samples the DC and doubled complex correlations
between transmitted return paths at first-kind Chebyshev roots.
Remove round-trip carrier phase before interpolation. Restore its
harmonics with evaluate. Keep the path count and geometry model fixed
on the interpolation interval.

Run `python benchmarks/escape_fringes.py`. At 8 and 16 roots with eight
spatial panels the six single-spot responses agree with direct path
integration within 1e−10 at 102 depths. On a .01 nm grid, radius .001
gives a minimum mean signal about .70001525 at 500381.30 nm. Radius
.005 gives .69925782 near that depth. The active left fractions are
(r,.5,1−r). This sampling test supplies no between-node guarantee.

先去除各次往返的载波相位，再插值慢变相关系数并恢复相位。细网格的
.001 公差仅余约 .00001525 信号裕量。相邻深度之间尚需误差界。

### Continuous rigid-return check / 刚性回光连续界

Run `python benchmarks/fringe_bounds.py`. Separate spatial integration,
interpolation of the slowly varying correlations and interpolation of
the restored fringes. These are analytic truncation estimates with
floating-point evaluation, not bounds on arithmetic errors.

* Use the coating transfer norm argument above with a change of at most
  .5, excluding the glass propagation. Then transmission amplitude is
  at most 2 and reverse reflection at most 3 in the complex spatial disk.
  If rear reflection magnitude is b, sum 2(3b)^j over available paths.
  Square this sum and multiply by the Gaussian peak bound to control
  the analytic product with its conjugate continuation. Apply the
  eight-point Gauss remainder on the longest spatial panel.
* Keep the path count fixed. For a disk of depth radius 2500 nm about
  each real depth, each moving Gauss coordinate minus its path shift
  moves by at most the largest path displacement slope times this radius.
  Check that this fits the coating disk. Bound each integration length
  by its real length plus this displacement. Freeze carrier phases at
  the evaluation depth while interpolating the quadrature sum. With
  n Chebyshev roots on an interval of width H, the monic node product
  is bounded by 2(H/4)^n. Apply Cauchy's derivative bound to this
  fixed-phase sum. The spatial Gauss error is added at the evaluation
  depth, without interpolating spatial residuals.
* Differentiate the fitted Chebyshev coefficients and phase factors
  twice. Bound each Chebyshev polynomial by one. Multiply the resulting
  curvature by squared depth spacing over eight and use affine
  interpolants for counts. Evaluate the reverse error direction only
  at actual nodes to provide inner witnesses.

At 32 spatial panels and .01 nm spacing the .001 allocation radius
gives minimum mean signal between .7000152488 and .7000152491.
The .005 radius gives .6992578187–.6992578190. All four worst
pump fractions stay below .038. No y diffraction or side returns.

先扣除快速相位来限制慢变插值余项，再对恢复相位后的曲线求二阶上界。
原 .001 左斑比例公差在连续厚度模型中达标，.005 有信号超差见证。
上述小数是浮点求值的解析截断界，未证明包含机器舍入。

### Joint allocation threshold / 双约束配对阈值

For equal line powers, nominal (0,.5,1) and radius r ≤ .5, the four
extreme allocations are (ur,.5+(v−u)r,1−vr) with u,v in {0,1}.
`strip_budget.limit` checks both affine margins using the per-spot
response errors. Solve for the first zero of each decreasing margin.
Use spatial, slow-envelope and depth interpolation errors for the
safe radius, and reverse only node errors to bound it from above.
Equality at the threshold is allowed. The domain endpoint .5 limits
the report when neither criterion crosses.

Run `python benchmarks/escape_budget.py`. At .01 nm spacing the
joint tolerance lies near .00108053 (computed interval
.0010805296–.0010805303, without directed rounding). Mean signal
binds near 500381.30 nm in direction (1,0,−1). Direct path replay
1e−8 beyond the computed upper radius gives .6999999981 signal
while the primary fraction remains near .03702. This threshold
uses the rigid return and two-line throughput assumptions, distinct
from the earlier local share-only study.

联合半径取各配对方向、各深度两种判据先到达的零点。允许等号，
超出上界再取实际见证。这里先触及的是信号目标，泵浦份额仍低。
以上范围未包含衍射、制造及测量误差或严格机器舍入。

### A transverse challenge / 横向角谱留出

Run `python benchmarks/escape_transverse.py`. Keep the left assignment
(0,.5,1) from plate_report. Replace the rigid y profile by an angular
spectrum normalized over the retained propagating components. Compare
fixed local polarization to shortest rotation with power in both
polarizations. Collection is unbounded along y.

At 500381.30 nm the rigid mean signal .700205 becomes .688564 for
a 500 nm waist with fixed polarization, or .690341 with rotation.
Both fail .70 despite a primary share below .052. At 500000 and
500100 nm both fail again. At 5 and 50 µm all twelve cases meet
both goals. The largest change of either metric between 8 and 16
angular panels is below 1e−6 on the 18 cases. This difference is
not a rigorous integration bound. These three depths do not give
a continuous tolerance with diffraction.

横向腰半径 500 nm 时，两种偏振处理在三个厚度均未达到 .70 信号目标。
这说明刚性包络下的公差不能直接移用。沿 y 无限收集，未计算原 2 µm
有限窗口的效率，也未补回截去的非传播成分。

### Shift the spot marginal / 改变左斑总量

Run `python benchmarks/escape_allocation.py`. At the 500 nm waist
no assignment with equal spot totals meets the signal target at any
of the six depth and polarization cases. The largest signal among
the six vertices at any case is below .692. This failure holds
for their convex hull.

`spot_shift.allocation` treats tabulated transmissions as exact and
uses rational intersections of triples of bounding planes. Positive
signal floor ensures a nonzero denominator. Project onto the total
left fraction and interpolate between endpoint witnesses. If changing
the marginal is allowed, the common feasible interval for these six
numerical cases is about [.58477011,.80930383]. The closest point
to equal totals has left allocations (0,.75431032,1) and no remaining
signal margin. Keep the full returned fractions for replay.

固定两斑等功率时六个场景逐个均不满足信号要求。只在另允许改变
总量时，左斑总份额增加约 .08477 才出现共同解。此计算将数值传输
表当作精确输入，未证明采样误差、其他厚度或有限 y 孔径下仍有解。

### Held marginal transfer / 左斑总量留出检验

Run `python benchmarks/escape_transfer.py`. Freeze the six-case
assignment and test both polarization conventions at 499650, 500050,
500375 and 500425 nm. Seven of eight pass. The lowest mean signal
is .6997504. Retain this failure before fitting all 14 scenarios.

Optional error in spot_shift.allocation is an independent absolute
transmission radius, intersected with [0,1]. The same endpoints
(increase pump, decrease both signals) challenge both criteria.
For each projected endpoint, add violated planes until a relaxed
optimum satisfies every constraint or the relaxation becomes empty.
Exact arithmetic applies to the supplied table, not optical propagation.

| Assumed radius / 假定半径 | Minimum left increase / 左斑最小增量 |
| --- | ---: |
| 0 | .08663369 |
| .00001 | .08670835 |
| .001 | .09409995 |
| .01 | .16129632 |

原六组最小改动解在八个新工况中漏掉一项。重新合并拟合只能给出
这 14 项的共同解，不能抵消留出失败。以上误差半径由假设指定，
没有独立实测或角谱收敛保证。

[Coherent finite-y receiver on a uniform plate / 均匀平板有限宽接收](slit_flux.md)

Use `design_candidate(batch)` to build a design candidate with the
imported reference thicknesses and indices. Use its site_map separately
for the [candidate-specific receiver](coating_batch.md). 以批号为设计编号，
参考膜厚与光学常数由 design_candidate 取出，实际测点偏移另由 site_map 传入。
