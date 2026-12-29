# Continuous witness bounds / 见证片连续反演

```python
from os_photonics import solve
case = solve({"task": "examples"})["feasible"]
case["resolution"] = dict(n=.0051, thickness_nm=.5, witness_scale=.0026)
r = solve(case)["result"]
print(r["status"], r["inside"], r["predictions"])
```

One homogeneous transparent film with wavelength-independent n, positive
product thickness in nm and a common witness thickness multiplier.
specimens name the transparent half spaces and mark each deposition as
witness or product. Supply absolute indices, incident_n defaults to 1.
All rays must propagate throughout the search. No rear face or instrument
correction is implicit. The model is a restricted alternative to [inverse](inverse.md)
when independent hard error limits are defensible.

bounds contains three inclusive pairs, resolution the respective largest
requested widths. Equal bounds fix a parameter. Each observation identifies
its specimen, instrument, source, kind (synthetic or measured), quantity R or T
and split. Use weighted incoherent samples with vacuum wavelength_nm,
angle_deg from the normal, polarization s or p and positive weight. For fit and
holdout, value ± abs_error is an allowed power interval. No Gaussian assumption.
A probe requires neither. Fit observations alone can exclude a box.

For optical admittances Y₀,Y,Ys with Y=q for s and n²/q for p,
q=√(n²−n₀² sin²θ), the single-layer transmission is

    4 Y₀ Ys / [(Y₀+Ys)² (1−f) + (Y+Y₀ Ys/Y)² f]
    f = sin²(2π q d/λ)

Include every enclosed sine extremum and both admittance stationary points.
Bound phase and admittance separately. This relaxes their correlation.
The search bisects the widest unresolved dimension in resolution units.
It retains coarse boxes on budget exhaustion (max_boxes defaults to 4096).
Power bounds include a 1e−10 floating-point cushion, without directed rounding.

* excluded means every box was ruled out.
* budget means retained boxes still exceed requested widths.
* covered means the cover includes at least one fully feasible box.
* possible means all remaining boxes are ambiguous at the requested widths.

Only boxes labeled inside satisfy every fit constraint throughout.
Predictions include possible boxes too. Disjoint bands preserve holes.
A holdout outside every band contradicts the stated model and limits.
Overlap alone does not establish a common explanation of several holdouts.

上例把折射率、成品膜厚和见证片倍率同时视为连续未知量。
600 nm 反射率 0±0.001 仍允许两个干涉级次。400 nm 的成品反射率预测
外包络约为 [0,0.01231] 与 [0.34931,0.36764]。把留出值从 0.36 改为
0.10 后不再重叠，但保留的参数盒完全相同。合成误差限不是置信区间。
实测时须另行论证色散、样品映射、仪器响应和绝对误差限。

## Follow-up observations / 补充测量规划

Run [probe_plan.py](../examples/probe_plan.py). Optional bounds.offset_nm
and resolution.offset_nm add a signed wavelength zero offset common to
**all** samples and instruments, including holdouts and probe channels.
Use only if this common calibration model is justified. Actual wavelength
is nominal plus offset. Discrete line weights are unchanged.

With plan.count from 1 to 8 supply abs_error for each probe. Project all
retained boxes onto thickness and join touching intervals. For each
component compute a hull of the predicted reported readings including
probe error. design.groups[].rows follow probe_ids. Score a subset by
the smallest pairwise gap between components, using the best separating
probe for each pair. A positive margin above the roundoff cushion yields
a selection. Failure to separate relaxed boxes is inconclusive. A coarse
cover can merge distinct orders. An inside count of zero for a group
means its existence is unconfirmed. A combinatorial budget stops large
searches without proposing a selection.

厚度初始范围 100–500 nm，见证片倍率 0.995–1.005，折射率 1.98–2.02，
共享波长偏移 ±1 nm。合成探针在中心和 ±2 nm 等权采样，读数误差限
为 0.01。400 与 900 nm 联合使用，最弱一对的读数间隔仍有约 0.253。
520 nm 成品读数仅用于留出检验。该结论只区分三组膜厚区间，不保证组内参数唯一。

## Signed stage zero / 转台零点

Optional bounds.angle_offset_deg and resolution.angle_offset_deg add a
single signed additive offset shared by every sample (including probes
and holdouts). Actual angle is the signed nominal angle plus the offset.
The wavelength offset can be active at the same time. The corrected
range must stay strictly within ±90° with propagating media throughout.

Use 1/T = 1 + (1−f) g(Y₀/Ys) + f g(Y²/(Y₀Ys)), where
g(r)=(r−1)²/(4r). Bound Y/Y₀ and Y/Ys separately. For fixed indices
each ratio is monotone in absolute transverse momentum. At either
momentum endpoint include the p-admittance minimum at n=√2 |kx/k₀|.
Include zero momentum if the angle straddles zero. The g minimum at
unity and all phase extrema are retained. The resulting box can overstate
the possible spread because correlations are dropped.

合成例为空气中的 180 nm 单层，n=2，532 nm s 偏振。
转台真实零偏 +0.3°，在 ±55° 的反射率分别为 0.48396662 和
0.47891354。测量误差限 0.0001。只拟合正方向且强制零偏为零，
保留厚度约 180.203–180.234 nm，无法解释留出的 40° 反射率
0.39149894。允许零偏 ±0.5° 并拟合正负两个方向，厚度外包络收缩到
179.984–180.016 nm，零偏约 0.285–0.317°，留出值有重叠。
运行 tests/smoke.py 可用独立膜系递推产生观测并回放。假定同一转台、
已知折射率和无方向相关回差。保留的参数盒不保证每一点可行。

## Stage reversal / 换向回差

Optional bounds.backlash_deg and resolution.backlash_deg describe the
full nonnegative separation B between settled directions. Supply the
stage zero bounds (even [0,0]) and set approach on every sample to +1
for increasing encoder angle or −1 for decreasing. With zero z the
actual angle is θ + z − approach × B/2 in degrees. All rays in one
exposure should use the same approach. This assumes fully taken-up play,
constant gap and one shared stage. Partial reversals and drift need a
different model. With one approach only the combination z ∓ B/2 is
observable, even if both signs of θ are sampled.

回放 tests/smoke.py 中的 motions。沿角度增加方向到达 ±55° 时，
零偏 +0.30° 和完整回差 0.30° 与无回差的 +0.15° 零偏严格等价。
强制回差为零后保留零偏约 0.133–0.168°，无法解释反向到达的读数。
加入反向的 ±55° 并允许 0–0.6° 回差，零偏外包络约 0.281–0.321°，
完整回差约 0.262–0.338°，反向到达的 40° 留出有重叠。
approach 表示到达方向，与角度正负无关。假定同一转台已充分消隙，
恒定回差。未覆盖微小换向、漂移和随机重复性。

## Receiver coverage / 接收范围

    python examples/multiangle.py --export envelope.json
    python examples/stage_receiver.py envelope.json

For a synthetic, exactly co-aligned witness and 36-layer receiver on
the same rotation stage, project each retained calibration box onto
actual incidence before taking a hull. This propagates angle only.
The witness thickness has no manufacturing link to the receiver.
The standard-library reader accepts angle_range_deg instead of
angle_deg per ray. It splits the closed interval at every table edge,
intersects bounds valid together and takes the outer hull across
pieces and polarizations. A single uncovered piece sends the entire
ray to the passive [0,1] range. No probability density is assumed.

假设校准片和器件法线严格对齐，仅传递转台角度误差。编码器读数同为
45.2°，正向到达的入射范围约 45.324–45.376°，反向为
45.624–45.676°。前者在信号表内，后者的 1 nW 全部标为未覆盖。
二者的 532 nm 激发通道都在表内。程序另检验跨 45° 拼接点，
以及两端有值但内部缺测的 45–49.75°。没有对缺测角插值。
