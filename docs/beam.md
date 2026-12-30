# Beam weighting and heat / 光束加权与点热源

```python
from os_photonics import solve
case = dict(task="beam", source="synthetic",
            stack=dict(substrate_n=1, layers=[dict(n=[1,2], thickness_nm=1e6)]),
            rays=[dict(band="pump", wavelength_nm=532, polarization="s",
                       angle_deg=0, point_m=[x,0,0], power_W=p)
                  for x,p in [(0,0.5),(0.001,1.5)]])
heat = solve(case)["result"]["heat"]
```

Each ray is an incoherent quadrature sample with integrated incident watts and a supplied surface hit in the right-handed bench frame (metres). The opaque limit gives R=1/2, T=0 and reproduces [this exchange fixture](../examples/heat.json). The centroid is 0.75 mm along x. The output carries the input source label. Keep the full request for provenance. Report target projection distances and uncovered watts separately. The model collapses all layer depths and ignores lateral walkoff, substrate heating, scattering, luminescence and thermal conversion delays. Only use the heat export if all film losses thermalize locally. Tiny negative computed absorption down to −1e−12 is rounded to zero in heat only.

Replace stack with spectrum containing kind (synthetic, measured or fitted), source and rows of wavelength_nm, angle_deg, polarization, R, T. Exact matches only. Missing conditions contribute uncovered_W and bound the possible transmitted fraction between zero and full transmission for that portion. Phase and absorption stay unknown. Bounds exclude instrument and quadrature errors.

每个采样点给定入射瓦数与右手 bench 坐标系下的膜面位置（米）。波段按 band 分组，互不相干。膜层吸收全部就地转热时，才能将 heat 交给热学模型。模型忽略层深、横向偏移和基底发热。接收方需另报映射距离和遗漏功率。合成算例用厚吸收层的解析极限核对总功率、各点功率与质心。外部功率谱只做条件完全匹配，缺失部分用透射上下界表示，不推断相位或吸收。

## Uncertainty of reported power / 功率不确定度

For imported spectra the uncertainty field in each band treats R and T separately. sigma_R and sigma_T are absolute power-fraction standard uncertainties. A reused row contributes its total incident watts times its sigma, so splitting a ray never reduces its uncertainty. Missing channels (missing_W) and recorded fractions without uncertainties (no_sigma_W) prevent a total sigma_W from being reported. independent_rows_W assumes independent rows and arbitrary_correlation_upper_W sums their absolute weighted sigmas.

The default sigma_W uses independent distinct rows. For a known correlation model, supply signed components after import. For example, add `"shared_T":{"zero":0.03}` to a row with sigma_T=0.05. This assigns 0.03 to a common unit-variance factor named zero and leaves 0.04 independent. Matching names share a factor across rows. Different factors and residuals are independent. Opposite signs can cancel. Two watts on this row and one watt on a second row with sigma_T=0.06 entirely assigned to the same positive factor give sqrt(0.08²+0.12²) W combined standard uncertainty. The value is neither a confidence interval nor a model of joint R,T or inter-band covariance. Source powers are assumed exact.

同一条光谱记录重复使用时先合并入射功率，不会因光线拆分而降低不确定度。不同记录默认独立，可在导入后按 shared_R、shared_T 声明有符号的共同误差分量。同名因子共同变化，其余独立部分按方差相减计算。数据缺失时不估算总标准不确定度。输出单位为瓦，未处理入射功率误差、反射与透射之间或不同波段之间的协方差。

## Polarization bounds from incomplete data / 不完整光谱的偏振约束

```json
{"task":"beam","source":"synthetic beam","spectrum":{"kind":"synthetic","source":"synthetic vendor","passive_bounds":true,"rows":[{"wavelength_nm":532,"angle_deg":45,"polarization":"unpolarized","T":0.1,"abs_error_T":0.01}]},"rays":[{"polarization":"s","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":3},{"polarization":"p","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":1}]}
```

Opt in with spectrum.passive_bounds=true on an imported spectrum.
Supply explicit absolute half widths abs_error_T and/or abs_error_R
for every reported coefficient. Zero asserts exact data. Standard
uncertainties and shared components do not define these limits.
Each unpolarized row specifies the equal-weight mean of local s and p.
Use only mutually incoherent s,p powers for the same specimen, incidence
plane, wavelength and detection geometry. All recorded constraints at
identical wavelength and angle must hold together. No interpolation.

For target X (T or R) require individual bounds and bounds on Xs+Xp.
Eliminate the complementary Y (R or T) using passivity in each channel.
Its required lower sum must fit below
min(Ys_max,1−Xs)+min(Yp_max,1−Xp). Expanding both minima leaves
individual and sum constraints on X. Combine all incident s,p powers
at the same condition within a band before optimizing. To minimize,
choose the smallest feasible sum then allocate as little as possible
to the heavier channel. Reverse both choices for the maximum.

返回的 reflected_W 和 transmitted_W 均为区间。不同量和波段的极值
未必可同时达到。uncovered_W 仅统计没有任何对应记录的功率；
只有平均值的条件即使已覆盖，仍可能存在较大的偏振不确定性。
示例中 3 W 的 s 和 1 W 的 p 对应 0.18–0.66 W 透射。
等功率入射时透射率为 0.09–0.11。不能据缺失功率推断相位或热源。

For [bounded CSV input](spectra.md), `unaccounted_W` bounds the joint
remainder 1−R−T. First tighten individual and sum limits for each
polarization polygon. The polygon for collected R+T is their Minkowski
sum. Its edge normals come from the same individual and sum directions,
so add tightened support limits in each direction, then clip at unity
per polarization. Optimize collected power before subtracting from
incident watts. No attribution to heat or scattering is possible.

### Shared thermal pulses / 共用热脉冲

With Photonics installed, python-flint 0.9.0 and a clean OS Physics
source checkout at the pinned revision, run from the Photonics root.

```sh
export PHYSICS=../os-physics
test "$(git -C "$PHYSICS" rev-parse HEAD)" = e336002fc5dfa9262f8a07110fe727767bd56f8b || exit 1
export PYTHONPATH="$PHYSICS" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python examples/beam_pulse_check.py
python examples/beam_pulse_check.py --events | python "$PHYSICS/benchmarks/beam_bounds.py"
```

[Registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229515427)
uses Physics studies/beam.json with summary false. Synthetic 532 nm
s and p rays at 45° deposit 0.3848402492 mJ in total for 1 ms
equivalent exposure each. The independent clock assigns half-second
supports [0,0.5] and [0.5,1], midpoint centroids and 4/s maximum
normalized density. Linear instantaneous heating, cold independent
nodes, C=0.002 J/K, K=0.004 W/K. Integrate exp((t−1)K/C)/C and
(1−exp((t−1)K/C))/K separately over powered windows with 160-bit
Acb quadrature, using the recorded binary64 joules. The 1e−18 J
projection check is separate. For thermal endpoints require full
containment, report disjoint balls as misses and partial overlap as
unresolved. Ordinary spans missed 4/8 (centered end rises and
edge integrals) and 5/8 after moving the rays from the vertices to
0.25 and 0.75 mm on the edge. Physics diagonal_reference covered
8/8 in each. These checks exclude optical and timing uncertainty.

For each ray the endpoint kernel is convex. Subtract the chord
through the two switching points. Its integral against the pulse
is fixed for the affine part, so filling the negative middle or
positive edges to the ceiling gives the extrema. The integrated
kernel reverses their order. Each ray contributes a common schedule
to both nodes. For the node difference use the signed difference
of its projected joules. The four schedules therefore attain both
limits for each observable. After splitting, the end difference
width is 3.23072 mK versus 6.46143 mK for independent boxes.
At one node the two maxima would require more energy than delivered
(maxima_excess_J), since C times end rise plus K times integrated
rise equals deposited heat. No joint or coupled-network guarantee.

按上列固定版本复算合成 532 nm、45° 两束光，等效曝光各 1 ms，总吸热
约 0.3848402492 mJ。独立给定前后半秒照明窗、窗中心重心和每秒 4 的
归一密度上限。按已记录焦耳数分别积分末温升和累计温升响应核，严格
检查包含、分离或未决。原浮点结果漏掉两个居中末温升和两个两端照明
积分，移至边上 0.25 与 0.75 mm 后漏 5/8，两例对角参照各覆盖 8/8。
每束光对两个节点共用时程，分摊后的末温差宽度为 3.23072 mK，独立
边际盒为 6.46143 mK。同一节点两项均取最大所需热量超过输入。仅限
初始冷态独立等参节点，不证明耦合热网、光学输入或实际时程准确。

### Unequal decay rates / 异时间常数

Run `PYTHONPATH=/path/to/os-physics python examples/beam_pulse_difference.py`
with Physics e336002fc5dfa9262f8a07110fe727767bd56f8b, installed Photonics,
SciPy and python-flint 0.9.0. Keep the split rays above. For the first two
nodes use 0.002 J/K and conductances (0.016, 0.004) W/K, then hold out
(0.012, 0.004). For each ray the final difference kernel is
g(t) = Σᵢ (−1)ⁱ Qᵢ exp((t−1)Kᵢ/C)/C. Its curvature can change sign.

Search over a filled interval and a right tail of length e, with total
length 1/4 s and fixed mean. Check the two moments with fractions. For
any affine line L, a feasible normalized density p satisfies
∫pg ≤ L(mean) + 4∫max(g−L,0). On 4096 panels bound the linear
interpolant's positive part by trapezoids and add max|g″| Δt²/8
once, since p integrates to one. The complement 4−p on this support
preserves both constraints and reverses the objective about a fixed
midpoint. Thus gap_K bounds the distance from each feasible endpoint
(low_K, high_K) to its optimum over **all** such clocks. Arb intervals
use the supplied binary joules. Compare the scalar controls with
Physics scalar_pulse rational endpoints and their sum with diagonal_reference.

合成算例中，两束光对末温差上限的贡献分别比居中与两端照明中较大者高
0.114、38.114 μK。留出第一束取两端，严格改善未决，第二束提高
53.883 μK。两束合计每端最优差距分别小于 6.40、3.92 nK。
每束在不同节点共享时程，两束之间独立。仅适用于此初始冷态对角热网，
不包含光学误差、节点耦合或实测依据。
