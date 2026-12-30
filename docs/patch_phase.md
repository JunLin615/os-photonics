# Signed probe paths from counts / 由计数反演有符号光程

```python
from os_photonics.patch_phase import solve

def port(count):
    return dict(count=count, dark_count=1000, duration_ratio=10)

def frame(bias, d, s):
    return dict(bias_turns=bias, difference=port(d), sum=port(s),
                response_ratio=[.999999,1.000001], visibility=[.9999999999,1])

request = dict(source="synthetic complementary counts", kind="synthetic",
               wavelength_nm=633, prior_m=[-1e-10,1e-10], zero_turns=[-1e-7,1e-7],
               frames=[frame(0, 5252, 799999994948),
                       frame(.25, 399935800100, 400064200100)],
               alpha=.05, max_arcs=64, stationary=True, simultaneous=True,
               unsaturated=True, linear_poisson=True, stable_background=True)
print(solve(**request)["regions_m"])
```

Or send the request as JSON to
`python -I -m os_photonics.patch_phase < request.json`. This readout
uses no pump calibration or mechanical solver. Supply a signed
optical path d in metres as a bounded search interval prior_m.
For the [guided cube](patch_loads.md) d is twice the difference of
the two front displacements along +z. Do not double it again.
A single unknown phase zero z in zero_turns applies to all settings.
For a stationary weak probe with exact positive vacuum wavelength λ,
known additive phase step b in turns and visibility V in (0,1],

    p = (1−V)/2 + V sin²(π(b + z + d/λ))

is the optical power fraction in the difference port. The sum port
receives 1−p. Include imperfect overlap and unequal arm powers in
visibility. There is no additive stray light beyond the supplied
background model. V and the positive detector response ratio r
(difference over sum) may vary independently within their intervals
at each step. Include static reflection phases in the common zero.

## Inversion / 反演

Each port supplies raw illuminated and dark counts and the dark/on
duration ratio. Require fixed exposures, simultaneous complementary
readings, linear unsaturated Poisson observations, stable backgrounds
and a stationary path across all steps. Use synthetic or measured
provenance. For m settings invert each of the 4m Poisson means with
the existing numerical Chernoff calculation at log(8m/alpha). Apply
one family budget, including when inspecting a step alone. No repeated
stopping rule is included.

Subtract time-scaled background means. For net means D,S the fraction
is D/(D+rS). Allow either port to go dark and require some positive
light overall. Invert the resulting fraction and visibility intervals
to bound sin². Bisect on [0,1/2] turns using rational sine enclosures.
When a comparison is unresolved, use the bound

    |sin²(πu) − sin²(πv)| ≥ 4 |u−v|²     for u,v in [0,1/2]

from the product of sines. Include both signs and every integer
translate inside the prior for z+d/λ. Intersect these unions across
steps **before** widening by the common zero and clipping to prior_m.
max_arcs limits generated arcs per intersection. Inspect status.
An empty intersection is incompatible. Missing acquisition assumptions,
exceeding the arc budget or retaining the entire nontrivial prior
gives unresolved. A bounded union can still contain both signs or
multiple periods. Endpoints are rounded outward after the numerical
count inversion. Nonempty regions do not establish the instrument
model or bias calibration.

## Synthetic replay / 合成复算

Run `OPENBLAS_NUM_THREADS=1 python examples/patch_phase.py` with Node,
SciPy and [Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936).
Use the [declared design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223451679)
with the earlier 610 nm left-half pump continuum path near −16.1693 pm
as generator. Compute the 633 nm difference and sum by complex field
subtraction and addition, separately round the signals, then add 100
background counts per port. Dark totals are 1000 over ten times the
duration. Use alpha=0.05 per two-step experiment, prior ±100 pm,
response ratio 1±10⁻⁶ and visibility from 1−loss to 1.

| Signal per step / 每步信号 | Zero half-width / 零位半宽 (turns) | Loss | Joint outer / 联合外界 (pm) | Relative upper estimate / 相对误差上估计 |
|---:|---:|---:|---:|---:|
| 10¹⁰ | 10⁻⁷ | 10⁻¹⁰ | [−21.123,−11.216] | 30.64% |
| 8×10¹¹ | 10⁻⁷ | 10⁻¹⁰ | [−16.637,−15.638] | 3.29% |
| 8×10¹¹ | 10⁻⁵ | 10⁻¹⁰ | [−22.904,−9.372] | 42.04% |
| 8×10¹¹ | 10⁻⁷ | 10⁻⁶ | [−16.637,−15.514] | 4.06% |

Zero bias alone retains both signs in all four cases. The quarter-turn
step resolves sign in each case. Both the quarter-turn step and joint
range meet the 5% comparison in rows two and four. With a ±1 µm
prior the separate control keeps three aliases. Another control
rejects inconsistent repeated steps even though separate zero shifts
would permit zero path in each one. These are deterministic synthetic
totals, without measured visibility, detector performance or resolution
evidence. A failed 5% outer check need not exclude a better estimate.

在给定双程光程先验中搜索，探测波长为真空波长。差端功率份额按上式
计算，和端为其补数。相位步为已知加性周数，反射等固定相位进入共用
零位。每步给出正可见度范围与差端对和端响应比。两个端口分别提供
原始亮暗计数和暗对亮时长比。所有相位步共用一次固定计数风险预算。
先反演扣暗后的功率份额，再枚举平方正弦的两支与整数周期。各步在
包含共用零位的相位轴上求交后，才消去零位并裁到先验内。结果可以
多段、跨零或未决。

在固定合成条带上，零偏置单独使用无法定符号。四分之一周相位步可
定符号，联合结果中仅表中第二、四行满足 5% 目标。扩大先验后仍有
三段别名。另有两帧各自允许零光程，却无法共用一个零位。所列计数
由复场正向生成，不表示仪器实测分辨率，也不含泵浦与探测两组联合
统计保证。
