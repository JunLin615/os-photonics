# Spectral shape from complementary pairs / 用互补分光反演谱形

Pass JSON on stdin to `python -m os_photonics.pupil_spectrometer` or
use compare. After installation run `python benchmarks/pupil_spectrometer.py`
with NumPy and Node for the four-knot study.

```python
from os_photonics.pupil_spectrometer import compare
from os_photonics.pupil_profile import enclose

def frame(name, split, t, c, response):
    return dict(id=name, split=split, T=t, C=c, response=response, gain_ratio=[1,1])

result = compare(source="synthetic",kind="synthetic",alpha=.05,offsets_nm=[-1,1],
    independent_dark_free=True, simultaneous=True, unsaturated=True,
    fixed_shape=True, complete_support=True, frames=[
        frame("blue","fit",6000,4000,[[1,1],[0,0]]),
        frame("red","holdout",4000,6000,[[0,0],[1,1]])])
if result["status"] == "not_excluded":
    print(enclose(profile=result["profile"], center_nm=[532,532],
                  stack=dict(substrate_n=1.5), polarization="p", angle_deg=[45,45]))
```

Assume a nonnegative piecewise-linear **source power per vacuum nm**,
zero outside the knots, with a fixed normalized shape. Brightness
may vary by setting. Give 2–4 increasing offsets relative to one
calibrated anchor wavelength. The instrument's complementary T and
C spectral fractions are r and 1−r. Supply hard lower and upper
r values at every knot, linear between knots. Calibration must cover
the full anchor uncertainty, polarization and angular distribution.
Detector response within a port must be spectrally flat after these
assumptions. gain_ratio is the positive T/C full-beam response ratio.
Response and gain errors may vary separately for every exposure.
A common systematic calibration error could make this conservative.

Use 2–32 fixed simultaneous pairs, raw independent dark-free Poisson
channels with no clipping, and predetermine the family risk, response
curves and roles. Do not subtract dark counts. Any unmodeled wings
can invalidate both the calibration and the [film transfer](pupil_profile.md).
Measured input requires actual data and evidence for the assumptions.
The specified risk concerns this fixed spectrometer family only.
To combine with other noisy monitors, allocate error across families
before collecting counts.

## Why normalized mass matters

Condition on each total. With source-weighted share f and gain g the
T probability is g f / (g f + 1−f). Invert the two-sided binomial
deviance at log(2N/alpha) for N pairs. Transform opposite endpoints
of probability and gain to enclose f. Zero pairs are uninformative.

Write the normalized spectrum as a convex combination of normalized
triangular basis functions. Each coefficient is its integrated power
share. On a linear half-hat from knot i to j, mean response is
(2rᵢ+rⱼ)/3. Average adjacent segments by length. Require the
lower response dot mass to be at most the observed upper share,
and conversely for upper response and lower share. Eliminate the
last mass, enumerate vertices of the clipped simplex by rational
determinants and optimize each held response over fit vertices only.

The returned profile carries all fit vertices as mass_rays. Each
row is proportional to a normalized mass vector. Integer strings
preserve exact weights through JSON. Keep the full object together.
The [0,1] height pairs are placeholders, since correlations live in
mass_rays. The profile bounds optimize over that convex hull.
joint_masses gives one rounded mass vector satisfying all rows.
A holdout_mismatch blocks acceptance even though the fit profile
remains available for diagnosis.

## Synthetic holdout / 合成留出

[Protocol](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223419006).
The benchmark uses 12-point Gauss integration per segment to generate
the Poisson means and check a joint witness. Recursive Fresnel powers
give a separate p-polarized reference at 47.5°. Each row is a
separate .05 family.

| Relative heights | True held share | Predicted share | Reference T | Predicted T |
|---|---:|---:|---:|---:|
| 0,1,.5,0 | .62564 | .61849–.62963 | .055029 | .054979–.055097 |
| .2,.1,1,.4 | .53881 | .52952–.54799 | .055720 | .055620–.055822 |
| 1,0,0,0 | .43333 | .43133–.44187 | .053965 | .053935–.054027 |

All three share widths are below .05 and T widths below .001.
Adding 50,000 to held T counts rejects all three cases without
changing either prediction. The results do not establish a unique
spectrum or characterize a physical instrument.

光源谱密度和互补分光响应在同一组 2 至 4 个波长偏移节点间线性，
节点外光源功率为零。各次亮度可变，归一化谱形不变。输入同步无暗
泊松计数、逐节点响应区间和通道满束增益比。按总计数条件化后转为
份额区间，在积分功率单纯形上裁剪，保留节点间相关性。mass_rays
每行为一个顶点的整数比例，必须与原谱形记录一起传递。留出不参与
拟合，失配时预测仅供诊断。不同计数族须预分配总风险。三组合成
例均达到宽度与覆盖要求，无新增实测。
