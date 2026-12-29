# Film ellipsometry · 膜系椭偏

Run `node tests/ellipsometry.cjs` in a checkout. This synthetic total
reflection case gives ρ = 0.8−0.6i, Ψ = 45° and Δ ≈ −36.87°. The
observation reports Δ on a different branch, 323°. The signed residual
is about +0.13°. 在仓库根目录运行上述测试。下例全反射解析值为
ρ = 0.8−0.6i，Ψ = 45°，Δ ≈ −36.87°。合成观测以 323° 表示相位，
有符号残差约 +0.13°。

```js
const solve = require('./os_photonics/ellipsometry.cjs');
const sample = {
  wavelength_nm:600, angle_deg:60,
  observation:{
    id:'row1', source:'analytic', kind:'synthetic', instrument:'ideal',
    specimen:'A', split:'fit', reference:'ray',
    psi_deg:45, sigma_psi_deg:0.1, delta_deg:323, sigma_delta_deg:0.5
  }
};
const result = solve({
  reference:'ray', stack:{incident_n:Math.SQRT2,substrate_n:1},
  samples:[sample]
});
console.log(result.samples,result.residuals);
```

## Phase and amplitude

Use the [coherent isotropic film](../README.md) stack, vacuum wavelength
in nm and signed angle in degrees. Take exp(−iωt), +z into the stack,
incidence in xz, and a common phase plane at the entrance. For each
sample the complex pairs rp, rs and rho use [real,imaginary].

    ρ = rp / rs = tan(Ψ) exp(i Δ)
    Ψ = atan2(|rp|, |rs|),  0° ≤ Ψ ≤ 90°.

Declare reference explicitly. With ray, s = +y and p = s × k̂ on both
incident and reflected paths. With tangential, use the fixed +x electric
component for p on both paths, matching film.cjs. Reflection reverses
the x component of ray p. Thus ray rp is the negative of tangential rp
and the references differ by 180° in Δ. At normal incidence the ray
convention gives ρ = −1 when reflection exists.

branch_start_deg selects [−180,180) by default or [0,360) when zero.
With unwrap:true the optional delta_unwrapped_deg follows the nearest
turn in input order, resetting at a null. Use a continuous, finely sampled
scan. Jumps of 180° or more cannot be disambiguated. Scores always use
wrapped differences.

amplitude_floor is an absolute reflection-amplitude threshold, default
10⁻¹⁴. Set it according to experimental sensitivity. At or below it,
p_weak or s_weak gives null Δ. A weak s denominator also gives null ρ.
Ψ remains the computed amplitude angle when one channel is resolved.
both_weak makes all three null. The original complex coefficients remain
available. Do not treat null as zero.

## Comparison

Attach an optional observation to each sample, with fields as above,
unique id and one or both angles with positive degree-valued standard
uncertainties. Use measured or synthetic kind. Convert external sign or
time conventions first. Each observation declares its own reference.
The solver converts it to the model reference, then computes prediction
minus observation. Δ residuals wrap to [−180,180). A different 360°
branch therefore gives the same score.

The score sums squared standardized residuals z² independently across
channels. Optionally set huber_z = h > 0 to use 2h|z|−h² for |z|>h.
This limits outlier leverage. Correlated measurement errors, finite
instrument bandwidth and depolarization are outside the model.

For discrete inverse comparison replace stack with candidates (an array
of stacks), provide nonnegative delta_score and at least one fit row.
scores preserve candidate order. retained lists indices in fit-score
order within delta_score of the best. Missing predictions invalidate
the corresponding split score. No observations for a split also give a
null score. A candidate lacking a requested fit phase is ineligible,
and best_index is null if none qualify. Holdouts never decide rank.
Choose independent data and preserve the complete inputs and provenance.
A retained set has no implied confidence level.

## 相位和比较约定

沿用各向同性相干膜系输入，真空波长单位 nm，角度单位度。采用
exp(−iωt)，沿 +z 入射，入射面为 xz，以首界面为相位参考。复数按
[实部,虚部] 输出。reference 必填。ray 约定 s=+y，p=s×传播单位方向。
tangential 约定入射和反射均取固定 +x 切向电场作为 p。两种约定的
rp 相差负号，Δ 相差 180°。法向非零反射时 ray 约定给出 ρ=−1。

Δ 默认在 [−180,180) 内，branch_start_deg 设为 0 时改用 [0,360)。
unwrap:true 按输入次序就近展开，遇空值重新起算。请确保连续细采样，
相邻相位差达到 180° 时无法消歧。任一反射振幅不超过 amplitude_floor
（默认 10⁻¹⁴）时 Δ 为空。s 弱时 ρ 也为空。仅一通道弱时保留 Ψ，两者
均弱时三项均为空。请按仪器灵敏度设置阈值。

可按上例附加观测，标明实测或合成、来源、样品、仪器、唯一编号、
用途、偏振基准及一个或两个角度与各自的正标准不确定度。先统一外部
时间和符号约定。程序自动转换所声明的偏振基准，以预测减观测，Δ
残差取 [−180,180) 内最短差值。默认累加标准化残差平方，huber_z 可
降低异常值影响。未建模相关误差、有限带宽和退偏。

离散反演以 candidates 膜系列表替代 stack，指定非负 delta_score 和
拟合观测。保留拟合分数距最低分不超过容差的候选。缺少所需预测时
对应分组分数为空，拟合分数为空者不参与排名。全部无效时 best_index
为空。留出数据不参与排序。请独立划分观测，保留输入和来源。候选
范围不代表统计置信区间。

## Shared plate phase / 平板的共同往返相位

With substrate_thickness_nm, both polarizations share the random round-trip
phase Z of [backside](backside.md), E[Z^m]=μ^|m|. A sample may override
coherence. For reflection r=f+h Z/(1−gZ), the p,s cross covariance of
the returned terms is

```
h_p conj(h_s) (1−μ²) / [(1−μ g_p)(1−μ conj(g_s))(1−g_p conj(g_s))]
```

Add the product of the two means to obtain cross_ps = E[r_p conj(r_s)]
in the requested basis. This follows by summing the two geometric series,
grouped by the difference in return counts. Use tan Ψ=√(Rp/Rs),
Δ=arg(cross_ps), and degree=|cross_ps|/√(Rp Rs). This degree is normalized
cross coherence. A weak cross signal suppresses Δ. For μ<1 the complex
rp,rs,rho are null. Fitting such observations requires explicit
`observable="coherency"` on each sample, and an instrument that reports
these observables. Arbitrary depolarizing samples are outside this model.

Run `node tests/plate_observations.cjs`. An independent sweep of a
coherent spacer checks μ=0,0.55,1. At μ=0.55 the synthetic example gives
Ψ=18.09646°, Δ=−19.34627° and degree≈0.97892 in tangential coordinates.

两种偏振共享同一随机相位，反射互相关包含返回光的协方差。部分相干时
不输出单一复振幅比。使用实测角度前，须确认仪器输出与上述互相关定义一致，
并在样本声明 observable。这里未模拟一般退偏机制。
