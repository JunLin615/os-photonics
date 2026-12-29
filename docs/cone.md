# Polarized cone on a tilted filter · 倾斜滤光片与偏振光锥

Run `node tests/cone.cjs` in a checkout. The following synthetic dichroic
uses six high/low pairs tuned at 45°. It samples three signal wavelengths,
with no claim about intervening wavelengths or measured performance.
在仓库根目录执行上述测试。下例合成二向色镜含六对高低折射率膜层，
按 45° 设计。信号仅采样三个波长，不能代表完整波段或实测性能。

```js
const cone = require('./os_photonics/cone.cjs');
const layers = Array.from({length:6},()=>[2.2,1.45]).flat().map(n=>({
  n, thickness_nm:532/(4*Math.sqrt(n*n-0.5))
}));
const example = {
  source:'synthetic', stack:{substrate_n:1.5,layers},
  tilt_deg:45, half_angle_deg:8, edge_irradiance:0.2,
  angle_limits_deg:[38,52], summary:true,
  lines:[
    {band:'pump',wavelength_nm:532,stokes_W:[1,0.5,0.25,0]},
    ...[650,750,850].map(wavelength_nm=>({
      band:'signal',wavelength_nm,stokes_W:[1/3,0,0,0]
    }))
  ]
};
for (const [rings,azimuths] of [[2,8],[4,16],[8,32]]) {
  console.log(cone({...example,rings,azimuths}).bands);
}
```

| Rings × azimuths / 环数 × 方位数 | Pump transmission / 激发泄漏 W | Signal transmission / 信号通过 W | Pump outside limits / 激发超限 W |
| --- | ---: | ---: | ---: |
| 2 × 8 | 0.046519 | 0.728016 | 0 |
| 4 × 16 | 0.046399 | 0.728401 | 0.015480 |
| 8 × 32 | 0.046368 | 0.728500 | 0.030183 |

## Geometry and weights

Use an [isotropic coherent film](../README.md) stack, in order from
the incident medium to the substrate. The chief ray travels along lab
+z. The inward normal points into the substrate at polar angle tilt_deg
and azimuth azimuth_deg (default zero, +x toward +y). Use degrees and
require tilt_deg + half_angle_deg < 90°. A zero half-angle gives one ray.

Sample a circular sine-condition pupil, with q = sin²θ/sin²(half angle)
for polar angle θ from the chief ray. Use midpoint rings in q and equally
spaced azimuths starting at +x (defaults 4 × 12). Irradiance varies as
edge_irradiance raised to q, with edge-to-center ratio in (0,1], default 1.
Weights normalize to each line's incident watts. No further cosine factor
applies to ray powers. Assume no clipping and mutually incoherent angular
samples. Coherent superpositions require the [pupil](pupil.md) solver.

angle_range_deg is the full geometrical incidence interval. Relative to
angle_limits_deg (default [0,90]), angular_margins_deg reports the lower
and upper clearances, negative for a violation. The example spans 37°–53°
and both margins are −1°. outside_limits_W is a quadrature estimate.
Its sharp angular cutoff can require much finer sampling than total powers.
Limits never clip the calculation. Sum each line's power once per band.
T enters the substrate, and absorbed_W covers only finite layers.

## Polarization and spatial statistics

For exp(−iωt), specify Stokes [I,Q,U,V] in W. In the transverse input basis,
I is total line power, Q the first component power minus the second, and
U+iV twice the complex correlation of the first component with the conjugate
second. Require I>0 and polarization magnitude ≤ I. Transport lab x,y
by the shortest rotation from +z to each unit ray k. Then rotate into

    s = normalize(normal × k),  p = s × k.

At normal incidence use the transported second axis for s. In samples,
all Stokes vectors refer to (p,s), with p recomputed as s × k for each
outgoing direction. This reverses the sign of reflected p relative to
the film solver's fixed tangential convention. Power scaling uses the
film flux coefficients and phase differences. A lossy or evanescent exit
has no real ray Stokes output here, so transmitted_k and transmitted_stokes_W
are null. Its transmitted_W remains available. summary:true omits samples.

Optional baselines_nm are lab displacements r₁−r₂. For each wavelength
the incident and reflected 3×3 laboratory correlation matrices sum ray
power coherencies rotated to x,y,z, times exp(i 2π n k·(r₁−r₂)/λ_vac).
Each entry is [real,imaginary] in W. At zero displacement the trace
equals the corresponding line power. These are power-weighted plane-wave
statistics, without beam area normalization, finite aperture or interference
between directions. No absolute irradiance or phase relation between lines
is inferred. Preserve source, inputs and refinement results.

## 坐标、权重和偏振

采用相干各向同性膜系，按入射端到基底排列。主光线沿实验室 +z，
法线从入射侧指向基底，极角 tilt_deg，方位角 azimuth_deg 从 +x 向
+y 计，默认零。倾角与半锥角之和须小于 90°。零半锥角取单条光线。

圆形正弦条件入瞳按归一化半径平方 q 等分取中点，方位从 +x 等距
采样，默认 4 环、12 方位。辐照度正比于 edge_irradiance 的 q 次方，
边缘与中心比值默认 1。每条谱线按入射瓦数归一化，各方向互不相干，
不再乘余弦。假设无截光。相干叠加请用 pupil。

angle_range_deg 给出完整几何入射角区间。angular_margins_deg 为相对
给定角度限制的下、上余量，负值表示越界。本例两侧均为 −1°。采样
所得 outside_limits_W 对网格敏感，粗网格可能漏掉越界光线。限制只
用于报告。逐波段统计入射、反射、透射和有限膜层吸收功率。透射包括
进入基底后的损耗。

采用 exp(−iωt)。输入 Stokes [I,Q,U,V] 单位 W。I 为总功率，Q 为两
分量功率差，U+iV 为第一分量与第二分量共轭相关量的两倍。以最小
旋转将实验室 x,y 从 +z 搬运至各光线，再转到上述 p,s 基底。法向时
取搬运后的第二轴为 s。每个出射方向均重新定义 p=s×k，因此反射 p
相对膜系固定切向约定变号。吸收或倏逝出射端仅保留透射功率，方向和
Stokes 为空。summary:true 可省略逐光线结果。

可选 baselines_nm 为实验室位移 r₁−r₂。按上式对各方向的相位因子和
偏振相关矩阵加权，逐谱线输出入射和反射的实验室三分量空间相关矩阵。
各项为 [实部,虚部]，单位 W。零位移的迹为相应功率。未按光束面积
归一化，不推断绝对辐照度、方向间干涉或谱线间相位。请保留输入、
来源和采样加密结果。
