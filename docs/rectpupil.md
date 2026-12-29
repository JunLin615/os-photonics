# Rectangular port and high-NA pupil / 矩形端口与高 NA 入瞳

```js
const rectpupil=require('./os_photonics/rectpupil.cjs');
const grid=x=>Array.from({length:3},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1000,box_nm:[1750,1250],core_nm:[750,250],n_core:2,
  n_clad:1.45,polarization:'Ex',harmonics:3,
  focus:{na:0.9,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=rectpupil(input);
console.log(r.fine.eta,r.fine.pixel_limit,r.fine.collection_limit,
  r.fine.radiated_W,r.angular_delta_eta,r.basis_delta_eta);
```

## English

Use [rectvector](rectvector.md) Ex or Ey sector, real n_core ≥ n_clad > 0
and full centered [x,y] box_nm and core_nm dimensions. Specify the vacuum
wavelength_nm once. harmonics defaults to 3, range 2–5. Supply a [focus](focus.md)
pupil without points_nm or wavelength_nm, up to 2048 samples. Its index n
(default 1) is the homogeneous exterior. The pupil phasors in V/m are constant
within each angular pixel. The optical and box axes coincide at z=0.

This is a **prescribed aperture** in an infinite PEC screen. Take the full
1 W forward modal tangential E at the mouth, zero E outside. The same transverse
E launches toward −z by time reversal of the real modal trace. No field is
matched back into the guide. radiated_W may differ from 1 W. Its difference
from 1 W gives neither reflection nor absorption. Use the normalized overlap
for the fraction of pupil power in the time-reversed radiation pattern.
Actual delivered guided power requires a separate self-consistent junction solve.

Integrate the centered aperture Fourier transform F of E_t analytically in
the core and cladding rectangles. For the outgoing direction
(s cos φ, s sin φ, −c), use c = cos θ, s = sin θ, k = 2πn/λ in SI and
evaluate F at transverse wave vector k s (cos φ,sin φ). In the radial and
azimuthal frame the angular amplitudes are

    B = k/(2π) (F_radial, c F_azimuthal)
    P = n/(2Z₀) ∫ |B|² dc dφ .

This accounts for both the angular Jacobian and the longitudinal electric
field. The radial factor remains finite at grazing incidence. The reciprocal
complex numerator is the **bilinear** integral of B against −i f √c E_pupil
in the same frame over the NA cone, weighted by n/(2Z₀). Equivalently it is
the aperture integral of (E_aperture × H_focus)·z/2. Divide by the square
root of radiated_W times pupil_W for overlap. eta is its squared magnitude.

collection_limit is the power fraction in the cone. pixel_limit additionally
constrains polarization and phase to be constant per pixel. matched_focus
is the 1 W pupil attaining that discrete bound, with positive real overlap
when reused in this model. It is computed from conjugate cell integrals
divided by each cell's pupil power weight. focus itself samples pixel centers.
coarse, middle and fine use 1, 2 and 4 midpoint subdivisions per axis in
each pixel. The outer angular band is integrated separately. low_order uses
half the fine harmonic cutoff at the same fine quadrature.

The synthetic example gives eta 0.82770, pixel limit 0.92456, NA limit
0.94439 and prescribed radiated power 0.51558 W. Doubling the harmonic
cutoff changes eta by +0.03918, the final quadrature step by −0.00340.
Refine both and check aperture dimensions before interpretation.
Tests compare spatial quadrature of actual focus fields, a small-opening
TE01 power limit, crossed polarizations, axis exchange and the matched pupil.

## 中文

矩形芯与屏上开口均居中，box_nm 和 core_nm 是 [x,y] 全尺寸，沿用 rectvector
的 Ex 或 Ey 对称扇区。真空波长只在顶层指定，谐波阶数默认 3，范围 2 至 5。
focus 按同名模块输入，不附带波长或采样点。外部折射率 n 默认 1。
入瞳最多 2048 个像元，复电场在各自角像元内取常值，光轴与波导轴在端面重合。

采用无限理想电导屏的给定开口场，取 1 W 导模的横向电场，开口外切向电场为零。
从 −z 入射的聚焦场与反向辐射谱按互易关系积分。模型没有回代端面反射，
radiated_W 与 1 W 的差不能作为反射或吸收。eta 表示入瞳功率与时间反演辐射
图样的匹配比例，实际导入功率还需自洽的端面解。

上式包含径向和方位分量不同的倾斜因子。复重叠分子等于端面电场与 focus 磁场
叉乘的轴向积分的一半，不取共轭。collection_limit 给出 NA 锥内功率占比，
pixel_limit 加入像元离散限制，matched_focus 为达到该上限的 1 W 入瞳。
各像元按两方向分别细分 1、2、4 份，low_order 在最细角积分下对照半阶基函数。
合成示例 eta 为 0.82770，两种上限分别为 0.94439 和 0.92456，规定开口辐射
0.51558 W。谐波和角积分的最后一次加密分别改变 eta 约 +0.03918 与 −0.00340。
测试覆盖独立空间积分、小孔解析功率极限、交叉偏振、轴互换及匹配入瞳。

## Precompensating a crystal / 晶体前入瞳补偿

```python
from os_photonics import solve
case = solve({"task": "examples"})["rectpupil"]
case["stack"] = {"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":1250}]}
a = solve(case)["result"]["plate"]
print(a["eta"], a["phase_limit"], a["limit"])
```

An optional [crystalfocus](crystalfocus.md) stack uses the shared exterior
and the same reference planes. The original fine results still describe
the bare prescribed aperture. plate.eta is the normalized overlap power
**relative to the incident pupil before the plate**. In the pixel power
inner product let m be the bare unit matched pupil and J the plate
transmission including host-phase removal. The objective is

    pixel_limit |⟨J†m, u⟩|² / ⟨u, u⟩

The conjugate transpose accounts for loss and conversion. corrected_focus
rotates both components of each input pixel by one phase to attain phase_limit
without changing local polarization or power. matched_focus normalizes
J†m to one watt in the rectpupil convention, attaining limit with free
complex vector control (null if the target is dark). transmission and
reflection refer to the original pupil. Replay each solution through the
stack to obtain the corresponding power budget. No actuator model.

合成算例中，3×12 网格的原始、纯相位、完整复矢量匹配比例分别为
0.29561、0.38322、0.60334。将相同均匀入瞳改成 9×36 后为
0.28794、0.38287、0.61529。矩形端口积分在像元内细分，晶体矩阵则取
像元中心。应独立检查入瞳采样和波导谐波阶数。上述比例不等于实际导入功率。
