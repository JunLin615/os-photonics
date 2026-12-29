# Fiber beating at a finite receiver / 有限接收面的光纤模式拍频

```js
const fiberbeat=require('./os_photonics/fiberbeat.cjs');
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1,source:'synthetic',
  forward:{HE11_x:[1,0],TM01:[1,0]},lengths_nm:[0,1000],
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI}};
const r=fiberbeat(p);
console.log(r.forward_W,r.pairs[2].beat_length_nm,r.samples.map(s=>s.sector_net_W));
```

## English

In a uniform straight circular step-index fiber, prescribe mutually
coherent forward peak-phasor power waves at z=0 in √W as [real,imaginary]
pairs. Name components HE11_x, HE11_y, TE01 or TM01. Omitted components
are zero. Use [fiberhe](fiberhe.md) and [fiberhigher](fiberhigher.md)
lossless indices or material inputs and vacuum wavelength, 0.8 ≤ V ≤ 5.
Unavailable modes are rejected. The HE11 pair uses the fixed Cartesian
basis of the launch plane. Its exact degeneracy preserves relative
phase. A higher branch in the numerical cutoff guard is not propagated.

Alternatively supply `{port,sector,lengths_nm}` where port is the actual
sampled [fiberport](fiberport.md) result with include_higher enabled.
This takes only its projected forward vector, after checking the basis
labels and propagation constants. omitted carries the unused backward
and signed unassigned powers and input window diagnostics. The sampled
vector may already have aperture bias. There is no recovery of missing
waves and no propagation of their uncertainty. Keep the launch source
and original data. Other hybrid modes, radiation, reflections, coupling,
bending, attenuation and facet scattering are outside this model.

Use up to 1024 lengths_nm. Each is a distance L in nm from the same
launch plane. With exp(−iωt), vᵢ = aᵢ exp(+iβᵢL). The sample forward
is v and forward_W at top level is the full-plane power in the prescribed
subspace. Inspect each signed Δβ and beat length 2π/|Δβ| in pairs.
Differences within 10⁻¹² of the larger β suppress beat length, with the
HE11 pair explicitly degenerate. Nominal phase and averaging still use
the calculated β. Phase must stay below 10¹⁰ rad. This guard cannot
bound accumulated material or manufacturing error. The calculation is
monochromatic. Repeat at each wavelength with valid dispersion data and
launch amplitudes, checking [fiberband](fiberband.md) for cutoff changes.
Length averaging does not represent a spectral bandwidth.

**Receiver.** Evaluate the signed axial Poynting flux inside a centered
sector of radius sector.radius_nm, centered at center_rad counterclockwise
from +x, with total span_rad in (0,2π]. The result is an observation of
the prescribed fields, without inserting a physical mask. For the unit
modes form the real matrix

    Gᵢⱼ = ∫sector (Eᵢ × Hⱼ)·z dA / 2 .

sector_net_W = Re Σ Gᵢⱼ vᵢ vⱼ*. The simultaneous window_forward and
window_backward arrays are the projections (Gᵀ ± G)v/2 in √W when
the fields are set to zero outside the sector. They do not determine
the sector flux by themselves. Nonzero window_backward can occur with
strictly forward launch. For a uniform length distribution over L±d
use half_range_nm=d, default zero and at most the shortest L.
mean_sector_net_W multiplies each power term by sinc((βᵢ−βⱼ)d) with
sinc(x)=sin(x)/x. The projected amplitudes are at L, without averaging.

Angular products have orders at most four. Integrate their finite
Fourier series over the exact sector using 12 azimuths. Radial quadrature
uses four-point Gauss panels in the core and log radius in the cladding,
split at the interface. panels defaults to 12, even 4–128. Compare with
half as many via max_gram_delta, sector_delta_W and mean_delta_W.
These changes are diagnostics only. Independently refine for large disks.

The example gives 2 W total, 3648.406 nm beat length and half-core fluxes
0.942409 W and 0.586405 W. Averaging over a whole beat gives 0.633055 W.
Run `node tests/fiberbeat.cjs` for an independent Cartesian field sum with
Simpson integration, direct fiberport comparison, length averaging,
degeneracy and full-disk limits.

## 中文

取均匀直线无损圆形阶跃光纤，采用 fiberhe 和 fiberhigher 的真空波长与材料
约定，0.8 ≤ V ≤ 5。z=0 处给定相干前向振幅 forward，各分量为实虚数对，
单位 √W。可用 HE11_x、HE11_y、TE01、TM01，未给分量取零。HE11 简并对
沿用固定笛卡尔基，保持相对相位。截止保护带内不传播高阶模。

也可给出 port、sector、lengths_nm，port 直接取 include_higher 为真的
fiberport 采样结果。核验模式名和传播常数后只传播前向投影。omitted 保留
未使用的反向功率、有符号余量及窗口诊断。输入投影可能已受截断影响，
本模型不恢复缺失场或传播其误差。不含其他混合模、辐射、弯曲、损耗、
模式转换、反射或端面散射。

lengths_nm 至多 1024 项，均相对于同一输入面。采用 exp(−iωt)，各模乘
exp(+iβL)。pairs 给出传播常数差和拍长。差值不超过较大 β 的 10⁻¹²
则不报拍长，传播与平均仍使用名义值。相位小于 10¹⁰ rad，仍需自行评估材料
及制造误差。仅限单色，扫波长时重新给定材料与入射场，注意 fiberband 的
截止区间。长度平均不能代替光谱平均。

扇形区域以纤轴为圆心，半径用 nm，center_rad 从 +x 逆时针计，span_rad
为总张角。sector_net_W 是给定场在扇区内的有符号轴向能流。window_forward
和 window_backward 是把扇区外场置零后按上式得到的投影，不代表实际插入光阑
后的散射。纯正向输入也会出现假反向分量。half_range_nm=d 默认零，不超过
最小长度。mean_sector_net_W 对 L±d 范围内均匀平均，交叉项乘上述 sinc，
简并项保持不变。振幅仍在名义长度处给出。

角积分用 12 个方位的有限傅里叶级数，径向按芯包界面分段，包层取对数半径，
每段采用四点高斯积分。panels 默认 12，允许 4–128 的偶数。与半数区间
比较得到矩阵与功率变化量，不能替代独立加密。示例总功率 2 W，拍长
3648.406 nm，半芯功率依次为 0.942409、0.586405 W。整拍平均为 0.633055 W。
测试采用笛卡尔复场叠加及独立辛普森积分，对照端口再投影、长度平均与圆盘极限。
