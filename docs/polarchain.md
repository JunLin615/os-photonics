# Connecting polarization ports / 偏振端口串联

Run `node tests/polarchain.cjs` with Node 18+ in the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下合成示例串联膜系、晶体与周期器件。
The synthetic example selects a transmitted diffraction order after a film
and an anisotropic plate.

```js
const solve = require('./os_photonics/polarchain.cjs')
const port = {wavelength_nm:532,index:1,unit:'W',direction:[0,0,1],
  p_axis:[1,0,0],s_axis:[0,1,0],v_convention:'p_conj_s'}
const source = {...port,stokes_W:[2,0,0.8,1.2]}
const stages = [
  {device:{task:'film',wavelength_nm:532,substrate_n:1.3,
    layers:[{n:1.7,thickness_nm:80}]},side:'T'},
  {device:{task:'anisotropic',wavelength_nm:532,incident_n:1.3,substrate_n:1,
    layers:[{n_u:1.6,n_v:1.4,axis_deg:27,thickness_nm:200}]},side:'T'},
  {device:{task:'vectororders',wavelength_nm:532,period_nm:700,thickness_nm:100,
    indices:[[1.5,1,1],[1,1.5,1],[1,1,1]],slices:16},side:'T',m:1,n:0}
]
const result = solve({task:'polarchain',source,stages})
console.log(result.output,result.jones)
const ray = result.output
const frame_axes = [ray.p_axis,ray.s_axis,ray.direction]
const continued = solve({source:ray,stages:[{side:'T',frame_axes,distance_nm:133,
  device:{task:'film',wavelength_nm:532,substrate_n:1}}]})
console.log(continued.output.stokes_W)
const receiver = {...port,v_convention:'conj_p_s'}
console.log(solve({source,receiver}).output.stokes_W)
```

The first call gives 0.00909736 W along (0.76,0,0.649923). The aligned
identity stage adds π/2 phase and leaves Stokes unchanged. The final
conversion without devices gives [2,0,0.8,−1.2] W. Keep stage inputs,
source provenance, solver warnings and discretization with any result.
The coarse grating here illustrates the connection only.

首次联算得 0.00909736 W，方向为 (0.76,0,0.649923)。沿该方向放置
恒等器件并传播四分之一波长，振幅相位增加 π/2，Stokes 不变。最后
无器件转换得到 [2,0,0.8,−1.2] W。保留各级输入、源数据出处、求解器
警告及离散参数。此处粗网格光栅仅演示连接。

## Conventions checked / 已核对的约定

Use exp(−iωt), complex pairs [real,imaginary] and Jones amplitudes in
√W. I and Q are the sum and difference of p,s powers. U is twice the
real part of ⟨p conj(s)⟩. The following two encodings differ only in V.

采用 exp(−iωt)，复数为 [实部,虚部]，Jones 振幅单位 √W。I、Q 为 p,s
功率之和与差。U 为 ⟨p conj(s)⟩ 实部的两倍。下列编码仅 V 符号不同。

| v_convention | V | Examples / 示例 |
| --- | --- | --- |
| p_conj_s | 2 Im⟨p conj(s)⟩ | [stokes](stokes.md), [polarimetry](polarimetry.md), [mueller](mueller.md), [polarpsf](polarpsf.md) |
| conj_p_s | 2 Im⟨conj(p) s⟩ | [orderbeam](orderbeam.md), [vectororders](vectororders.md), [cylinder](cylinder.md), [solidangle](solidangle.md) |

For identical axes use D = diag(1,1,1,−1). Changing both input and
output convention of a Mueller matrix gives D M D. Jones itself does
not change. A physical basis change acts separately through the matrix
of new basis vectors dotted with old ones. Power coherency transforms as
C′ = J C J†. Handedness is the sign of (p_axis × s_axis) · direction.

同一组基矢下用 D = diag(1,1,1,−1)。若同时改变 Mueller 矩阵的输入输出
编码，得到 D M D。Jones 本身不变。实际基变换另由新旧基矢点积矩阵
实现。功率相干矩阵按 C′ = J C J† 变换。handedness 为
(p_axis × s_axis) · direction 的符号。

## Adapters / 求解器适配

- film uses two separate tangential p and s responses. anisotropic
  supplies a normal-incidence fixed x,y matrix and oblique supplies a
  tilted uniaxial stack matrix. All preserve the tangential x direction
  on reflection. For input cosine c and signed exit direction z component
  d, use √(n_out |d| / (n_in c)) diag(1/d,1) J_xy diag(c,1).
  This handles the reflected p sign once, consistent with [ellipsometry](ellipsometry.md).
- orderbeam and vectororders already use local right-handed power waves.
  Select side R or T and signed m,n (n = 0 for orderbeam). Use a single
  propagating order. Plain lattice gives fixed tangential fields for a
  single drive. grating uses Ey and tm also provides Hy ratios. The
  adapters use the full response kernels to avoid double normalization.

膜系分别求切向 p 与 s 响应。anisotropic 给出正入射固定 x,y 矩阵，
oblique 支持倾斜单轴材料。三者均在反射时保持切向 x 方向。上式中
c 为入射余弦，d 为出射方向带符号的 z 分量，反射 p 只翻转一次。
orderbeam 和 vectororders 已是局域右手功率波，选 R 或 T 及带符号
m,n（orderbeam 取 n = 0），每次仅接一路传播级。lattice 原始输出是
单个激励的固定切向场，grating 用 Ey，tm 另给 Hy 比值。适配器直接调用
完整偏振响应，避免重复归一化。

For the legacy stokes reflection at positive angle θ, declare direction
[sin θ,0,−cos θ], p_axis [cos θ,0,sin θ] and s_axis [0,1,0]. These
orthonormal axes have handedness −1. The default device exit instead uses
p_axis [−cos θ,0,−sin θ]. A V encoding flip alone would miss this difference.

把旧 stokes 反射结果接入时，正入射角 θ 对应 direction
[sin θ,0,−cos θ]、p_axis [cos θ,0,sin θ]、s_axis [0,1,0]，三者手性
为 −1。器件默认出射 p_axis 为 [−cos θ,0,−sin θ]。仅改变 V 编码
不能补偿该基矢差异。

## Limits / 限制

source requires all port fields shown above plus physical stokes_W.
receiver, when present, declares a final basis and encoding without
stokes_W. Both permit either handedness. Device frame_axes lists its
local x,y,z unit axes in world coordinates, right-handed, default identity.
Supply angles in each local device frame. Each connection checks equal
vacuum wavelength and real index, matching propagation within 1e−10
in direction norm and orthonormal transverse axes. Exterior indices
default to 1. Each distance_nm is the nonnegative ray length before that
stage. Its link includes exp(i 2π n distance_nm / wavelength_nm).
Device reference planes are their faces, with lateral phase origins on
the selected path. No automatic position matching is performed.

source 必须包含示例全部端口字段和物理可行的 stokes_W。可选 receiver
指定输出基与编码，不传 stokes_W。两端均允许两种手性。frame_axes
依次为器件局部 x,y,z 在世界坐标中的单位轴，要求右手，默认单位阵。
角度使用局部坐标。连接检查真空波长、实折射率相等，传播方向向量差
模小于 1e−10，偏振基正交且横向。外介质折射率默认 1。distance_nm
是该器件前沿光线的非负传播距离，link 包含上式相位。参考面为器件
表面，横向相位原点在所选路径上。程序不自动匹配位置。

The returned Jones matrix connects the source to the final basis.
Up to 16 devices are traversed once with complete interception of the
selected beam. unselected_W includes all other ports, losses and numerical
errors. Do not treat it as absorbed power. The model omits feedback,
finite-aperture clipping, coherent recombination and evanescent coupling.
Integrate spatial densities or scattering widths separately. W/m, W/m²,
cylinder widths, solidangle cross sections and angularly integrated
Stokes lack the specified single-ray W port. Modal ports need an
independent field overlap and normalization before connection.

总 Jones 矩阵连接源基与最终基。至多 16 个器件，按单程全口径截获所选
光束计算。unselected_W 包含其他端口、耗散及数值误差，不可直接当作吸收。
未计反馈、有限口径截断、相干合束或倏逝耦合。空间密度和散射截面需
另外积分。W/m、W/m²、圆柱散射宽度、solidangle 截面和角积分 Stokes
均不满足单光线 W 端口约定。模式端口需另行计算场重叠和归一化。
