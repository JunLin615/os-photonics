# Crystal in a converging beam / 会聚光束中的晶片

Run `node tests/crystalfocus.cjs` in the checkout with Node 18+.
在仓库根目录用 Node 18+ 运行上述测试。下例为合成输入。
The following input is synthetic.

```js
const solve = require('./os_photonics/crystalfocus.cjs')
const grid = a => Array.from({length:8},() => Array.from({length:16},() => [a,0]))
const result = solve({
  task:'crystalfocus',wavelength_nm:532,n:1,na:0.7,focal_length_nm:10000,
  ex:grid(1),ey:grid(0),points_nm:[[0,0,0],[130,-85,100]],
  stack:{layers:[{n_o:1.4,n_e:1.7,axis:[1,1,0],thickness_nm:420}]},
  analyzer:[[0,0],[1,0],[0,0]]
})
console.log(result.incident_W,result.transmitted_W,result.samples,result.warnings)
```

## Scope / 范围

Use a coherent monochromatic [focus](focus.md) pupil and a plane-parallel,
laterally uniform uniaxial stack in the converging cone **after** the
ideal aplanatic lens. The stack replaces the same axial thickness of the
homogeneous lens medium. Its faces are perpendicular to +z. All requested
points lie in the homogeneous exit region near the nominal geometric focus.
Both exterior indices equal n. Use a large focal length relative to the
wavelength. Lens feedback, clipping, finite crystal edges, spatially
varying thickness and evanescent illumination are excluded.

使用相干单色 [focus](focus.md) 入瞳，在理想消球差透镜**之后**的
会聚锥中放置平行平板单轴膜系。膜系横向均匀，替代相同轴向厚度的
均匀透镜介质，界面垂直 +z。采样点应在几何焦点附近的出射均匀区内。
两侧外介质折射率均为 n，焦距应远大于波长。不含透镜反馈、截光、
有限晶片边缘、横向变厚度或倏逝照明。

[coatedpupil](coatedpupil.md) uses a fixed incidence angle for a scalar
coating response. [polarpsf](polarpsf.md) accepts spatial Jones samples
at a common incidence angle and handles partially polarized inputs.
Here the complex pupil specifies a single coherent input with varying
propagation directions and full longitudinal focal components.

[coatedpupil](coatedpupil.md) 对单偏振膜系使用固定入射角。
[polarpsf](polarpsf.md) 接受同一入射角的空间 Jones 采样并支持部分
偏振光。本接口以复瞳场给定一个相干输入，包含各角度的传播方向与
焦场纵向分量。

## Geometry and phase / 几何与相位

Lengths use nm and exp(−iωt). ex and ey are peak V/m complex pairs
on the same midpoint cos θ rings and uniform azimuths as focus. Supply
stack.layers only, with at most 16 [oblique](oblique.md) layers.
Specify each real nonzero axis in laboratory xyz, with n_o and n_e
using [materials](materials.md) specifications. Up to 4096 rays and
two million ray-point pairs are allowed.

长度单位 nm，采用 exp(−iωt)。ex、ey 为峰值 V/m 复数对，与 focus 的
cos θ 中点环及等方位网格相同。stack 只接受 layers，最多 16 层，
各层沿用 [oblique](oblique.md) 约定。非零实光轴在实验室 xyz 中指定，
n_o 和 n_e 沿用 [materials](materials.md) 规格。最多 4096 条射线，
射线与采样点组合总数最多两百万。

For each sample let ρ = (cos φ,sin φ,0) and s = (−sin φ,cos φ,0).
Use the right-handed device frame (ρ,s,z), rotate each crystal axis
into it and solve with signed incidence −θ. The incoming direction
is −sin θ ρ + cos θ z and p = cos θ ρ + sin θ z. The pupil radial
and azimuthal components become p,s. [polarchain](polarchain.md)
converts the coupled tangential response into complex power-normalized
Jones matrices. Equal exterior media make their transmission action
on peak electric amplitudes identical to that on power waves.

每点取 ρ = (cos φ,sin φ,0)、s = (−sin φ,cos φ,0)。在右手局部器件
坐标 (ρ,s,z) 中重新表示各晶轴，入射角为 −θ。传播方向为
−sin θ ρ + cos θ z，p = cos θ ρ + sin θ z。入瞳径向与方位分量分别
成为 p,s。[polarchain](polarchain.md) 将耦合切向响应转换为复功率
归一化 Jones 矩阵。两侧介质相同，透射矩阵对峰值电场和功率波的作用
一致。

Multiply transmission by exp(−i k cos θ D) where k = 2π n/λ and
D is total thickness. This removes the propagation already present
in the reference focus. Rotate p,s components back to the virtual
Cartesian pupil returned as pupil.ex and pupil.ey. focus then applies
the vector rotation, sine-condition weights and coherent Debye sum.
With return_rays:true each ray gives its direction, incident p,s axes,
the uncorrected r,t and the subtracted host_phase_rad. Reflected p
follows s × reflected direction.

透射矩阵乘 exp(−i k cos θ D)，其中 k = 2π n/λ，D 为总厚度，以扣除
参考聚焦中已有的传播相位。将 p,s 分量转回虚拟直角入瞳 pupil.ex 和
pupil.ey，再由 focus 处理矢量旋转、正弦条件权重和相干 Debye 求和。
return_rays:true 同时返回各射线方向、入射 p,s 基、未扣相位的 r,t
以及扣除的 host_phase_rad。反射 p 按 s × 反射方向确定。

## Detection and evidence / 检测与证据

incident_W, reflected_W and transmitted_W are angular power integrals.
remainder_W includes dissipation and numerical error. Samples provide
E in V/m, H in A/m and time-averaged Poynting vector in W/m².
An optional complex unit xyz analyzer a gives the ideal electric dipole
projection a†E and analyzed_V2_m2 = |a†E|². Absolute detector watts require
a calibrated response. Local Poynting flux can be signed. This output
does not assume a scalar PSF or detector area.

incident_W、reflected_W、transmitted_W 为角谱功率积分。remainder_W
包含耗散和数值误差。采样输出 E（V/m）、H（A/m）和时均坡印廷矢量
（W/m²）。可选单位复三维检偏向量 a 给出理想电偶极投影 a†E 和
analyzed_V2_m2 = |a†E|²。实际探测瓦数需要标定响应。局部坡印廷
通量可带符号，此处未假设标量 PSF 或探测面积。

| Rings × azimuths / 环数 × 方位数 | Transmission / 透射 W | On-axis y / 轴上 y 检偏 V²/m² |
| --- | ---: | ---: |
| 2 × 8 | 1.788433e−13 | 318.86681 |
| 4 × 8 | 1.789338e−13 | 317.48308 |
| 4 × 16 | 1.789412e−13 | 317.47283 |
| 8 × 16 | 1.789648e−13 | 317.13542 |
| 8 × 32 | 1.789648e−13 | 317.13542 |

Refine both angles independently. The adjacent Jones change warning
uses a Frobenius threshold of 0.5 in rotating local bases. It cannot
detect all unresolved variation. Tests compare a matched host slab with
bare focus, an absorbing isotropic plate with scalar film recursion and a
90° rotation of the full complex fields and analyzer.

独立加密两角度。相邻 Jones 变化警告在旋转的局域基中采用 Frobenius
范数阈值 0.5，不能检出所有欠采样。测试用裸聚焦核对等折射率平板，
以标量膜系递推核对有损各向同性极限，并核对复场与检偏器整体旋转
90° 后的响应。
