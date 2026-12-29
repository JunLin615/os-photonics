# Planar limits of periodic stacks / 周期膜层的平面极限

Use Node 18+ from the checkout, then run `node tests/stackcheck.cjs`.
在仓库根目录使用 Node 18+ 运行上述测试。以下均为合成计算。
These are synthetic calculations.

```js
const checkStack = require('./os_photonics/stackcheck.cjs')
const input = {
  task:'stackcheck', wavelength_nm:532, period_nm:800,
  angle_deg:29, incident_n:1, substrate_n:1.4,
  layers:[
    {thickness_nm:43.1,n:[1.7,0.03]},
    {thickness_nm:112.4,n:[1.3,0.04]}
  ],
  harmonics:1, slices:[32,64,128]
}
const report = checkStack(input)
for (const pol of ['TE','TM']) {
  console.log(pol, report[pol].reference)
  for (const grid of report[pol].grids) {
    console.log(grid.slices,grid.layer_slices,grid.errors)
  }
}
```

## Independent reference / 独立对照

Compare [TE](grating.md) and [TM](tm.md) finite-element axial grids
with coherent film recursion at the same vacuum wavelength, incident
angle, material indices and reference planes. The film solver uses
analytic propagation and interface flux differences. The grating
solvers integrate volume loss in their respective electric and magnetic
field formulations. The methods share optical constants and conventions.
This comparison tests planar limits only. It cannot validate sidewall
fields or the harmonic resolution of patterned gratings.

将 [TE](grating.md) 与 [TM](tm.md) 光栅的轴向有限元离散与相干膜系
递推比较。双方采用相同的真空波长、入射角、材料和参考面。膜系递推
使用解析传播及界面能流差，光栅求解分别通过电场、磁场离散计算体损耗。
两种方法共用光学常数和约定。本对照仅覆盖平面极限，无法验证带图案
光栅的侧壁场或傅里叶级次是否充足。

- Give positive lengths in nm, incident-to-exit layers and a real positive
  index on each exterior side. incident_n and substrate_n default to 1.
  angle_deg is the angle from +z toward +x and defaults to 0.
- Each layer needs thickness_nm and either n, or fill, ridge_n and
  groove_n. Material specifications use the film index format. An
  intermediate fill requires equal indices at the sampled wavelength.
  At fill 0 or 1 the active material sets the reference. No lateral
  homogenization is performed. Save material sources with the inputs.
- harmonics defaults to 1 and ranges from 0 to 16. slices is an increasing
  list of total counts up to 1024 and defaults to [32,64,128]. Each
  layer must receive at least one slice. step_kz gives |kz| times
  physical slice thickness in each layer, including attenuation.
  Nonzero diffraction amplitudes should vanish. nonzero_order_max
  is null if harmonics is zero and no such orders were computed.

长度以 nm 为单位且须为正。各层按入射侧至出射侧排序。两侧折射率为
正实数，incident_n、substrate_n 默认 1。angle_deg 从 +z 朝 +x 为正，
默认 0。每层指定 thickness_nm，再指定 n 或一组 fill、ridge_n、
groove_n。材料沿用膜系输入格式。中间占空比要求两种材料在当前
波长的折射率相同。占空比为 0 或 1 时使用实际占据空间的材料作参考。
不对横向图案做等效平均。请随输入保留材料来源。

harmonics 默认 1，范围 0 至 16。slices 是严格递增的总切片数列表，
默认 [32,64,128]，每个数不超过 1024，且每层至少一片。step_kz 给出
每层 |kz| 与实际切片厚度之积，包含衰减贡献。非零级衍射振幅应消失。
若 harmonics 为零而未计算这些级次，nonzero_order_max 为 null。

## Signs, normalization and residuals / 符号、归一化和残差

Use exp(−iωt), with a forward factor exp(+i kz d). r and t refer to
the tangential electric field relative to incident tangential electric
amplitude, using fixed +y for TE and +x for TM even on reflection.
TM uses r and t after converting the magnetic amplitudes, including
the sign change on reflection. reference_planes_nm gives the front
face for reflection and the exit face for transmission. R, T, A and
layer_absorption are fractions of incident normal flux. The layer list
follows input order. No substrate loss is counted.

时间约定为 exp(−iωt)，正向传播因子为 exp(+i kz d)。r、t 相对入射
切向电场，TE 固定 +y，TM 固定 +x，反射也沿用相同坐标轴。TM 从
磁场振幅转换到电场时包含反射变号。reference_planes_nm 依次给出
反射前表面和透射后表面位置。R、T、A、layer_absorption 均为相对
入射法向能流的比例。逐层顺序与输入一致，未计入基底损耗。

All signed errors use numerical grid minus film reference. For either
complex amplitude, delta is [real,imag] of that difference, absolute
is its norm, and phase_rad is arg(grid × conjugate(reference)) in
[−π,π]. When either magnitude is at or below phase_floor (default
1e−12) phase_rad is null. A half-wavelength transparent interval can
cross the ±π branch cut with a small positive phase residual. A quarter
vacuum wavelength in air gives t = +i and zero reflection. With 128
slices the artificial reflected magnitude is about 1.88e−5, even
though the grid conserves power.

有符号误差为数值网格减膜系参考。复振幅误差 delta 为差的 [实部,虚部]，
absolute 为其模，phase_rad 为 arg(网格 × 参考的共轭)，范围 [−π,π]。
若任一振幅模不超过 phase_floor（默认 1e−12），则相位差为 null。
透明半波长段即使跨过 ±π 分支也能得到小的正相位差。空气中四分之一
真空波长段应为 t = +i、零反射。128 片时虚假反射振幅约为 1.88e−5，
虽然网格仍满足功率守恒。

## Asymmetric absorbing stack / 非对称有损双层

For the example above the film layer absorptions are [0.03641464,
0.09009237] for TE and [0.03519541,0.09667417] for TM. The following
errors use the same material values without fitting.

页首示例的膜系参考逐层吸收为 TE [0.03641464,0.09009237] 和
TM [0.03519541,0.09667417]。以下误差使用同一组材料数值，未做拟合。

| Polarization / 偏振 | Slices / 切片 | ‖Δr‖ | ‖Δt‖ | ΔA | max ‖ΔA_layer‖ | Δarg(t) rad |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| TE | 32 | 3.4684e−4 | 3.8279e−4 | 1.0314e−4 | 7.9645e−5 | 5.3722e−4 |
| TE | 64 | 8.6659e−5 | 9.5667e−5 | 2.5765e−5 | 1.9892e−5 | 1.3427e−4 |
| TE | 128 | 2.3285e−5 | 2.3708e−5 | 6.5545e−6 | 5.0874e−6 | 3.3140e−5 |
| TM | 32 | 5.7760e−4 | 5.4470e−4 | 5.5358e−5 | 3.3740e−5 | 6.7128e−4 |
| TM | 64 | 1.4433e−4 | 1.3609e−4 | 1.3834e−5 | 8.4239e−6 | 1.6772e−4 |
| TM | 128 | 3.8422e−5 | 3.5295e−5 | 3.3983e−6 | 2.3160e−6 | 4.3335e−5 |

Rounding the layer allocations changes the local step ratios. Compare
the actual errors for the desired quantity and the layer_slices counts.
The reductions here are specific to this wavelength and geometry.

各层切片数取整会改变局部步长比。应比较目标量的实际误差及 layer_slices。
本例误差下降仅适用于给定波长和几何。
