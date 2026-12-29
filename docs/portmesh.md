# Staggered-grid port transfer / 交错网格端口场传递

```js
const vectorchannel=require('./os_photonics/vectorchannel.cjs');
const portmesh=require('./os_photonics/portmesh.cjs');
function guide(k) {
  return {wavelength_nm:1000,spacing_nm:500/k,
    index_grid:Array.from({length:2*k},()=>Array(3*k).fill(1.5))};
}
const fields=vectorchannel(guide(4)).modes[0].fields;
const input={...guide(3),source:'synthetic TE10',field_spacing_nm:125,fields};
const r=portmesh(input);
console.log(r.before.net_W,r.residual.net_W,r.launch.forward_W,r.launch.backward_W,
  r.launch.residual_net_W,r.total_balance_error_W);
```

## English

Use the explicit transverse fields path of [vectorlaunch](vectorlaunch.md).
Provide source, vacuum wavelength_nm, optional z_nm, source fields and
their pitch field_spacing_nm. Supply the receiving [vectorchannel](vectorchannel.md)
input including index_grid and spacing_nm. The aligned rectangular
windows must have the same center, axes and dimensions. The code checks
each extent to relative tolerance 10⁻¹², using the receiving extent in
the integration. The source may have up to 65536 square cells. Record
physical registration and field normalization with source. All fields
refer to one plane and frequency, exp(−iωt), +z forward. Complex
Cartesian peak fields are in V/m and A/m. The result fields can be
passed directly to vectorlaunch on the target mesh.

**Area projection.** Reconstruct a constant field on each sample's
rectangular control area. For Ex and Hy, there are Nx intervals in x
and Ny+1 nodal supports in y, including half intervals at the walls.
Ey and Hx use the transposed layout. Along an axis with s source and t
target cells, use integer coordinates from 0 to 2st. The dual-cell edges
of both grids then fall at integers, even for non-nested grids. Integrate
each source value over its intersection with a target support, divide
by that support's area and do this separately for E and H. No local
rescaling or impedance assumption is applied.

The averages give the L² orthogonal projection P onto target constants.
For the signed axial power B(E,H) = Re ∫ (Ex Hy* − Ey Hx*) dA / 2,

    B(E,H) = B(PE,PH) + B(E−PE,H−PH).

The cross terms vanish by zero mean over each target support. before,
after and residual report these three net_W terms and the integrated
squared transverse norms E2_V2 and H2_A2. flux_bound_W is
√(E2_V2 H2_A2)/2 by Cauchy–Schwarz. The code integrates residuals
directly on the intersections. unresolved_E_fraction and
unresolved_H_fraction are the respective lost squared-norm fractions,
null for zero input norm. Signed power can vanish while a norm is large.
These identities hold for the specified reconstruction only. Source
aliasing, sub-cell features and errors in the assumed area profiles
are outside this calculation.

**Readout.** launch holds the complete modal decomposition on the
receiving mesh. mesh_balance_error_W compares original flux against
the mesh residual plus launch.input_net_W. total_balance_error_W also
separates launch.projected_net_W from launch.residual_net_W, and is
null if there are no resolved modes. The latter residual belongs to
the modal projection and is distinct from the grid transfer residual.
Neither gives absorption or radiation by itself. This is a prescribed
trace comparison. It does not solve an interface or convert the mesh
impedance mismatch into a physical reflection. The projected fields
need not be orthogonal, unit-power port bases. Do not treat them as
such without checking independently.

In the synthetic example the input is 1 W. The grid residual is
0.015373 W, the projected forward power 0.983621 W, the backward power
3.23×10⁻⁹ W and the modal residual 0.001006 W. Run
`node tests/portmesh.cjs` for TE10 discrete admittance and an independent
72-bin overlap, grid reversal, complex counterpropagation, half weights
and complete cancellation of 1 W of alternating fine stripes.

## 中文

沿用 vectorlaunch 的显式横向场接口。给出来源 source、真空波长、可选
z_nm、源 fields 及其间距 field_spacing_nm。目标端采用 vectorchannel 的
index_grid 和 spacing_nm。两个矩形窗口须同心、同轴、物理尺寸相同，
尺寸相对容差 10⁻¹²，积分按目标尺寸。源截面最多 65536 个方格。
来源中应记录配准和归一方式。采用同一频率、同一平面、+z 向前、
exp(−iωt) 复峰值场，单位 V/m 和 A/m。输出 fields 可直接用于目标网格
的 vectorlaunch。

每个场值在对应控制面积内按常数重建。Ex 与 Hy 在 x 方向取整格，
在 y 方向取结点控制区，两端半宽，Ey 与 Hx 相反。轴上源和目标分别有
s、t 格时，以 2st 为全长的整数坐标即可精确定位两组分界。对相交面积
求加权平均，分别处理电磁场，不做局部功率归一或阻抗假设。

这是目标分片常数空间的 L² 正交投影。目标控制区内残差平均为零，
故上述有符号通量分解的交叉项消失。before、after、residual 分别报告
源场、目标平均场和网格遗漏场的净功率、电磁场模方积分及柯西上界。
残差按相交面积直接积分。两种 unresolved 比例分别表示遗漏的模方占比，
原场对应范数为零时返回 null。即使净功率为零，也可能遗漏很强的场。
等式只对所选重建成立，无法恢复源网格混叠或格内未知细节。

launch 给出目标端完整模态分解。mesh_balance_error_W 检查网格传递，
total_balance_error_W 进一步包含模态分解，没有可用模式时后者为空。
网格遗漏和模态遗漏需分开，都不能直接判为吸收或辐射。本方法比较指定端面场，
不求解界面散射。网格阻抗差导致的反向分量不代表物理反射。映射场不保证
仍是正交归一的端口基。

合成例输入 1 W，网格遗漏 0.015373 W，目标前向 0.983621 W、
后向 3.23×10⁻⁹ W，模态余量 0.001006 W。测试用 TE10 的离散导纳和
独立 72 格积分对照，并核验网格互换、复数双向场、边界半权及 1 W 交替
细条纹在粗网格上完全抵消的情形。
