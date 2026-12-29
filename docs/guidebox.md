# Complete propagating box ports / 全传播盒模端口

```js
const guidebox=require('./os_photonics/guidebox.cjs');
const p=[1,1,1,2,2,1,1,1],q=p.slice();
q[5]=2.3;
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,q,p],gap_steps:[0,1,4,12,24]};
const r=guidebox(input);
console.log(r.pairs.map(t=>[t.gap_steps,t.slowest_decay,t.complex_errors[1][0]]));
const wide=guidebox({...input,index_grid:input.index_grid.map(row=>[1,...row,1])});
console.log(wide.pairs.at(-1).complex_errors[2][0]);
```

Synthetic example. Three cladding cells per side leave only one propagating
mode per lead. The fundamental transmission amplitude discrepancy between
the cascade and the complete domain rises from 0.663 to 0.905 as the gap
increases from zero to one step, then falls to 0.0180 at 24 steps. With four
cladding cells there are two propagating modes per lead and the 24-step
discrepancy is 9.17×10⁻⁶. Changing width changes the discrete spectrum.
Run `node tests/guidebox.cjs` for direct field, flux and analytic uniform
box comparisons, and the original guide2d and guide2ds tests for regression.

合成示例每侧三格包层时每端只有一个传播通道。间隔从零到一步，串联与整段
基模透射复振幅的差值模从 0.663 增至 0.905，到 24 步降至 0.0180。每侧四格
时每端两个通道，24 步时差值模为 9.17×10⁻⁶。盒宽变化会改变离散谱。
测试包含直接场解、通量及均匀盒解析对照。

## Port convention / 端口约定

Supply the same grid and real media as [guide2d](guide2d.md).
Transverse walls remain perfectly reflecting. Each end lead is extended
uniformly in z. Use exp(−iωt), TE Ey or TM Hy, incoming toward the device,
outgoing away. S rows are outgoing and columns incoming in √(W/m).
Reference planes lie at the centers of the first and last rows.
Order channels by left, right, then decreasing transverse eigenvalue
within each side. Up to 32 propagating channels total are supported.
All columns share the interior elimination. Reciprocity and unitarity
use [multiport](multiport.md), tolerance 1e−9 by default.

沿用 guide2d 实介质网格和横向反射壁，纵向引线均匀延伸。负时间指数，TE
主场 Ey，TM 主场 Hy。S 行出列入，单位功率波为 √(W/m)，首末行中心为
参考面。左端后接右端，每端按本征值降序，最多 32 个传播通道。各入射列
共用内部消元，互易与酉性由 multiport 检验。

Let d and h be the longitudinal and transverse pitches in metres and k
the vacuum wavenumber in rad/m. In basis, value λ = (βd)² includes
transverse discretization. For 0 < λ < 4 the phase step θ satisfies
cos θ = 1 − λ/2. discrete_beta_rad_m is θ/d. A lead within 1e−10 of
either threshold in λ is rejected. A propagating mode is labelled
guided when λ exceeds (k d max(n_left_edge,n_right_edge))², box_radiation
below that line and near_light_line within 1e−8 in squared index.
These labels refer to the finite box. Even a uniform box without guided
modes has scattering data if it carries propagating waves.

The real basis.primary vector F is sampled at transverse cell centers.
The largest absolute sample has positive sign. For TE use q=1 and
C=1/Z₀, for TM q=1/n² and C=Z₀. Normalize each forward mode to

    C h sin(θ) Σ q F² / (2 k d) = 1 W/m.

A field on the reference plane contains incoming plus outgoing waves.
Project with the q-weighted inner product and subtract the known incident
coefficient to obtain S. Both incident and outgoing directions use the
same primary phase convention. Match basis signs and coordinates before
interchanging results with other eigensolvers.

取 d、h 为米制纵横间距，λ = (βd)² 是横向离散后的本征值。传播相位步长
满足 cos θ = 1 − λ/2，离 0 或 4 不超过 1e−10 时拒绝求解。传播模按相对
两侧包层中较高的光线分为导模和辐射盒模，折射率平方差在 1e−8 内单独标明。
均匀盒也可有传播数据。实主场最大绝对采样值取正，按上式归一。按 q 加权投影
参考面总场后减去已知入射振幅得到 S。与其他求解器交换时先核对符号和坐标。

## Two-segment test / 双段检验

Optional gap_steps lists nonnegative, distinct integer separations between
the first copy's right reference plane and the second copy's left plane.
The end profiles must be identical. At zero steps the copies share one
row. The full grid has 2Nz − 1 + gap_steps rows (maximum 128).
For each gap [circuit](circuit.md) connects all propagating channels with
exp(i θ gap_steps). It omits evanescent transfer across the gap.
full_S solves the combined domain including those near fields.
complex_errors holds |cascade_S − full_S| elementwise. At a singular
cascade full_S is retained with null comparisons. slowest_decay gives
the largest single-pass evanescent amplitude factor across the gap, or
null if none exist. It cannot bound the scattering error or capture
multiple reflections. Neither calculation opens the transverse walls.

可选 gap_steps 指定两份相同器件之间参考面的整数步距，两端截面须一致。
零步时共用一行，整段最多 128 行。circuit 按各通道离散相位连接全部传播模，
省去间隔中的倏逝传递。full_S 直接求解整个区域，保留近场。complex_errors
为逐元素复差的模，串联奇异时保留整段解。slowest_decay 为最慢倏逝模的单程
幅度比例，无倏逝模时为空。该值不含多次反射，不能作为误差上界。两种计算均
不代表横向开放空间。
