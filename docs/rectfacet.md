# Rectangular vector facet / 矩形介质芯全矢量端面

```js
const rectfacet=require('./os_photonics/rectfacet.cjs');
const input={wavelength_nm:1000,box_nm:[1750,1250],polarization:'Ex',harmonics:3,
  left:{core_nm:[750,250],n_core:2,n_clad:1.45},
  right:{core_nm:[500,250],n_core:1.8,n_clad:1.45}};
const r=rectfacet(input);
console.log(r.fine.S,r.fine.from_left,r.change);
```

## English

Two centered, lossless rectangular dielectric cores fill semi-infinite guides
meeting at z=0. The common outer box has perfect electric conductor walls.
box_nm and both core_nm are full [x,y] dimensions. Use positive real
n_core ≥ n_clad, vacuum wavelength_nm, exp(−iωt), and Ex or Ey reflection
symmetry as in [rectvector](rectvector.md). Only the chosen sector is driven.
Both leading modes must propagate. The harmonic index limit doubles from
harmonics (2–5, default 3) to twice that value. Both solves include all
retained higher and evanescent harmonics in that sector.

S has outgoing rows and incident columns in left, right order. Entries
are [real,imaginary] at z=0 in square-root watts. The forward mode has
positive first transverse H harmonic (Hy for Ex, Hx for Ey).
rectvector_sign converts the corresponding rectvector phase at equal order.
Backward waves preserve transverse E and reverse transverse H.
selected_R and selected_T refer to the leading ports under a 1 W drive.
other_R and other_T are residual net powers in all other box modes.
The selected pair can lose power even with lossless materials. max_power_gain
is the largest squared singular value of this two-port submatrix.
A cascade of only these two ports omits higher-mode and near-field feedback.

In the RMS harmonic basis let H denote transverse magnetic coefficients,
U=(−Ey,Ex)/Z₀ and b=β/k₀. For each (m,n), a=mπ/(Wk₀), d=nπ/(Hbox k₀),
G=(a,d), D=(d,−a). Use exact inverse-permittivity integrals J on the
transverse magnetic bases and K on the sine-sine basis. Eliminating axial
fields in Maxwell's equations yields

    b U = P H,   P = I − Dᵀ K D
    b H = Q U,   Q = J⁻¹ − Gᵀ G
    U = Z H,     Z = P (Q P)^(−1/2).

Compute the inverse square root by Denman–Beavers iteration after rotating
QP by −i. Undo the rotation to select forward propagation and decay toward
+z. Check Z Q Z = P, transpose symmetry, 1 W input and consistency with
the independent solenoidal Ritz incident field. For left incidence f,
continuity implies (Zleft + Zright) H = 2 Zleft f. Project with the
power inner product and repeat in reverse. continuity is the maximum
scaled U mismatch after multiplying both fields by √(Z₀ area/2) in SI.
Near-cutoff singular systems and failed checks raise errors.

For the synthetic example the selected T is 0.935694, other transmitted
power 0.060389 W and total reflected power 0.003917 W. Changing the cutoff
from 3 to 6 shifts selected T by −0.015083. Small balance errors cannot
bound interface truncation or PEC wall bias. Vary the box and harmonic
limit separately. No open-space radiation or measured loss is inferred.
Run node tests/rectfacet.cjs for homogeneous waveguide Fresnel limits,
identity, axis exchange, cutoff rejection and passivity checks.

## 中文

两侧为半无限、同轴居中的矩形芯介质波导，共用理想电导体盒壁，在 z=0 相接。
box_nm 和 core_nm 均为 [x,y] 全尺寸。采用无损非磁介质、真空波长 nm、
exp(−iωt) 和 rectvector 的 Ex 或 Ey 镜面对称扇区。两侧首模必须都传播。
谐波上限默认 3，可设 2 至 5，细解取两倍。保留该扇区截断范围内的高阶与倏逝通道。

端口顺序为左、右，S 行出列入，参考面均在零点，复数用实虚二元组表示，
功率波单位为 √W。沿 +z 的首个横向磁场谐波为正，rectvector_sign 给出相位转换符号。
后向波保持横向电场、反转横向磁场。上式中 J、K 为矩形界面的逆介电常数积分矩阵。
旋转矩阵平方根选取正向传播与衰减分支，核验出射算子、单位功率和首模一致性，
再解切向电磁场连续条件，双向各激励 1 W。奇异截止或残差超限会报错。

合成示例首模透射率 0.935694，其他盒模透射 0.060389 W，总反射 0.003917 W。
谐波上限从 3 到 6，首模透射率变化 −0.015083。功率守恒不能保证截断和壁面收敛。
只级联两个首模会遗漏高阶与近场回耦，其他盒模功率不能解释为开放辐射或材料吸收。
测试含均匀矩形波导解析反射、相同端面、横轴互换、截止拒绝及被动性检查。
