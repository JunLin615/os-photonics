# Normal-incidence anisotropic films · 法向入射各向异性膜系

Run `node tests/anisotropic.cjs` in the checkout. This synthetic plate
swaps x and y. The u mode traverses a full optical cycle, v a half cycle.
Both modes have zero net reflection.

在仓库根目录执行 `node tests/anisotropic.cjs`。以下合成波片的 u 和 v
模式分别传播一个和半个光学周期，净反射为零，透射交换 x 与 y 分量。

```js
const solve = require('./os_photonics/anisotropic.cjs');
const result = solve({
  wavelength_nm: 600, incident_n: 1, substrate_n: 1,
  layers: [{n_u: 2, n_v: 1, axis_deg: 45, thickness_nm: 300}]
});
console.log(result.t, result.layer_A);
```

## Model and results

Use right-handed fixed x,y axes on both sides, including reflection,
exp(−iωt), and +z from the lossless incident half-space (default index 1)
to the isotropic substrate half-space. Enter layers in that order.
Use vacuum wavelength and physical thickness in nm. Each layer has
orthogonal principal axes u and v in the plane. Rotate +x toward +y by
axis_deg for u, then another 90° for v. Use numbers or [n,k] for n+ik
with n>0, k≥0. Supply values at the selected wavelength. Only coherent,
nonmagnetic media and angle_deg = 0 are supported. No tilted optic axes,
optical activity, roughness, back surface or oblique incidence.

The Jones matrices r and t map incident electric field at the entrance
to reflected field at the entrance and transmitted field at the exit.
Read [output][input][real,imaginary] with x first. For incident Jones
vector e, take R = ‖r e‖²/‖e‖² and T = Re(substrate_n)/incident_n ×
‖t e‖²/‖e‖². Returned R, T and A arrays assume separate x and y
incidence. layer_A[layer][input] is the normalized normal Poynting flux
drop across each finite layer. A sums those drops. Do not mix power
columns to model coherent superpositions. T includes power entering an
absorbing substrate. balance_error = 1−R−T−A measures numerical closure,
not material or phase uncertainty. Tiny negative losses can be roundoff.

The solver rotates diagonal index and propagation matrices into the lab
frame and matches E and Z₀(Hy,−Hx) across each interface. Only decaying
or unit-modulus single-pass factors enter the reflection recursion.
Cross-check nearly singular inverses and long phase paths with independent
precision or parameter perturbations. Retain inputs and sources with
the numerical result. These examples are simulations.

## 模型和结果

采用右手坐标及 exp(−iωt)，沿 +z 从无损各向同性入射介质（默认折射率 1）
依次排列膜层至各向同性半无限基底。真空波长和几何厚度均以 nm 计。
u 轴从 +x 朝 +y 转 axis_deg 度，v 再转 90°。折射率输入为当前波长的
实数或 [n,k]，代表 n+ik，要求 n>0、k≥0。仅适用非磁性、相干、法向
入射和面内正交主轴。未建模主轴出平面倾斜、旋光、粗糙度及基底背面。

r 与 t 分别以首界面和末界面为参考面，反射仍用固定 x,y 基底，矩阵索引为
[输出][输入][实部,虚部]，x 在前。对入射琼斯矢量 e，反射率为 ‖r e‖²/‖e‖²，
透射率为 ‖t e‖²/‖e‖² 乘基底与入射介质折射率实部之比。R、T、A 两列
对应分别以 x 和 y 偏振入射。相干叠加须先算复场。layer_A[层号][输入]
由各层两侧法向能流差除以入射能流得到，A 为各层之和。T 包含进入吸收性
基底的功率。balance_error 为 1−R−T−A，仅表征数值闭合。微小负吸收可能
来自舍入误差。算法在固定坐标中匹配切向电场和磁场，仅用单程衰减或纯相位
因子递推。矩阵接近奇异或累计相位很大时需另做精度和参数敏感性检查。
保留输入及来源。本例为合成计算，无实测校验。
