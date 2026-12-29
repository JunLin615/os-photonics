# Oblique uniaxial stacks · 斜入射单轴膜系

Run `node tests/oblique.cjs` from a checkout. The following synthetic
layer has power reflectances about 0.03046 and 0.09281 for incident
tangential x and y fields. 在仓库根目录运行上述测试。下例为合成膜层，
沿 x 和 y 的入射切向电场分别得到约 0.03046 和 0.09281 的功率反射率。

```js
const solve = require('./os_photonics/oblique.cjs');
const stack = {
  wavelength_nm:600, angle_deg:35, incident_n:1, substrate_n:1.5,
  layers:[{n_o:1.5, n_e:1.7, axis:[1,1,1], thickness_nm:100}]
};
console.log(solve(stack));
```

## Input and interpretation

Use vacuum wavelengths and physical thicknesses in nm. Take exp(−iωt),
+z from the isotropic incident half-space (default index 1) through
successive layers into the isotropic exit half-space. Both external
indices are positive real numbers. Signed angle_deg (default zero)
runs from the normal toward +x, with |angle_deg| < 90. Total internal
reflection is allowed. Exact port cutoff is unsupported.

Each uniaxial layer uses the normalized laboratory optic axis a supplied
as a nonzero real [x,y,z] vector. Set ordinary n_o and extraordinary n_e
at this wavelength as numbers or [n,k] for n+ik, n>0, k≥0. Relative
permittivity is n_o² I + (n_e²−n_o²) a aᵀ. In the normal incidence
[in-plane model](anisotropic.md), choose n_u = n_e and n_v = n_o for
an in-plane axis u=a. No magnetic response, roughness, nonreciprocity,
partial coherence or spatially varying axes within a layer.

Jones r and t map incident tangential electric field at the entrance to
reflected field there and transmitted field at the exit. Matrix indexing
is [output][input][real,imaginary] in fixed x,y order (tangential p,s)
including reflection. Powers R,T,A are for separate x and y incident
columns. Use q = kz/k0 with nonnegative real and imaginary parts, and
Y = diag(n²/q,q) for either external port. For a coherent input e use

    R = Re[(r e)† Y_in (r e)] / Re[e† Y_in e]
    T = Re[(t e)† Y_out (t e)] / Re[e† Y_in e].

The exit evanescent field carries zero normal power. layer_A[layer][input]
is the drop in real normal Poynting flux divided by incident flux. A sums
these contributions. Roundoff may give tiny negative values. balance_error
= 1−R−T−A checks boundary consistency but cannot bound internal field error.

## Numerical limits

Eliminating longitudinal components in Maxwell's equations gives a
four-component Berreman system for [Ex,Ey,Z₀Hy,−Z₀Hx]. Evaluate each
matrix exponential by scaling to infinity norm ≤ ½, a degree-16 Taylor
series and repeated squaring. Match tangential fields by propagating the
outgoing boundary basis backward. Forward products provide inverse
estimates for checking conditioning. max_transfer_condition covers each
layer and each suffix of the stack. boundary_condition refers to the
two-by-two transmission solve. Both are infinity norm estimates.

The double-precision implementation rejects estimates above 10¹⁰ or
more than 32 squarings. These are numerical guards. Errors can become
significant earlier, particularly with thick evanescent or lossy layers,
strong reflectors or large accumulated phases. Test sensitivity to layer
splitting, compare [isotropic](../README.md) or normal limits, and retain
the assumptions, indices, sources and diagnostics with the result. No
measured data are used.

## 输入、归一化与数值限制

真空波长和几何厚度均用 nm。采用 exp(−iωt)，沿 +z 从各向同性入射
半空间（默认折射率 1）依次穿过各层到达各向同性出射半空间。两端
折射率为正实数。入射角从法线向 +x 计为正，默认 0°，绝对值小于 90°。
允许全反射，不支持端口恰好截止。

单轴层的非零实向量 axis=[x,y,z] 在实验室坐标中给出，内部归一化
为光轴 a。寻常和非寻常折射率 n_o、n_e 取当前波长的数值或 [n,k]，
表示 n+ik，n>0、k≥0。相对介电张量为 n_o² I + (n_e²−n_o²) a aᵀ。
面内光轴法向入射时，可用 n_u=n_e、n_v=n_o 对照面内模型。未考虑
磁响应、粗糙度、非互易、部分相干与层内光轴变化。

r 和 t 以首界面的入射切向电场为输入，分别在首、末界面取反射与透射
电场。矩阵按 [输出][输入][实部,虚部] 排列，反射也固定用 x、y 基底。
R、T、A 各列对应独立 x、y 入射。相干叠加须用前述端口导纳公式。
倏逝出射场的法向功率为零。layer_A 为每层法向能流下降量与入射能流
之比，A 为总和。舍入可引起微小负值。能量闭合残差不能约束内部场误差。

四分量 Berreman 法采用缩放、16 阶泰勒展开和重复平方求矩阵指数，从
出射端反向匹配切向场。返回各层及各后缀组合的最大传输条件数估计和
边界求解条件数估计，均用无穷范数。估计超过 10¹⁰ 或需平方超过 32 次
则拒绝计算。厚损耗层、倏逝层、高反射与大相位路径可能更早失准。
建议分层复算、检查极限解并保留输入、来源及诊断结果。本例无实测数据。
