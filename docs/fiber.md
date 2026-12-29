# Step-index fiber LP01 / 阶跃光纤 LP₀₁ 模式

```js
const fiber = require('./os_photonics/fiber.cjs');
const f = fiber({wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  waist_nm:5000,radii_nm:[0,4100,8200]});
console.log([f.V,f.n_eff,f.effective_area_um2,f.gaussian_power_fraction]);
```

Synthetic example / 合成示例 — 2.19006455, 1.44684793, 69.59911 μm², 0.99296487.

## Contract / 输入约定

Real positive core and cladding indices at vacuum wavelength λ. The circular
core radius a and centered Gaussian **field** 1/e radius g are in nm.
At z = 0 the forward mode exp(iβz − iωt) is positive on axis, in a fixed
linear polarization. The co-polarized Gaussian has flat phase and the same
reference. The radial scalar power wave at optional `radii_nm` is in √W/nm,
normalized to 1 W over the transverse plane. It is not an electric field
in V/m. The overlap excludes facet reflection and misalignment.

输入为真空波长 λ 下的纤芯和无限包层实折射率，圆形纤芯半径 a 及同轴高斯场
振幅降至 1/e 的束腰半径 g，长度均用 nm。采用固定线偏振、沿 +z 传播的
exp(iβz − iωt)，z = 0 轴心取正实相位。同偏振高斯输入波前平坦。
可选 `radii_nm` 给出采样半径，输出标量功率波单位 √W/nm，横截面积分为
1 W，不能作为 V/m 电场使用。重叠忽略端面反射和失准。

## Calculation / 求解

- V = 2πa√(n_core² − n_clad²)/λ, u² + w² = V², b = w²/V².
  Bisect log(w/u) on the fundamental branch 0 < u < j₀₁ so that
  u J₁(u)/J₀(u) = w K₁(w)/K₀(w). The index satisfies
  n_eff² = n_clad² + b(n_core² − n_clad²).
  对 log(w/u) 二分，匹配纤芯与包层的对数导数。保留与包层折射率的微小差值。
- With ρ = r/a, the unscaled mode is J₀(uρ) inside and
  J₀(u) K₀(wρ)/K₀(w) outside. Integrating its square over the disk gives
  πa²(J₀² + J₁²), and outside gives πa² J₀²[(K₁/K₀)² − 1].
  两段平方积分之和决定归一化，纤芯占比由内段积分除以总积分得到。
- For the normalized profile f, A_eff = (∫|f|² dA)²/∫|f|⁴ dA.
  The complex amplitude is the overlap with √(2/π) exp(−r²/g²)/g.
  输出有效面积单位 μm²，高斯耦合功率占比为重叠振幅模方。

## Limits and evidence / 限制与证据

The scalar LP₀₁ mode has no positive cutoff. `single_mode` uses V < j₀₁ ≈
2.404826, the LP₁₁ onset, without counting polarization degeneracy.
Only LP₀₁ is returned even above this threshold. Outside 0.45 ≤ V ≤ 25
the numerical status is `unresolved`. Require Δ = (n_core² − n_clad²) /
(2 n_core²) ≤ 0.02 and 0.2 ≤ g/a ≤ 20 as implementation limits. Vector,
bending, finite cladding, stress and propagation loss effects are omitted.

LP₀₁ 无正截止，单模标志采用 LP₁₁ 起始阈值，不计偏振简并。多模区也只求基模。
V 超出 [0.45,25] 仅表明数值范围受限。弱导参数 Δ ≤ 0.02、束腰比 g/a 在
[0.2,20] 内为实现限制，不保证矢量模型误差。忽略弯曲、有限包层、应力和损耗。

J uses 20 vs 12 power-series terms. K uses 160 vs 80 trapezoids in
∫exp(−x cosh t) cosh(νt) dt from 0 until x(cosh t − 1) = 50.
`special_function_refinement` compares both at the interface and repeats
the root solve. Simpson integration in ρ then log ρ stops at wρ = w + 26.
`panels` per region defaults to 512 (64–4096, divisible by four).
Inspect the half-grid differences, residual against analytic normalization
and omitted power. These estimates cannot bound all numerical or model errors.

界面处比较 J 的 20 与 12 项级数、K 的 160 与 80 段梯形积分及对应模根。
内外分别按半径和对数半径用辛普森法积分，检查半网格差异、功率归一残差及
截断尾功率。这些差值不是严格误差上界。

Run `node tests/fiber.cjs`. At V = 2 independent angular averages for J
and harmonic-number series for K verify the boundary equation within 1e−14.
A uniform radial midpoint integral using cosh t = 1 + s² for the K tail checks
power within 5e−8 and Gaussian power fraction within 1e−7.
测试还覆盖几何缩放、弱束缚渐近式 w ≈ 2 exp(−γ + 1/4 − 2/V²)、
大 V 时 u 趋近 j₀₁、LP₁₁ 阈值两侧和无效输入。
