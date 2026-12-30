# Omitted orders in a graded sphere / 渐变球多极尾项

Add force_tail=true to a [radialsphere](radialsphere.md) request.
Use the same vacuum, exp(−iωt), common lab polarization and origin.
For the +0.001 index ramp run

```python
from os_photonics import solve
q = dict(task="radialsphere", source="synthetic", wavelength_nm=532,
         layers=[dict(outer_nm=71.04,n=[1.49946875,.01]),
                 dict(outer_nm=142.08,n=[1.49946875,.01],outer_n=[1.50046875,.01])],
         counter=dict(amplitude=[0,1]), force_irradiance_W_m2=1000,
         steps=256, max_order=8, force_tail=True)
print(solve(q)["result"]["standing"]["truncation"])
```

A bounded result assumes **exact retained orders in real arithmetic**.
It excludes radial steps, starting-series error, floating point,
input tolerances and departures from spherical symmetry. Inspect
status before using any bound. An unresolved result gives a reason
for failure of this sufficient test. Even a bounded result may leave
sign unresolved if the force interval includes zero.

## Interior energy / 内场能量

Write l=L+1 for the first omitted order, j≥l, x=kR and p=ε or 1 for
electric or magnetic polarization respectively. At R set u=y(R) and
v=R y′(R)/p(R), using the inside limit. Multiply the radial equation
by the conjugate of the regular solution. Integration by parts gives

    conj(u) v / R = ∫ [ |y′|²/p + (j(j+1)/r² − ε k²)|y|²/p ] dr.

The origin contributes zero. Interface terms cancel because y and
y′/p are continuous. For a shell ending at b let M be the larger
squared index magnitude at its endpoints and e the squared minimum
real index minus the squared maximum imaginary index. The linear
ramp implies Re ε ≤ M and, for e>0, Re(1/ε) ≥ e/M². Require on every
shell

    l(l+1) e > (kb)² M²,    l(l+1) > (kb)² M.

Then Re(conj(u)v)≥0 and |v+j u| ≥ (|v|+j|u|)/√2. This works even
when u is small. No division by the radial field is needed.

## Exterior series / 外部级数

Use the vacuum Riccati functions ψ=x j_j(x), χ=−x y_j(x). Normalize
both residuals v f−u x f′ by (|v|+j|u|)(2j−1)!! x^(−j).
For the irregular series let h=x²/(2l)<1, D=1/(1−h).
As in [the homogeneous tail](mie.md), successive term magnitudes
relative to the leading power have ratios at most h. Differentiating
a term of relative order 2a costs at most 1+2a/l in the derivative
normalized to its leading coefficient. Thus the normalized irregular
residual has magnitude at least

    B = 1/√2 − (D + 2hD²/l − 1).

For the regular series use t=x²/[2(2l+3)], giving exponential
majorants exp(t) and exp(t)(1+2t/(l+1)). At the first omitted order
the normalized regular residual is bounded by

    A = x^(2l+1) (1+1/l) exp(t)(1+2t/(l+1)) / [(2l−1)!! (2l+1)!!].

Require B>A. Each scattering coefficient is bounded by C g^(j−l)
with C=A/(B−A) and g=x²/[(2l+1)(2l+3)] from consecutive leading
powers. Read coefficient and decay. The (2j+1)-weighted series ratio
is bounded by q=x²/(2l+1)².

Let d=1+|counter amplitude|. The angular factors π_j and τ_j have
magnitudes ≤j(j+1) by the polynomial and trigonometric derivative
bounds for P_j and P_j(cos θ) respectively. Hence amplitude bounds
either omitted standing S1 or S2 by 2d(2l+1)C/(1−q) at every angle.
For extinction, scattered area, recoil and axial force use the
[homogeneous summation](mie.md) with this C and g. The sum of the
absolute extinction and scattering errors bounds absorption_nm2.
For common circular illumination spin_torque_Nm multiplies that
area by forward irradiance times 1e−18/ω, where ω=ck in SI units.

## Fixed checks / 固定检查

Run `node tests/radial_tail.cjs`. The
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223164485)
checks both gradient signs and a discontinuous profile against L=16
at the same 256 steps. It allows rounding for differences of output
sums. The larger error bounds of the two gradient signs are rounded
up below.

| L | Force bound (N) | Circular torque bound (N m) | Force sign for −.001 / +.001 |
|---|---:|---:|---|
| 4 | 7.945e−21 | 4.959e−28 | unresolved / unresolved |
| 6 | 7.128e−25 | 4.612e−32 | positive / negative |
| 8 | 6.190e−29 | 4.108e−36 | positive / negative |

径向方程分部积分后，若各层同时满足上述两个不等式，遗漏阶的边界
量满足实部非负条件。再对真空正则和不规则级数分别估计，可得到复
振幅、消光、散射、反冲、吸收、合力与圆偏振力矩的绝对截断误差界。
先检查 status，再看 sign。有限尾界仍可能跨零。六阶时合力尾界低于
3e−22 N，力矩尾界仍高于 1e−32 N m，八阶两者均低于预算。前提为
保留项精确且按实算术计算，不包括径向步进、起始级数、舍入、材料
误差和非球形几何。这里的符号判别不能替代完整误差分析。
