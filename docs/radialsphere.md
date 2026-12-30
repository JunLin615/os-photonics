# Radially graded sphere / 径向渐变球

```python
from os_photonics import solve
q = solve({"task":"examples"})["radialsphere"]
for n in (16,32,64):
    r = solve(dict(q,steps=n))["result"]["standing"]
    print(n,r["longitudinal_N"],r["absorption_nm2"])
```

Use a nonmagnetic isotropic sphere in vacuum, exp(−iωt), a forward +z
plane wave with unit x electric amplitude at the origin and optional
counter.amplitude [real,imaginary] along −z with the same laboratory
polarization. The sphere centre is the common phase reference.
force_irradiance_W_m2 is forward irradiance. Give source, wavelength_nm
and 1–12 layers in increasing outer_nm. Each starts at the preceding
radius or zero. Specify n as a number or [n,κ]. Optional outer_n sets
a **linear index** ramp within a layer. Adjacent layers may jump.
Keep the first layer constant. Require n≥0.5, 0≤κ≤0.5 and modulus ≤4,
external size kR in [0.05,4], kR max|n+iκ|≤8 and core radius ≥0.001R.

For order l set p=ε for electric and 1 for magnetic multipoles.
Let y be the Riccati radial function. Evolve the continuous state
(u,v)=(y,r y′/p)/r^(l+1) in log radius by fourth-order Runge–Kutta.

    du/d log r = p v − (l+1) u
    dv/d log r = [l(l+1)−ε(kr)²] u/p − l v

Start at 10⁻⁴ of the core radius with (1,(l+1)/p), the leading regular
solution. Match to the outgoing exterior by the two boundary values.
Use steps (16–256, default 32) per unit log radius rounded up and at
least that many per layer. max_order (1–16, default 9) controls the
multipole cutoff separately. Check both. Only radial integration is
independent of [Mie](mie.md). Exterior functions and the standing-wave
momentum reduction are shared. terms gives dimensionless complex a,b.
standing reports signed extinction by beam and cross sections in nm²,
force in N. Loss uses Re(c)−|c|², susceptible to weak-loss cancellation.
Balance is algebraic. It cannot certify radial accuracy.

For the synthetic 70–142 nm shell ramp the force changes from 6.708761
to 6.708779 ×10⁻²⁰ N from 16 to 64 steps. Check `node tests/radialsphere.cjs`
for the homogeneous near-zero force, constant core/shell complex
amplitudes and subdivision of a linear profile. No spatial error
certificate or measured index model.

合成示例在真空中从球心沿半径分层，内核折射率恒定，壳层可在两端
复折射率之间线性变化，层界允许跳变。长度为 nm。两束光以球心为
相位零点，功率截面以正向光强为基准。径向步数和多极截断需分别
加密。外部函数和力的合成共用球多极算法，能量闭合不能证明径向场
精度。极小吸收可能被浮点相消掩盖。
