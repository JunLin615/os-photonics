# Modulated loads on guided supports / 导向支承调制载荷

```python
from os_photonics.guided_adjoint import guided_modulation
# static contains the guided_adjoint arguments, including signed opd_weights.
result = guided_modulation(**static, capacity_J_m3K=[1e6],
                           frequencies_Hz=[0,100,1000,10000], capacity="consistent")
row = result["rows"][2]
print(row["frequency_Hz"], row["real"]["heat_per_W"], row["imag"]["heat_per_W"])
```

Use [guided_adjoint inputs](patch_loads.md#guided-thermoelastic-adjoint--导向热弹性伴随)
with positive volumetric heat capacity per material. Frequencies
are pump **power modulation** frequencies, including optional DC.
Take the physical variation as Re(A exp(+iΩt)), Ω=2πf. This convention
applies to slow thermal and force amplitudes only. Do not enter the
optical carrier frequency. A positive cosine has a real peak amplitude.
Apply absorbed-power and force amplitudes at the pump modulation
phase. For modulated illumination choose a DC level sufficient to
keep total power nonnegative.

Each row returns real and imaginary sensitivity grids with the
same vertices as the static solver. For real load amplitudes apply
[patch_observable](patch_loads.md) separately to both grids and
combine the two readouts as real + i times imaginary. For arbitrary
complex point amplitudes use the bilinear sum Σ(hⱼ Qⱼ + vⱼ·Fⱼ),
with heat sensitivity h in m/W, axial force sensitivity v in m/N.
Use integrated nodal load amplitudes on the receiving mesh.
Omitting unobserved loads changes this sum.

The mechanical guide remains fully constrained in x,y. For the
elastic adjoint v, conductivity matrix H, capacity C and thermal
coupling B, solve

    (H + s C)ᵀ h = Bᵀ v        s = i Ω

Use ordinary transpose. The sensitivity maps input phasors to
output phasors. At volume V and volumetric capacity c the consistent
linear tetrahedral storage matrix is c V (1+δᵢⱼ)/20. The lumped
choice places c V/4 on each diagonal. Select capacity="consistent"
or "lumped". Optional integer steps_per_cycle m≥3 replaces s with
mf(1−exp(−i2π/m)), the backward Euler symbol for right-end loads.
This gives the periodic discrete response. Startup transients are
absent. The result includes shift_per_s as [real,imaginary].

Use constant coefficients, steady periodic conduction and quasistatic
elasticity. Mechanical inertia, resonances, damping, thermally
dependent absorption, film stiffness, thermalization delays and
probe heating are outside this model. Frequency limits for an
actual specimen require independent evidence.

## Independent comparisons / 独立对照

Run `OPENBLAS_NUM_THREADS=1 python examples/guided_modulation.py` with
SciPy, installed Photonics and
[Physics 29aba356](https://github.com/JunLin615/os-physics/tree/29aba3565a57575e12641019502b8d84563d8936).
Use the [fixed study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223740422).
A guided 100 µm cube has ν=0, E=1 MPa, expansion 1.5×10⁻⁸/K,
κ=100 W/(m K), c=10⁶ J/(m³ K), and a fixed-temperature back.
The synthetic normal 532 nm pump deposits half its incident power
and 1.5 times power divided by light speed as +z force. Modulate
0.5 W by 1+0.5 cos(Ωt). Peak amplitudes are Q=0.125 W and
F=0.375 W divided by light speed. Read the mean reflected OPD of
a 633 nm normal probe over the full front.

For side L, area A=L² and k²=iΩc/κ, solve the one-dimensional heat
equation with front flux Q/A and zero rear temperature increment.
Integrating the thermal strain gives

    OPD_heat = −2 α Q (1−sech(k L))/(κ A k²)
    OPD_force = 2 F L/(E A)

At DC the thermal result is −α Q L²/(κ A). The table gives the
largest complex relative errors over 100, 1000 and 10000 Hz.
Check heat and joint response individually at each frequency.

| Divisions / 分段 | Capacity / 容量 | Heat / 热 | Joint / 联合 |
|---:|---|---:|---:|
| 2 | lumped / 集中 | 5.946% | 3.231% |
| 2 | consistent / 一致 | 4.779% | 2.243% |
| 4 | lumped / 集中 | 1.437% | 0.720% |
| 4 | consistent / 一致 | 1.268% | 0.612% |
| 8 | lumped / 集中 | 0.345% | 0.171% |
| 8 | consistent / 一致 | 0.328% | 0.161% |

At the 5% target, heat passes 17/18 and joint 18/18. The thermal
failure is the two-division lumped case at 10 kHz. There the joint
error is only 1.68%. A joint pass can hide thermal error.

### Time stepping / 时间离散

At 1 kHz on two divisions, transfer point heat and force from
the same area quadrature to Physics. Compare pressure separately,
using quasistatic scaling. Start conduction at the 300 K bath and
demodulate the final period of the two-period heating replay.
Check the mean thermal OPD both from displacement snapshots and
from the volume-averaged temperature rise times −2αL.

| Steps per cycle / 步数 | Error vs Euler symbol / 离散算子差 (m) | Error vs continuous time on same mesh / 同网格连续时间差 (pm) |
|---:|---:|---:|
| 16 | 2.712×10⁻¹⁸ | 0.906 |
| 64 | 1.233×10⁻²⁰ | 0.236 |

Only 64 steps meets the declared 10⁻¹⁸ m discrete comparison.
An additional third cycle reduces the two symbol discrepancies
below 2×10⁻²⁴ m. The continuous-time differences stay near the
listed values. More cycles remove startup error while leaving
the time-step effect. Both paths share the spatial discretization.

## 中文说明

沿用静态导向伴随的结构与读出设定，增加各材料体积热容量和调制
频率。按 exp(+iΩt) 处理慢调制峰值，机械响应采用准静态近似。
每个频率返回实虚两组灵敏度，可分别积分实载荷，或按复数双线性
叠加节点载荷。可选择集中或一致热容量矩阵。指定每周期步数时，
给出后向欧拉在步末加载下的稳态周期响应，不含起始瞬态。

均匀方形光斑下按一维导热解析解独立核对。热光程通过 17/18，
联合光程通过 18/18。二分集中热容量在 10 kHz 的热项仍超过 5%。
固定 Physics 正向回放中，两周期每周期 16 步未达到 10⁻¹⁸ m 的
离散算子目标，64 步通过。事后增加一个周期后离散算子差大幅下降，
同网格连续时间差依然存在。结果限于合成支承，没有验证机械共振、
薄膜热化延迟或实机频率范围。
