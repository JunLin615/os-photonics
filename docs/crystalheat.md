# Interference in an absorbing crystal / 晶体内相干吸收

```python
from os_photonics import solve
request = solve({"task":"examples"})["crystalheat"]
print(solve(request)["result"]["volume"]["total_W"])
```

Use a transparent incident medium, a transparent substrate and one or
more finite [oblique](oblique.md) layers. A common vacuum wavelength_nm
illuminates the stack in the xz plane with distinct propagating integer
orders m. Each has kx=2πm/period_nm, specified **normal** incident irradiance
normal_W_m2 and a unit power Jones vector [p,s] of complex pairs. Include
relative phases in the vector at x=z=0. The stack is invariant in x and y.
This model assumes the orders are mutually coherent.

Optional excitation.fields=true on oblique exposes the internal E and
loss_field = Im(ε)E in the unit normal flux convention. Physical peak V/m
is E times √(2Z₀ normal_W_m2). For each pair form Eᵢ*·Im(ε)Eⱼ times
the geometric mean of normal irradiances. Sum conjugate pairs with the
phase difference at each cell center and sinc(Δkx Δx/2) for exact lateral
averaging. Multiply by the vacuum wavenumber in inverse meters.
The integral across a full period has no cross-order terms. Compare each
layer's Simpson integral with the independent sum of order flux losses.

Use volume as in [conical](conical.md), including an explicit loss_atol.
The physical domain is one period wide with y length length_y_m.
intervals sets depth panels per layer, divisible by four, default 16.
Excessive integrated disagreement withholds the grid. This test alone
does not resolve local peaks. Refine depth and receiver separately.

[联算](../examples/crystal_heat.py) 采用合成双轴膜，两个正交偏振级次
在膜内耦合。相位增加 π/2 后图案沿 −x 移动周期的 1/8，吸收约
86.18 μW，总功率不变。热学为均质导体、背面定温、横向周期边界，
不含热致光学反馈。横向整格平均保留积分，但可能抹平窄条纹。
禁止把各向异性场的分量独立平方后忽略介电张量交叉项。
