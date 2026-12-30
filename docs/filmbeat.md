# Finite-exposure film dissipation / 膜系拍频耗散

```python
from os_photonics import solve
q = solve({"task":"examples"})["filmbeat"]
out = solve(q)["result"]
print(out["deficit_J"], out["dissipated_J"], out["closure_J"])
period = 600*606*1e-9/(6*299792458)
print(solve(dict(q,window_s=[0,period]))["result"])
```

Use distinct coherent lines at normal incidence by default with a common linear
polarization, vacuum wavelength_nm, incident power_W per line and
phase_rad at the entrance face at t=0. Provide source, clock, and
window_s on that clock. Both exterior indices are real positive numbers,
default 1. Layers in incidence order have thickness_nm and n, either a
constant real index or a sourced passive [Lorentz model](materials.md).
Use at most 64 lines. Sum one plus oscillator count over layers, then
multiply by squared line count and keep below or equal to 100000.
Steady harmonic fields exist before opening the shutter. The ideal gate
retains difference frequencies and rejects optical sum frequencies as
in [wavebeat](wavebeat.md). It does not switch the source on.

[Film](film.md) supplies complex scattering and internal amplitudes.
For strength B, resonance ω₀, damping ratio g and r=ω/ω₀, define
D=1/(1−r²−i g r). For each ordered pair multiply Eᵢ Eⱼ* by
B Dᵢ Dⱼ* and then by

- ε₀ (1+rᵢ rⱼ)/4 for potential plus kinetic energy density,
- ε₀ g ω₀ rᵢ rⱼ/2 for dissipated power density.

Add the nondispersive background electric and magnetic field energy
to storage. Use the real part after adding beat phases. The code
normalizes field products by incident admittance and area via the input
watts. Integrate each internal forward/backward product analytically
from the less attenuated endpoint, and each time factor with a sinc.

deficit_J equals incident minus reflected and transmitted energies.
Subtract dissipation and the change of stored energy to get closure_J.
balanced checks nonnegative energies and closure within 10⁻⁹ of scale_J.
Inspect conditioning separately in cancellation regimes. unresolved
retains diagnostics. incoherent_J uses steady single-line absorptance.
Do not infer temperature or a microscopic thermalization time here.

合成 600 和 606 nm 各 1 mW，经 3 µm 洛伦兹层和 90 nm 透明层。
0–30 fs 内，入射减反射及透射约 −2.8834 aJ，耗散为 +3.1649 aJ，
膜内储能减少约 6.0483 aJ。负差值来自储能释放。安装测试另对振子
速度平方在深度及时间上作复合 Simpson 积分，并以整拍周期核对
稳态吸收和分窗可加性。不涉及真实材料、样机或超短脉冲开启瞬态。

### Local energy ledger / 深度分区能量

```python
q = solve({"task":"examples"})["filmbeat"]
r = solve(dict(q,cells_per_layer=8))["result"]
print(r["status"], r["profile"]["max_error_J"])
print(r["profile"]["cells"][0])
```

Set cells_per_layer to an integer from 1 to 256. The default 0 omits
the profile. The squared line count times layers times (1+cells_per_layer)
must not exceed 100000. Each layer uses equal physical widths. layer
is zero-based. range_nm starts at the stack entrance and increases
toward the substrate. Both left_J and right_J are signed **forward**
energies through the indicated faces, evaluated from total E and H
including interference. Re-reference forward waves at the left and
backward waves at the right of each interval, then integrate oscillator
loss and storage directly there. Do not distribute total loss uniformly.
max_error_J covers cell balances, shared and exterior face mismatches
and the difference between the cell and stack dissipation sums.
The relative test uses the stack scale and can mask error in weak cells.

在 8 等分示例中，前 375 nm 耗散约 0.39335 aJ，右端净正向能量
仍大于左端。透明层每一格都可交换储能，但其耗散为零。安装测试把
每一格的耗散与独立时空积分比较。结果为给定时间窗的焦耳数，未假设
微观热化速率、横向光斑形状或温度边界条件。

### Oblique illumination / 斜入射

```python
import math
q = solve({"task":"examples"})["filmbeat"]
q.update(polarization="p", kx_rad_m=2*math.pi*2e6,
         incident_n=1.5, cells_per_layer=6,
         layers=[dict(n=1,thickness_nm=180)]+q["layers"])
r = solve(q)["result"]
print(r["angles_deg"], r["interference_J"],r["profile"]["max_error_J"])
```

Specify a common transverse wave number kx_rad_m (default zero),
ky=0 and one polarization s (default) or p. All colors must propagate
in both exterior half spaces. Internal evanescent layers are allowed
away from exact cutoff. angles_deg follows the input line order.
A common kx makes the beat uniform across the layer plane. For a common oblique direction use the finite strip below.
power_W is normal power crossing the same illuminated area.

For s the transverse admittance Y in vacuum units is q=kz/k₀.
For p it is n²/q. Normalize the incident electric amplitude by
sqrt(power_W/Y). Retain longitudinal magnetic field for s or electric
field for p inside the film. The entrance flux uses the full E and H.
Incident and reflected waves at different frequencies can have
different admittances. Their signed interference_J adds to incident_J
minus reflected_J before subtracting transmitted_J to obtain deficit_J.
Normal incidence and full beat periods cancel this term. The face
integrals are signed in the respective propagation directions.

上例两色在 180 nm 空气隙中均为倏逝场，隙内可交换储能而无耗散。
30 fs 曝光时，入口交叉项 s、p 分别约 0.351 和 0.355 aJ。
安装测试直接叠加入射与反射的切向电磁场并按时间积分，
再与第一格左端通量比较。各色共用固定斜入射方向时使用下面的有限观察窗。

### Common incidence angle and finite strip / 固定角度与有限观察窗

```python
q = solve({"task":"examples"})["filmbeat"]
q.update(angle_deg=45, polarization="p", aperture_x_nm=[-500,500],
         cells_per_layer=4)
r = solve(q)["result"]
print(r["side_outward_J"],r["dissipated_J"],r["profile"]["max_error_J"])
```

Use angle_deg and an increasing pair of x coordinates in nm instead of
kx_rad_m. The aperture is a passive observation strip at every depth,
uniform along y. The incident fields are infinite plane waves. Supply
normal watts per line over the selected illuminated area, phases at
x=z=t=0. Moving the strip laterally by Δx changes the local beat clock
by n₀ sin(θ) Δx/c. Width changes require updating power_W to keep the
same irradiance. Neither edge diffraction nor finite-beam walkoff is
modeled.

Each cross term is multiplied by the mean of exp(i Δkx x) over the
strip. The difference of the two side phases divided by width is
i Δkx times this mean. Integrate the lateral Poynting component
Eᵧ H_z* for s or −E_z Hᵧ* for p through the depth. Positive
side_outward_J leaves the strip. Subtract this from the axial
deficit_J before comparing with dissipation plus storage change.
A common kx always gives zero net lateral flow.

45° 合成 p 光在 1 µm 宽观察条带内，30 fs 侧向净流出约 1.659 aJ，
振子耗散约 3.823 aJ。安装验证以真空中两侧面的独立积分作对照，
并将观察窗平移 10 µm、快门同步延迟约 23.59 fs，逐项核对
两种偏振的入射、透射、侧向净流出和耗散。

### Identical complex indices, different finite-gate loss

```python
import json
from os_photonics import solve
q = json.loads('{"task":"filmbeat","source":"synthetic","clock":"common","window_s":[0,3e-14],"substrate_n":1.52,"layers":[{"n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"terms":[[0.0012,590,0.04],[0.00016,599,0.002],[0.00026,603,0.001],[0.00014,607,0.002],[0.001,620,0.04]]},"thickness_nm":120}],"lines":[{"wavelength_nm":600,"power_W":0.001,"phase_rad":0},{"wavelength_nm":606,"power_W":0.001,"phase_rad":0}],"strength_path":{"layer":0,"probe_nm":603}}')
print(solve(q)["result"]["strength_path"])
```

Select one zero-based Lorentz layer with 2L+1 terms for L distinct
illumination lines (L ≤ 8). Keep background permittivity, resonances
and damping fixed. Vary only nonnegative strengths, preserving both
components of the complex index at every drive wavelength. A distinct
probe_nm inside the material domain is evaluated after the search.

Each susceptibility is linear in strength. Form 2L real equations,
scale rows by their largest absolute entries and use complete pivoting.
At full row rank, intersect the one-dimensional solution with all
nonnegativity constraints. Recompute both endpoints with the full
solver. The fields are fixed along this segment, so the friction
integral and stored energy vary affinely. Check min_pivot, max_index_error
and both balances. Small pivots or failed checks give unresolved.
The numerical rank test does not certify conditioning. This conditional
model segment excludes experimental errors, alternative resonances
and uncertainty in geometry. Zero-strength terms are omitted in replay.

合成 120 nm 薄膜在 600、606 nm 上的复折射率相同，两个端点的
反射、透射和 30 fs 净缺失能量也相同。耗散却可从 3.739 到
5.963 aJ，差异由振子储能变化补足。整拍周期内两者耗散相同。
603 nm 处消光系数分别约 0.254 和 0.0234，可用于区分这两个端点。
补测没有参与拟合，不能据此宣称材料参数唯一或实验分辨率足够。

### Condition on a follow-up index interval / 补测后的分支

Continue the previous strength example with

```python
read = dict(source="synthetic hard intervals", kind="synthetic", n=[.992,.994])
for data in [read,dict(read,k=[.20,.27])]:
    q["strength_path"].update(probe_nm=602.95,reading=data)
    print(solve(q)["result"]["strength_path"]["conditioned"])
```

Provide absolute intervals for n and/or k at the probe wavelength.
The optional reading now conditions the family. Keep a different
observation for subsequent independent validation. mix is the fraction
of the second endpoint in the convex combination of strengths.
With complex permittivity a+i b affine in mix, each threshold v on n
has the sign of b²+4v²(a−v²). For k use b²−4v²(a+v²).
Partition at all quadratic roots, testing both points and intervals.
Limits include numerical slack of order machine precision scaled by
the polynomial terms. They are outer estimates subject to the preceding
rank and field checks. No directed rounding guarantee is made.

602.95 nm 合成实部区间 [0.992,0.994] 留下两个不相连的耗散区间，
约为 [3.739,3.943] 和 [4.924,5.210] aJ。再用消光系数
[0.20,0.27] 只保留前者。直接线性插值折射率会漏掉第二支。
验证以 501 个混合点重新计算复介电常数的平方根，检查两支和间隙。

### Multiple free strengths / 多自由度材料范围

```python
import json
from os_photonics.oscillator_hull import infer
q = json.loads('{"case":{"task":"filmbeat","source":"synthetic","clock":"common","window_s":[0,3e-14],"substrate_n":1.52,"layers":[{"n":{"model":"lorentz","source":"synthetic","valid_nm":[500,700],"terms":[[0.0012,590,0.04],[0.00016,599,0.002],[0.00026,603,0.001],[0.00014,607,0.002],[0.001,620,0.04],[0.0003,605,0.006]]},"thickness_nm":120}],"lines":[{"wavelength_nm":600,"power_W":0.001,"phase_rad":0},{"wavelength_nm":606,"power_W":0.001,"phase_rad":0}]},"layer":0,"readings":[]}')
print(infer(**q)["dissipated_J"])
q["readings"] = [dict(source="synthetic", kind="synthetic", wavelength_nm=603,
                      real=[.9795,.9815], imag=[.3071,.3091])]
print(infer(**q)["dissipated_J"])
```

Pass the same JSON to `python -m os_photonics.oscillator_hull` on stdin.
This optional Python analysis takes one filmbeat case without strength_path,
one zero-based Lorentz layer, and hard boxes on **relative permittivity**.
Supply real and/or imag for each supplemental observation. The drive
permittivities remain exactly those of the specified model. All resonance
centers, damping ratios, background and other layers remain fixed.

Solve the linear drive constraints using rational arithmetic on decimal
representations of parsed numbers. Add nonnegativity and both faces of
each supplemental interval. Every oscillator contributes positively to
the imaginary part, so the region is bounded. Enumerate sets of active
constraints completing the rank, discard infeasible solutions and remove
duplicate vertices. The fields remain fixed and dissipation is affine
in strengths, so extrema occur at vertices. Recompute each vertex with
the floating optical solver, recording the drive permittivity conversion
error and change in external readings. The range is conditional on this
model and numerical accuracy. It is not an interval proof of optical
propagation. For replay, retain term order and remove zero-strength terms.

At most six lines, ten terms, six follow-up readings, 1500 active sets
and 128 vertices. Optical work also limits vertices × lines² × layers
× (cells_per_layer+1) to 150000.

合成六振子算例由四个独立约束留下两个自由度。五个顶点给出约
5.407–7.583 aJ 的耗散范围。加入 603 nm 的复相对介电常数区间后，
四个顶点给出约 6.464–6.531 aJ。补测已用于筛选，不能重复作为
独立验证。区间不包括驱动谱线误差或未知共振中心的影响。
