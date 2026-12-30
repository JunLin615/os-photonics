# D510 transverse diffraction check / D510 条带横向衍射对照

```sh
python benchmarks/strip_y.py
python benchmarks/strip_y.py --refine
```

Standard library only. Run from the checkout. These synthetic calculations
isolate the effect of glass propagation phase on **full-y** transmitted
power, with a separate first-pass check of the approximation. They do
not predict power through a slit in y.

[robust_dichroic.py](../examples/robust_dichroic.py) uses a 0.5 µm
surface amplitude radius in y and an incident window of ±1 µm. Here
the y radius is retained but the window is removed as in
[strip_return.py](../examples/strip_return.py). The rays have equal
incident watts at 532 nm (50°, p), 650 nm (40°, s), 800 nm (45°, p).
Use the D510 eight H,L pairs, 1.52 glass and a bare rear surface in air.
The local thickness factor is 1+0.01 x with x in mm. The x amplitude
radius is 0.3 mm. Fractions 1, 0.5, 0 enter the left spot at −0.7 mm,
the rest enter at +0.7 mm. Spots and lines add in power. Returns within
a spot add coherently. The 532 nm share of primary electron rate weights
transmitted fractions by vacuum wavelength times QE (0.8, 0.4, 0.2).
No noise, detector blur or spectral interpolation of QE.

## What changes with y angle?

With exp(−iωt), let k=2π/λ, u=sin θ, v=ky/k, b=√(1.52²−u²).
Specify a **unit-flux modal power distribution** for each line.
For amplitude waist w the variable t=k w v has a unit normal power
density. Restrict it to propagating air modes |v|<cos θ and normalize
the retained watts to one. The numerical integral also stops at |t|=9.
The retained fraction precedes normalization. This input convention
approaches a Gaussian surface envelope for narrow angular spreads.
It does not impose a Gaussian tangential electric field near grazing.

At the central angle, sum transmission paths at each back-face x.
The one-way lateral shift is d u/b and the phase is k d b. Split
the integral at the entrance-edge images for each path. A ray leaving
the strip [−1,1] mm does not return. Use unit-flux Fresnel ports and
recompute the reverse reflection at each coating hit. Collect cross
terms into Cₘ for paths differing by m round trips, longer path times
conjugate shorter path. Include a factor two for m>0.

For phase_only freeze both ports and all x translations at v=0. Full-y
integration pairs equal transverse frequencies. Compute

    T = Re Σ Cₘ Γₘ
    Γₘ = E exp[2 i m k d (√(b²−v²) − b)] .

This preserves Γ₀=1. The positive and negative v halves are identical.
Use eight-point Gauss integration per panel. A maximum phase derivative
sets the panel count, limiting variation to six radians per panel.
For an untruncated Gaussian and the quadratic approximation to kz,
Γₘ = (1+2 i m k d / (b (k w)²))^(−1/2), choosing positive real part.
Compare this analytic paraxial prediction with the exact phase integral.
The rigid limit Γₘ=1 recovers the independent finite-strip example.

## Numerical checks and holdout / 数值对照和留出

| glass µm | w µm | rigid share | phase_only share | paraxial share |
|---|---:|---:|---:|---:|
| 500.000 | 0.5 | 0.101111765 | 0.103535017 | 0.103535035 |
| 500.100 | 0.5 | 0.105200093 | 0.103608637 | 0.103608630 |
| 500.000 | 10 | 0.101111765 | 0.101764435 | 0.101764415 |

Keep 500.100 µm as a second thickness without recalibration. The absolute
paraxial share discrepancy there is about 7.4×10⁻⁹, while the rigid
discrepancy is 0.00159146. These differences concern the isolated phase
effect. Doubling the panel-density setting changes
individual transmittances by less than 10⁻⁷ on these cases. This is a
quadrature check, not a bound on physical error.

### Can the film response be frozen?

Compare **one crossing only** for the two models below. In angular_first,
use local s or p for each v, tangential magnitude √(u²+v²), normal glass
factor √(b²−v²), and shift d u/√(b²−v²). Re-evaluate every Fresnel
admittance and layer phase. Integrate in v=cos θ sin α to resolve the
air cutoff. No single fixed laboratory Jones vector is assumed.

| λ nm | retained power | first at v=0 | angular_first |
|---|---:|---:|---:|
| 532 | 0.999853 | 0.057791 | 0.085375 |
| 650 | 0.999786 | 0.454562 | 0.404267 |
| 800 | 0.994510 | 0.582422 | 0.575339 |

At d=500 µm and w=0.5 µm the angle dependence already matters before
any second pass. At w=10 µm the 532 nm change falls to about +0.000037.
No all-pass angular material calculation is inferred from these one-pass
differences. The reported shares cannot certify an instrument threshold.
Finite y edges would mix ky components. Diffraction in x, lateral coating
phase gradients redirecting rays, side reflections and polarization
transport by a real pupil remain outside this comparison.

## 中文说明

命令在仓库根目录执行，仅需 Python 标准库。上游合成示例的 y 向表面振幅半径
仍为 0.5 µm，原入射窗口为 ±1 µm。本对照沿用有限 x 条带的全 y 收集约定，
去掉 y 裁剪。不同波长和左右光斑按功率相加，每个光斑内部多程相干。
三条等瓦入射线的电子率权重为透射率乘真空波长与量子效率。

以单位通量模式定义高斯角谱，限制为空气中可传播的方向后再归一。retained
为归一前保留的比例。该定义不保证掠入射处的切向电场仍严格服从高斯分布。
按往返次数差分组，在每个出射位置叠加复振幅。相位对照只改变玻璃纵向波数，
保留中央方向的膜系响应和 x 走离。独立近轴高斯积分给出上式。保留 500.100 µm
作为不调参的第二厚度，近轴与精确相位的泵浦电子率占比相差约 7.4×10⁻⁹。

另做一次穿越的独立对照，每个横向频率都更新局部 s 或 p 膜系、背面响应和
x 走离。0.5 µm 光斑下，532 nm 单程透射率从 0.05779 变为 0.08538。
即使相位积分数值收敛，冻结入射角仍有明显偏差。下节加入随角度改变的全部往返，
仍无法据此确认实际门槛。原有限 y 窗口会混合不同横向频率，还需
考虑 x 衍射、边缘散射、相位梯度偏折和真实瞳面的偏振传输。以上均为合成算例。

### Full angular return series / 全部往返的角度响应

The Angle returns rows give (coherent T, diagonal-only T) by line
and the coherent primary share at both thicknesses. Recompute the
local film and rear ports, x displacement and number of surviving
paths at each interpolation point. Strip the glass phase from each
path first. Interpolate the slowly varying complex lag coefficients
with local cubics in s where v=cos(θ) sin(s). Restore the exact
phase exp(2 i m k d √(b²−v²)) inside the angular integration.
A vanished path contributes zero. The diagonal retains all paths
without interference and must include at least the first pass.

输出两种角度插值网格，另用 --refine 将网格加到 32 段并加密相位
和 x 积分。每条光线的偏振按当地 s 或 p 定义。透射率均对完整 y
范围积分，未裁剪到 ±1 µm，仍忽略 x 向衍射及矢量瞳面变换。

### Input pupil transport / 瞳面偏振输运

The Transported pupil calculation keeps the same spectral power
density and central polarization. For direction n=(u,v,w) and central
n₀=(u,0,h), use the shortest rotation carrying n₀ into n. Its action
on a transverse unit vector e is

    e' = e − (e·n)(n₀+n)/(1+n₀·n).

For either central p or s, the fraction going into the opposite local
component is v²(h+w)² / [(u²+v²)(1+u²+hw)²]. At 45° and v=0.25
this is 0.05374703. Check transversality and the two cross projections.
Local s,p are orthogonal on output, and the receiver sums both. Interpolate
their power correlations separately and combine them at each angular
quadrature point. At fixed v, different glass returns in the same
component still add as amplitudes. Keep the original local basis model
for comparison.

以中央光线为基准，沿球面最短路径旋转偏振。这样定义的入射瞳面与
逐角度指定局部 s 或 p 不同，中心偏振与角谱功率均相同。只适用于
各向同性膜、全 y 收集与无偏振选择的接收端。狭缝会耦合不同横向
频率，需要保留跨角度的矢量相干项。没有实测瞳面时两种照明均为假设。

### Which polarization measurements suffice? / 瞳面监测是否足够

With the local assignment and all returns, 16 angular panels give
15.41885% and 15.42387% primary shares at the two thicknesses.
The 8-panel changes are below 0.00016 percentage points.
Compare [installed output](https://github.com/JunLin615/os-photonics/actions/runs/52718504515).

Pupil monitor assumes a calibrated angular polarimeter that reports
only total power in the opposite **local** polarization for each line.
Use the shortest-rotation pupil to synthesize these exact readings.
The sum of both incident polarization powers at each angle stays fixed.
At node i let wᵢ be incident weight and gᵢ be the difference between
opposite and nominal polarization transmissions after all returns.
Assign a mass mᵢ in [0,wᵢ] to opposite polarization, with sum fixed
by the reading. Transmission changes by Σ mᵢ gᵢ. Fill in increasing
gain order for the minimum and decreasing order for the maximum.
Exchanging equal masses between two nodes proves optimality. For
independent lines take opposite extremes for pump and signal.

This is an exact discrete calculation conditional on the interpolated
transmissions. No angular smoothness, shared pupil between lines or
instrument error is imposed. The 8/16 panel comparison is a sensitivity
check only. A fixed laboratory analyzer cannot generally measure this
quantity without angular separation.

以最短旋转入瞳产生每条谱线的合成交叉偏振总量。即使精确知道该总量，
仍需考虑它分布在哪些角度。两角度对照的权重为 0.25、0.75，改换偏振
的透射率增量为 +0.4、−0.2。总交叉占比 0.5，基准透射 0.4 时，平均
分配得到 0.375，但实际允许 0.30 到 0.45。按谱线独立分配，保持每个
角度的总入射功率。输出区间未包含模型偏差或校准误差。

### A different observation plane / 另设后表面观察窗

Run `python benchmarks/strip_window.py`. At 532 nm and 50° retain
the central thicknesses of D510 and uniform glass of 500 µm. Use
translation invariance in x, a 0.5 µm y amplitude radius and unit
incident power per unit x length after cutting evanescent components.
Only the first transmitted path is present. There is no physical stop.
Observe the signed flux on the air side of the rear face over ±1 µm.
The original footprint's y interval lies at the entrance and is absent
here. The output window is a separate diagnostic.

For v=ky/k let A(v) be the transmitted power amplitude per √dv.
With u=sin θ, w=√(1−u²−v²), r=√(u²+v²), use local p=(uw,vw,−r²)/r
and s=(−v,u,0)/r. Transform A(v)√[k/(2πw)] exp(i k v y) times
(p,s) or (s,−p) into electric and magnetic components in flux units.
The normalization absorbs the common time averaging and impedance.
Integrate Re(Ex Hy*−Ey Hx*) across y. Across the full plane Parseval
gives ∫|A|²dv. Only the windowed calculation needs interference
between distinct angular components. Use a wide free incident beam
for the paraxial Gaussian error-function limit. Repeat both angular
and spatial quadratures at twice the panel density.

该例只看均匀膜中心配方的首程，沿 x 无限延伸，观察面位于后表面空气侧。
输出依次为全平面透射比例和窗内带符号通量比例，均以全入射功率归一。
它没有描述物理光阑散射、玻璃内多次反射或实际探测器。独立改变入射
裁剪和接收孔径还需给定相应边界，不能由全 y 功率推断狭缝读数。

### Same angular power with different phases / 同功率角谱的相位对照

Before the front coating multiply the incident field by a unit phase.
With b=√(1.52²−u²), the exact glass compensation is
exp[i k d (b−√(b²−v²))]. The quadratic version uses v²/(2b) in
place of the difference. These numerical inputs represent no particular
hardware. They change the entrance intensity profile. Neither compensates
the coating response or an actual mask. Full-plane power stays fixed.

An independent characteristic-matrix check multiplies the 16 matrices
with rows [cos δ, i sin δ/Y] and [i Y sin δ, cos δ], using the complex
conjugate of the resulting transmission for the exp(−iωt) convention.
Include the forward glass phase and the one-pass rear transmission.
Use uniform midpoints for signed v (16384 samples) and y (64 samples).
Its approximate fractions of incident power are

| basis | full plane | flat phase window | quadratic window | exact glass window |
|---|---:|---:|---:|---:|
| p | 0.074619 | 0.000636 | 0.043451 | 0.073600 |
| s | 0.001047 | 0.000013 | 0.000827 | 0.001046 |

首程全平面功率无法区分这三组入射。相位改变了入射面光斑，因此这些输入
不能同时声称具有同一入射面强度。二次相位在这里也不能完全消除玻璃
角谱传播相位。脚本的独立参考是中点积分近似，未作为误差上界。

### Coherent rear returns / 后表面相干返回

The Pupil returns control changes the illumination. Restrict |v| to
0.4 and renormalize the incident power after this angular cut. This
keeps reflection away from the grazing singular limit. Compensate
only the first forward glass phase for each tested thickness.
The front network's reverse coefficient at the rear plane already
contains two glass traversals. Divide the first transmission by
1−r_reverse r_rear for the coherent result. The formula sums all
returns. The harmonic settings only control angular quadrature density.

As an independent check append the complete glass matrix to the 16
coating matrices, terminate in air and use 16384 angular midpoints and
96 observation midpoints. At 500.000 and 500.100 µm the p window
fractions are about 0.065733 and 0.066532 respectively, and s gives
0.001003 and 0.001086. These are absolute fractions of incident power.
The corresponding compensated first-pass fields differ by a global
phase only. Retain the second thickness without fitting.

此处另设角谱硬截止，并按通过截止后的功率归一。两组厚度都单独补偿
首程玻璃相位。首程观察窗功率不再依赖厚度，后表面返回仍改变干涉。
均匀平板沿 x、y 无限延伸，无有限 x 条带走离损失，不可与有限条带
收集率直接拼接。
